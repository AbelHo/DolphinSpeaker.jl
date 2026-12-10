"""Checkpoint new acoustic features and the cross-fitted conditional training rows."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import time

import numpy as np

from inputs import (ARTIFACTS, GROUPS, OUT, SR, digest, feature_freeze, fit_rows, for_record, metadata,
                    read, source_boxes, verify_or_write)
from common import april, atomic_npz
from corpus import PCMWindow
from data import AudioFile
from evidence import compute
from morphology import extract
from run_job import log_error


def record_job(record, region, identity, output, freeze_sha, seed):
    now=time.monotonic()
    try:
        group=identity["group"]
        needs=[]
        for role in for_record(group,record.key):
            dest=role.features(output)
            meta=dest.with_suffix(".json")
            expected=dict(identity=identity,proposals_sha256=digest(role.path),features_sha256=freeze_sha,
                          role=role.generator,group=group)
            if dest.exists() and meta.exists():
                if read(meta)!=dict(expected,arrays_sha256=digest(dest)):
                    raise ValueError(f"Feature checkpoint changed: {dest}")
                continue
            needs.append((role,dest,meta,expected,source_boxes(role,identity)))
        if not needs:
            return record.key,0,0,time.monotonic()-now
        input_boxes=[x[-1] for x in needs]
        extracted=extract(record,region,input_boxes,PCMWindow)
        selected={}
        for k,(role,_,_,_,boxes) in enumerate(needs):
            if role.fitting:
                ids,y,w=fit_rows(record,boxes,extracted[k].matrix,seed+GROUPS.index(role.generator))
                selected[k]=(ids,y,w)
        if selected:
            fit_keys=list(selected)
            fitting=[input_boxes[k][selected[k][0]].copy() for k in fit_keys]
            for boxes in fitting:
                boxes[:,6]=np.minimum(boxes[:,6],max(0,region.end-1)/SR)
            old=compute(AudioFile(record,region),fitting+[np.empty((0,8))]*(4-len(fitting)))
            legacy={k:old[f"fold{i}"] for i,k in enumerate(fit_keys)}
        else:
            legacy={}
        for k,((role,dest,meta,expected,boxes),new) in enumerate(zip(needs,extracted,strict=True)):
            if role.fitting:
                ids,y,w=selected[k]
                x=np.column_stack((metadata(boxes[ids]),legacy[k])).astype(np.float32)
                atomic_npz(dest, ids=ids,y=y,weights=w,old=x,new=new.matrix[ids],patch=new.patch[ids])
            else:
                atomic_npz(dest,new=new.matrix,patch=new.patch)
            verify_or_write(meta,dict(expected,arrays_sha256=digest(dest)))
        return record.key,len(needs),sum(map(len,input_boxes)),time.monotonic()-now
    except Exception as error:
        log_error("dugong nuisance morphology recording checkpoint",error,recording=record.key,output=str(output))
        raise


def run(out,workers,only):
    records, regions, inventory=april(ARTIFACTS)
    all_regions=sorted((r for items in regions.values() for r in items),key=lambda r:r.key)
    chosen=[(i,r) for i,r in enumerate(all_regions) if only is None or r.key==only]
    if not chosen:
        raise ValueError(f"Unknown April recording {only}")
    freeze=feature_freeze(out,inventory)
    start=time.monotonic()
    total=0
    with ProcessPoolExecutor(max_workers=workers) as executor:
        jobs=[executor.submit(record_job,records[r.key],r,inventory["recordings"][r.key],out,freeze,8*i)
              for i,r in chosen]
        for i,job in enumerate(as_completed(jobs),1):
            key,k,n,t=job.result()
            total+=k
            print(f"{i}/{len(jobs)} {key}: {k} new roles, {n} proposals in {t:.2f}s",flush=True)
    print(f"Feature cache verified {len(chosen)} recordings, {total} roles written in {time.monotonic()-start:.2f}s",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=6)
    p.add_argument("--output",type=Path,default=OUT)
    p.add_argument("--recording")
    args=p.parse_args()
    try:
        run(args.output,args.workers,args.recording)
    except Exception as error:
        log_error("dugong nuisance feature job",error,output=str(args.output),recording=args.recording)
        raise


if __name__=="__main__":
    main()
