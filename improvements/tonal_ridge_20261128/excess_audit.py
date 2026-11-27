"""Separate duplicated matches, timing fragments, and unmatched time coverage."""
import argparse
from collections import Counter
import csv
from pathlib import Path

import numpy as np

from event import iou_matrix, intervals
from fit import write_json
from labels import TARGETS,load


def audit(folder,directory):
    headers,annotations,coverage=load(folder)
    total=Counter()
    byfile={}
    for file in headers:
        with (directory/"predictions"/folder/(file+".csv")).open() as stream:
            predictions=list(csv.DictReader(stream))
        labels=annotations[file]
        true=np.asarray([(x.start,x.end,x.low,x.high) for x in labels if x.kind in TARGETS]).reshape(-1,4)
        aux=intervals([x for x in labels if x.kind in ("ambiguous","harmonic")])
        negatives=intervals([x for x in labels if x.kind in ("boat","pulse")])
        unexplained=[x for x in predictions if not x["raven"]]
        vals=np.asarray([(float(p["start"]),float(p["end"]),float(p["center"])) for p in unexplained]).reshape(-1,3)
        if len(vals):
            order=np.argsort(vals[:,0],kind="stable")
            vals=vals[order]
        # Assign mutually exclusive categories. The first group had an eligible
        # time match and lost one-to-one assignment; it includes duplicates and
        # simultaneous frequency-separated ridge proposals.
        statuses=np.full(len(vals),5,np.int8)
        times=vals[:,0]
        duration_max=max(0.,np.max(vals[:,1]-vals[:,0],initial=0.))
        for a,b,lo,hi in true:
            first=np.searchsorted(times,a-duration_max)
            last=np.searchsorted(times,b)
            small=vals[first:last]
            if not len(small):
                continue
            iou=iou_matrix(np.array([[a,b]]),small[:,:2])[0]
            status=statuses[first:last]
            status[(iou>0)&(status>2)] = 2
            status[(iou>=.30)&(status>1)] = 1
            compatible=(small[:,2]>=lo)&(small[:,2]<=hi)
            status[(iou>=.30)&compatible] = 0
        for priority,group in ((3,aux),(4,negatives)):
            for a,b in group:
                first=np.searchsorted(times,a-duration_max)
                last=np.searchsorted(times,b)
                small=vals[first:last]
                if not len(small):
                    continue
                iou=iou_matrix(np.array([[a,b]]),small[:,:2])[0]
                status=statuses[first:last]
                status[(iou>0)&(status>priority)] = priority
        keys=("duplicate_eligible_band_consistent","duplicate_eligible_band_outside",
              "overlap_target_without_eligible_IoU","overlap_ambiguous_or_harmonic",
              "overlap_annotated_boat_or_pulse","no_overlap_with_reference_interval")
        group={k:int(np.sum(statuses==i)) for i,k in enumerate(keys)}
        group.update(unmatched=len(vals),inventory_has_raven_rows=file not in coverage["files_without_rows"])
        total.update({k:v for k,v in group.items() if k!="inventory_has_raven_rows"})
        assert sum(group[k] for k in keys)==len(vals)
        byfile[file]=group
    return dict(folder=folder,source=str(directory),counts=dict(total),by_file=byfile)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder")
    p.add_argument("evaluation",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    result=audit(args.folder,args.evaluation)
    write_json(args.output,result)
    print(result["counts"],flush=True)


if __name__=="__main__":
    main()
