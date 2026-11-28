"""Compare real Julia event results to the fixed Python detector and Raven."""
import argparse
from collections import defaultdict, deque
import csv
from dataclasses import replace
import json
from pathlib import Path
import tempfile

import numpy as np
import soundfile as sf

from event import evaluate, match
from fit import PRIMARY, SECONDARY, breakdown, timing_summary, useful_predictions, write_json
from fit_patch import load_patch_features
from labels import load
from patch import scan as patch_scan
from ridge import Scale, save, scan as ridge_scan


def native_rows(path):
    with path.open() as f:
        return np.asarray([
            [float(row[key]) for key in ("start","end","low","high","center","score","channel","scale")]
            for row in csv.DictReader(f)
        ],dtype=np.float64).reshape(-1,8)


def python_rows(raw,features,model):
    proposal,score=useful_predictions(raw,features,model)
    return np.column_stack((proposal[:,:5],score,proposal[:,13]+1,proposal[:,12]+1))


def deltas_report(python,native,fs):
    available=defaultdict(deque)
    def key(r):
        return round(r[0]*fs),round(r[1]*fs),int(r[6]),int(r[7])
    for j,r in enumerate(native):
        available[key(r)].append(j)
    pairs=[]
    miss=[]
    for i,r in enumerate(python):
        j=available[key(r)].popleft() if available[key(r)] else None
        if j is None:
            miss.append(i)
        else:
            pairs.append((i,j))
    leftover=[j for group in available.values() for j in group]
    exact=len(pairs)
    len_exact=exact
    extra=match(python[miss,:2],native[leftover,:2],.80)
    pairs.extend((miss[i],leftover[j]) for i,j,_ in extra)
    errors=np.array([native[j]-python[i] for i,j in pairs]).reshape(-1,8)
    missing=set(range(len(python)))-{i for i,j in pairs}
    added=set(range(len(native)))-{j for i,j in pairs}
    names=("onset_s","offset_s","low_hz","high_hz","center_hz","score")
    return dict(python_events=len(python),native_events=len(native),exact_sample_and_scale_pairs=len_exact,
                further_pairs_at_iou_080=len(extra),unmatched_python_events=len(missing),unmatched_native_events=len(added),
                delta={k:dict(median_signed=float(np.median(v)),p95_absolute=float(np.percentile(abs(v),95)),
                              max_absolute=float(np.max(abs(v))))
                       for k,v in zip(names,errors.T) if len(v)},
                representative_python_only=python[sorted(missing)[:12]].tolist(),
                representative_native_only=native[sorted(added)[:12]].tolist())


def metrics(rows,labels,seconds):
    results={}
    for t in (PRIMARY,SECONDARY):
        stats,groups,errors,_,_=evaluate(rows,labels,seconds,t)
        results[str(t)]=dict(stats,types=breakdown(groups),timing=timing_summary(errors))
    return results


def reference_file(path,model,temp):
    scales=tuple(Scale(**s) for s in model["scales"])
    base=temp/"raw.npz"
    save(base,ridge_scan(path,scales),path,scales)
    rows,patches=patch_scan(path,base)
    cache=temp/"patch.npz"
    np.savez_compressed(cache,rows=rows,patch=patches)
    return load_patch_features(cache,temp/"features.npy")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("native",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("folder")
    p.add_argument("filename")
    p.add_argument("--excerpt",type=Path)
    p.add_argument("--start-s",type=float,default=0)
    args=p.parse_args()
    headers,by_file,_=load(args.folder)
    header=headers[args.filename]
    seconds=header["seconds"]
    labels=by_file[args.filename]
    settings=Path("frozen_april")
    models={name:json.loads((settings/(name+".json")).read_text()) for name in ("review","primary")}
    results={}
    with tempfile.TemporaryDirectory(prefix="native-tonal-oracle-") as temp:
        if args.excerpt:
            line=sf.info(args.excerpt)
            seconds=line.frames/line.samplerate
            offset=args.start_s
            labels=[replace(l,start=max(0.,l.start-offset),end=min(seconds,l.end-offset))
                    for l in labels if l.start < offset+seconds and l.end > offset]
            x,features=reference_file(args.excerpt,models["review"],Path(temp))
        else:
            suffix=Path(args.folder)/(args.filename+".npy")
            x,features=load_patch_features(Path("cache_patch")/suffix.with_suffix(".npz"),Path("features_patch")/suffix)
        for name,model in models.items():
            research=python_rows(x,features,model)
            native=native_rows(args.native/(name+".csv"))
            results[name]=dict(timing_parity=deltas_report(research,native,header["sample_rate"]),
                               python_raven=metrics(research,labels,seconds),
                               native_raven=metrics(native,labels,seconds),
                               process=json.loads((args.native/(name+".json")).read_text()))
    write_json(args.output,dict(field_file=args.filename,folder=args.folder,excerpt_start_s=args.start_s,
                                analysis_seconds=seconds,settings=results))
    for role,d in results.items():
        timing=d["timing_parity"]
        print(role,{k:timing[k] for k in ("python_events","native_events","exact_sample_and_scale_pairs",
                                           "further_pairs_at_iou_080","unmatched_python_events","unmatched_native_events")},
              {key:[d[key]["0.3"][k] for k in ("tp","fp","fn")] for key in ("python_raven","native_raven")})


if __name__=="__main__":
    main()
