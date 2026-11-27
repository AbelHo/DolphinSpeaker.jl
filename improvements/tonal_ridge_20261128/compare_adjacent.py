"""Audit phase support and compare fixed whole-file held operating points."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from audio_compat import install as install_audio
import fit
import fit_patch
from fit_adjacent import install as install_features
from freeze_april import APRIL_FOLDERS
from labels import TARGETS
from patch import PATCH_FEATURES


def by_duration(seconds):
    edges=(.2,.5,.75,1)
    names=("<=0.20 s","0.20–0.50 s","0.50–0.75 s","0.75–1.00 s",">1.00 s")
    return names[np.searchsorted(edges,seconds,side="left")]


def phase_support(data,cache):
    candidate_duration={}
    labels_breakdown={}
    for (deployment,fname),(_,labels) in data.items():
        with np.load(cache/deployment/(fname+".npz"),allow_pickle=False) as f:
            x=f["rows"]
            p=f["patch"][:,len(PATCH_FEATURES):]
        order=np.argsort(x[:,0],kind="stable")
        x,p=x[order],p[order]
        d=x[:,1]-x[:,0]
        duration_bins=np.searchsorted((.2,.5,.75,1),d,side="left")
        for index,example in enumerate((.1,.3,.6,.9,1.1)):
            selected=duration_bins==index
            amount=Counter(total=int(selected.sum()),
                           no_original_phase=int(np.sum(selected&(p[:,0]==0))),
                           no_adjacent_phase=int(np.sum(selected&(p[:,1]==0))))
            candidate_duration.setdefault(deployment,{}).setdefault(by_duration(example),Counter()).update(amount)
        truth=[label for label in labels if label.kind in TARGETS]
        ids,quality=fit.candidate_supervision(x,truth)
        for i,l in enumerate(truth):
            matching=np.flatnonzero(ids==i)
            uses=[]
            for scope in (l.kind,l.kind+" / "+by_duration(l.end-l.start),
                          "faint" if l.faint else "nonfaint"):
                r=labels_breakdown.setdefault(deployment,{}).setdefault(scope,Counter())
                r["reference_events"]+=1
                uses.append(r)
            if len(matching):
                j=matching[np.argmax(quality[matching])]
                for r in uses:
                    r.update(with_physical_proposal=1,no_original_phase=int(p[j,0]==0),
                             no_adjacent_phase=int(p[j,1]==0))
    return dict(candidates_by_duration=candidate_duration,best_physical_candidate_by_type=labels_breakdown)


def read_matches(result,data):
    findings={}
    for (deployment,filename),(_,labels) in data.items():
        with (result/"predictions"/deployment/(filename+".csv")).open() as file:
            paired={row["raven"] for row in csv.DictReader(file) if row["raven"]}
        for label in labels:
            if label.kind not in TARGETS:
                continue
            groups=[label.kind, "faint" if label.faint else "clear"]
            if label.end-label.start>.50:
                groups.extend(("long", "long "+label.kind))
                if label.faint:
                    groups.extend(("long faint","long faint "+label.kind))
            if label.faint:
                groups.append("faint "+label.kind)
            for key in groups:
                r=findings.setdefault(deployment,{}).setdefault(key,Counter())
                r["reference_events"]+=1
                r["matched"]+=label.selection in paired
    return findings


def compact(s):
    return {f:row["results"] for f,row in s.items()}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--fit",type=Path,default=Path("train_adjacent"))
    p.add_argument("--cache",type=Path,default=Path("cache_adjacent_4ms"))
    p.add_argument("--features",type=Path,default=Path("features_adjacent"))
    args=p.parse_args()
    install_audio()
    install_features()
    source=args.fit
    params=SimpleNamespace(cache=args.cache,features=args.features)
    data=fit.load_data(APRIL_FOLDERS,args.output)
    baseline_points=json.loads(Path("frozen_april/manifest.json").read_text())["models"]
    best_old=baseline_points["review"]["operating_point"]["all"]["primary"]
    all_points=json.loads((source/"cv_curve.json").read_text())
    get=lambda row:row["all"]["primary"]
    same_load=max((a for a in all_points if get(a)["fp"]<=best_old["fp"]),
                  key=lambda row:(get(row)["recall"],-get(row)["fp"]))
    high_recall=[a for a in all_points if get(a)["recall"]>.90]
    recall_point=max(high_recall,key=lambda row:(get(row)["precision"] or 0, get(row)["recall"])) if high_recall         else max(all_points,key=lambda row:(get(row)["recall"],get(row)["precision"] or 0))
    fold_models=json.loads((source/"fold_models.json").read_text())
    folds=json.loads((source/"splits.json").read_text())
    fold_for={tuple(key):int(fid) for fid,keys in folds.items() for key in keys}
    orig_paths={"review":Path("train_patch/out_of_fold"),"primary":Path("april_selected_audit/primary")}
    result=dict(phase_support=phase_support(data,args.cache),conditions={})
    for name,new in (("review",same_load),("primary",recall_point)):
        old_path=orig_paths[name]
        old=json.loads((old_path/"metrics.json").read_text())
        folder=args.output/name
        models=[fold[new["mode"]].copy() for fold in fold_models]
        for model in models:
            model.update(threshold=new["threshold"],nms_iou=new["nms"])
        actual=fit_patch.score_output(params,data,lambda key:models[fold_for[key]],folder)
        result["conditions"][name]=dict(new_selected_point=new,old=compact(old),new=compact(actual),
                                        long_and_faint_old=read_matches(old_path,data),
                                        long_and_faint_new=read_matches(folder,data))
    fit.write_json(args.output/"comparison.json",result)
    print({r:{f:[v["primary"][i] for i in ("tp","fp","fn")] for f,v in row["new"].items()}
           for r,row in result["conditions"].items()},flush=True)


if __name__=="__main__":
    main()
