"""Freeze the nuisance rankers on calibration dates and run the April event replay."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from pathlib import Path
import time

from numba import njit
import numpy as np
import sklearn

from rank import NEW_SCORES, SIMPLE, fit_one, score_one
from inputs import (ARTIFACTS, ASSEMBLY, CONFIG, GROUPS, HERE, KINDS, OUT, ROLES, SR, TAGS, Role,
                    digest, feature_freeze, read, verify_or_write)
from common import april, atomic_npz, dump
from assemble import acoustic_groups, extents, interval_iou
from cache import Saved, cached_path
from metrics import Scored, _matching, calibrate, top_mask
from replay import IOUS, SLOTS, Events, fill_pairs, hindsight, matched_recall, scored, summarize, write_raven
from run_job import log_error

CONTROL_BOOK = {"archive_box":"raw","archive_extent":"extent",
                "reviewed_box":"raw","reviewed_extent":"extent"}
SELECTED_MODES = {"selected":"guarded","selected_no_assembly":"raw",
                  "selected_geometry":"geometry","selected_unguarded":"extent"}
METHODS = (*CONTROL_BOOK,*NEW_SCORES,*SELECTED_MODES)
PRIMARY = "archive_extent"
RATES = ("review_2","review_10","review_50")
PROFILES = (*RATES,"saved_f2","calibrated_f2","calibration_recall_match","recall_first")
FLOOR = .075


def recipe_freeze(out,features_sha):
    originals={}
    for tag in TAGS:
        originals[tag]={g:digest(Role(r["fit"],r["calibration"],"").prior_root(tag)/"calibration.json")
                        for g,r in ROLES.items()}
    sources={name:digest(HERE/name) for name in ("rank.py","replay_rank.py","PROTOCOL.md")}
    source=HERE.parent/"assembly_20261210"
    baseline_receipt=digest(source/"metrics_compact.json")
    verify_or_write(out/"RANK_FREEZE.json",dict(schema="dugong-nuisance-rank-v1",sources=sources,
        upstream={p.name:digest(p) for p in (source/"assemble.py",source/"replay.py",HERE.parent/"metrics.py")},
        assembly_receipt_sha256=baseline_receipt,feature_freeze_sha256=features_sha,
        archive_calibrations=originals,methods=list(METHODS),profiles=list(PROFILES),
        assembly_inference_sha256=digest(ASSEMBLY/"INFERENCE_FREEZE.json"),sklearn=sklearn.__version__))
    return digest(out/"RANK_FREEZE.json")


def group_name(record):
    day=int(record.path.name[6:8])
    return next(group for group,days in CONFIG["groups"].items() if day in days)


def assembly(role,expected_proposal):
    s=Saved(ARTIFACTS,role.rotation,role.group,role.key)
    path=cached_path(ASSEMBLY,s)
    trace=read(path.with_suffix(".json"))
    if trace["proposal_sha256"]!=expected_proposal or trace["arrays_sha256"]!=digest(path):
        raise ValueError(f"Assembly differs from the saved common proposal pool: {path}")
    with np.load(path,allow_pickle=False) as d:
        return d["tracks"],d["summary"],d["features"]


@njit(cache=True)
def direct_geometry(boxes,ranking):
    rep=np.full(len(boxes),-1,np.int32)
    ids=np.argsort(boxes[:,0])
    starts=boxes[ids,0]
    longest=np.max(boxes[:,1]-boxes[:,0]) if len(boxes) else 0.
    for i in ranking:
        if rep[i]>=0:
            continue
        rep[i]=i
        a,b,lo,hi=boxes[i,:4]
        left=np.searchsorted(starts,a-longest-.032)
        right=np.searchsorted(starts,b+.032)
        for j in ids[left:right]:
            if rep[j]>=0:
                continue
            c,d,f,g=boxes[j,:4]
            if interval_iou(lo,hi,f,g)<.18:
                continue
            if interval_iou(a,b,c,d)>=.50 or (b-a>=.260 and c>=a-.032 and d<=b+.032):
                rep[j]=i
    return rep


def percentile(sorted_values, values):
    if not len(sorted_values):
        raise ValueError("Cannot map a calibration distribution without candidates")
    l=np.searchsorted(sorted_values,values,side="left")
    r=np.searchsorted(sorted_values,values,side="right")
    return (l+r)/(2*len(sorted_values))


def equivalent_score(sorted_values, quantile):
    p=(len(sorted_values)-1)*quantile
    a=np.asarray(p,dtype=int)
    b=np.minimum(len(sorted_values)-1,a+1)
    return sorted_values[a]+(p-a)*(sorted_values[b]-sorted_values[a])


def new_values(candidate,maps):
    q={k:percentile(maps[k],candidate.raw[k]) for k in SIMPLE}
    old=percentile(maps["previous"],candidate.previous[TAGS[0]])
    q["morph_fusion"]=.55*q["morphology"]+.45*old
    q["template_fusion"]=.45*q["morphology"]+.20*q["templates"]+.35*old
    return {k:equivalent_score(maps["previous"],p) for k,p in q.items()}


def events(record,candidate,scores,mode,geometry,previous_tag=TAGS[0]):
    boxes=candidate.boxes.copy()
    boxes[:,5]=candidate.previous_types[previous_tag]
    tracks,info,evidence=geometry
    ranking=np.lexsort((np.arange(len(scores)),-scores))
    if mode=="raw":
        reps=np.arange(len(boxes),dtype=np.int32)
    elif mode=="geometry":
        reps=direct_geometry(boxes,ranking)
    else:
        reps=acoustic_groups(boxes,ranking,tracks,info)
    ids=np.flatnonzero(reps==np.arange(len(boxes)))
    if not np.array_equal(reps[reps],reps):
        raise ValueError(f"Assembly representative chain for {record.key}")
    if mode in ("guarded","extent"):
        rows=extents(boxes,reps,tracks,info,record.frames)
        if mode=="guarded":
            single=np.bincount(reps,minlength=len(boxes))==1
            excessive=(abs(rows[:,0]-boxes[:,0])>.03)|(abs(rows[:,1]-boxes[:,1])>.03)
            unsupported=(evidence[:,0]<.65)|(single&excessive)
            rows[unsupported]=boxes[unsupported]
    else:
        rows=boxes
    ordering=Scored(record,boxes[:0],boxes[:0],boxes[ids],scores[ids])
    return Events(ordering,rows,boxes,reps,ids,scores)


def cohort(out,rotation,group,regions,records,inventory,feature_sha,model,model_sha):
    fitting=ROLES[rotation]["fit"]
    if group in fitting or group not in (rotation,ROLES[rotation]["calibration"]):
        raise ValueError("A scoring date cannot belong to the outer fit")
    result={}
    for region in regions[group]:
        key=region.key
        role=Role(fitting,group,key)
        candidate=score_one(out,role,inventory["recordings"][key],feature_sha,model,model_sha)
        geom=assembly(role,candidate.source["proposals"])
        result[key]=(records[key],candidate,geom)
    return result


def rank_map(files,out,rotation):
    p=out/"calibration"/rotation/"score_distributions.npz"
    columns={k:np.sort(np.concatenate([c.raw[k] for _,c,_ in files.values()])) for k in SIMPLE}
    columns["previous"]=np.sort(np.concatenate([c.previous[TAGS[0]] for _,c,_ in files.values()]))
    if p.exists():
        with np.load(p,allow_pickle=False) as x:
            if not all(np.array_equal(x[k],v) for k,v in columns.items()):
                raise ValueError(f"Calibration distribution changed: {rotation}")
    else:
        atomic_npz(p,**columns)
    return columns,digest(p)


def all_events(files,maps,chooser=None):
    results=defaultdict(list)
    for record,candidate,geom in files.values():
        new=new_values(candidate,maps)
        for method,mode in CONTROL_BOOK.items():
            tag=TAGS[int(method.startswith("reviewed"))]
            results[method].append(events(record,candidate,candidate.previous[tag],mode,geom,tag))
        for method in NEW_SCORES:
            results[method].append(events(record,candidate,new[method],"guarded",geom))
        if chooser is not None:
            for method,mode in SELECTED_MODES.items():
                results[method].append(events(record,candidate,new[chooser],mode,geom))
    return results


def original_cut(rotation,tag):
    role=Role(ROLES[rotation]["fit"],ROLES[rotation]["calibration"],"")
    data=read(role.prior_root(tag)/"calibration.json")
    return data["arms"][data["selected"]]["cutoffs"]["f2"]


def point(results,cut,reference):
    return dict(saved_f2=cut,calibrated_f2=results["operating_points"]["f2"],
                calibration_recall_match=matched_recall(results["curve"],reference),
                recall_first=results["operating_points"]["recall_first"])


def fit_calibrate(out,regions,records,inventory,feature_sha,recipe_sha):
    models, frozen = {}, {}
    for rotation in GROUPS:
        start=time.monotonic()
        model,model_sha=fit_one(out,rotation,regions,inventory,feature_sha,recipe_sha)
        group=ROLES[rotation]["calibration"]
        doc_path=out/"calibration"/rotation/"cuts.json"
        if doc_path.exists():
            doc=read(doc_path)
            if (doc["model_sha256"]!=model_sha or doc["recipe_sha256"]!=recipe_sha
                    or doc["distribution_sha256"]!=digest(doc_path.parent/"score_distributions.npz")):
                raise ValueError(f"Calibration receipt mismatch for {rotation}")
            with np.load(doc_path.parent/"score_distributions.npz",allow_pickle=False) as stored:
                maps={k:stored[k] for k in stored.files}
            models[rotation]=(model,maps,model_sha)
            frozen[rotation]=doc
            print(f"reused frozen calibration {rotation}/{group}",flush=True)
            continue
        items=cohort(out,rotation,group,regions,records,inventory,feature_sha,model,model_sha)
        print(f"scored calibration {rotation}/{group}",flush=True)
        maps,distribution_sha=rank_map(items,out,rotation)
        conventional={tag:original_cut(rotation,tag) for tag in TAGS}
        assembled=all_events(items,maps)
        curves={name:calibrate(scored(col)) for name,col in assembled.items()}
        # The method choice is local to this rotation's disjoint calibration
        # group. Selecting once across rotations could leak this rotation's
        # held group through another rotation's calibration.
        chooser=max(NEW_SCORES,key=lambda name:curves[name]["operating_points"]["f2"]["f2"])
        reference=assembled[PRIMARY]
        original={x.record.key:x.ordering.scores>=conventional[TAGS[0]] for x in reference}
        target=summarize(reference,original,.30)[0]["hits"]
        target=[target[k] for k in KINDS]
        for method,mode in SELECTED_MODES.items():
            if method=="selected":
                curves[method]=curves[chooser]
                continue
            new_group=[events(r,x,new_values(x,maps)[chooser],mode,geom) for r,x,geom in items.values()]
            curves[method]=calibrate(scored(new_group))
        results={k:point(curves[k],conventional[TAGS[int(k.startswith("reviewed"))]],target) for k in METHODS}
        doc=dict(rotation=rotation,fit=ROLES[rotation]["fit"],calibration_group=group,
                 reference_hits_at_saved_f2=target,recipe_sha256=recipe_sha,model_sha256=model_sha,
                 distribution_sha256=distribution_sha,chooser=chooser,profiles=results,
                 inputs={k:entry[1].source for k,entry in items.items()})
        verify_or_write(doc_path,doc)
        models[rotation]=(model,maps,model_sha)
        frozen[rotation]=doc
        print(f"froze calibration {rotation}/{group}: {chooser} in {time.monotonic()-start:.2f}s",flush=True)
    complete=dict(schema="dugong-nuisance-calibration-v1",recipe_sha256=recipe_sha,
                  rotations={g:digest(out/"calibration"/g/"cuts.json") for g in frozen})
    verify_or_write(out/"CALIBRATION_FREEZE.json",complete)
    return models,frozen


def masks_for(col,method,profile,frozen):
    if profile in RATES:
        mask=top_mask([file.ordering for file in col],SLOTS[int(profile.split("_")[-1])])
        if sum(int(x.sum()) for x in mask.values())!=SLOTS[int(profile.split("_")[-1])]:
            raise ValueError(f"Budget not filled: {profile}")
        return mask
    cuts={g:info["profiles"][method][profile] for g,info in frozen.items()}
    if any(v is None for v in cuts.values()):
        return None
    value={g:(v if profile=="saved_f2" else v["cutoff"]) for g,v in cuts.items()}
    return {e.record.key:e.ordering.scores>=value[group_name(e.record)] for e in col}


def raw_ceiling(files):
    counts={}
    for iou in IOUS:
        hits=Counter()
        for e in files:
            truth=e.record.targets
            hits.update(truth[i].kind for i,_,_ in _matching(truth,e.rows[e.ids],iou,.10))
        counts[str(iou)]=dict(hits)
    return counts


def candidate_set(files,mask):
    return {(e.record.key,int(i)+1) for e in files for i in e.ids[mask[e.record.key]]}


def archived_controls(outcomes):
    from common import HERE as PARENT
    data=read(PARENT/"assembly_20261210/metrics_compact.json")
    for method in CONTROL_BOOK:
        tag=TAGS[int(method.startswith("reviewed"))]
        assembly="extent" if method.endswith("extent") else "baseline"
        expected=data["points"][tag][assembly]
        for p in (*RATES,"saved_f2"):
            for iou in IOUS:
                a,b=outcomes[method][p][str(iou)],expected[p][str(iou)]
                if any(a[k]!=b[k] for k in ("tp","unmatched","missed","hits","selections")):
                    raise ValueError(f"Archived control differs at {method}/{p}/{iou}")


def held(out,regions,records,inventory,feature_sha,models,frozen):
    files,sources=defaultdict(list),{}
    hours=sum(x.frames for x in records.values())/SR/3600
    for group,(model,maps,model_sha) in models.items():
        data=cohort(out,group,group,regions,records,inventory,feature_sha,model,model_sha)
        methods=all_events(data,maps,frozen[group]["chooser"])
        for name,value in methods.items():
            files[name].extend(value)
        sources[group]={k:x[1].source for k,x in data.items()}
        print(f"scored held {group}: {len(data)} entries",flush=True)
    outcomes,refs,baseline_ids={}, {}, {}
    primary="archive_extent"
    order=[primary,*[k for k in METHODS if k!=primary]]
    target_path=out/"target_changes.tsv.gz"
    candidate_path=out/"review10_candidate_changes.tsv.gz"
    with (gzip.open(target_path,"wt",newline="") as target_csv,
          gzip.open(candidate_path,"wt",newline="") as candidate_csv):
        changes=csv.writer(target_csv,delimiter="\t")
        candidates=csv.writer(candidate_csv,delimiter="\t")
        changes.writerow(("fit","method","profile","iou","change","recording","reference_selection","type","date","strata","candidate_id"))
        candidates.writerow(("method","change","recording","candidate_id"))
        for method in order:
            outcomes[method]={}
            for profile in PROFILES:
                mask=masks_for(files[method],method,profile,frozen)
                if mask is None:
                    outcomes[method][profile]=None
                    continue
                if profile in (*RATES,"saved_f2","calibrated_f2","calibration_recall_match"):
                    write_raven(files[method],mask,out/"predictions"/method/profile)
                rows={}
                current_ids=candidate_set(files[method],mask)
                if method==primary:
                    baseline_ids[profile]=current_ids
                old_ids=baseline_ids.get(profile,set())
                if method!=primary and profile=="review_10":
                    for label,values in (("gained",current_ids-old_ids),("lost",old_ids-current_ids)):
                        candidates.writerows((method,label,key,i) for key,i in sorted(values))
                for iou in IOUS:
                    stats,hits,truth=summarize(files[method],mask,iou)
                    if method==primary:
                        refs[profile,iou]=stats,hits
                    elif (profile,iou) in refs:
                        base,prior=refs[profile,iou]
                        fill_pairs(stats,base,changes,"nuisance",method,profile,truth,prior,hits,iou)
                        stats["candidate_changes"]=dict(gained=len(current_ids-old_ids),lost=len(old_ids-current_ids))
                    rows[str(iou)]=stats
                outcomes[method][profile]=rows
            print(f"evaluated held {method}",flush=True)
    archived_controls(outcomes)
    tails={method:{str(iou):hindsight(files[method],refs["saved_f2",iou][0],iou,hours)
                   for iou in IOUS} for method in METHODS}
    ceilings={method:raw_ceiling(files[method]) for method in METHODS}
    result=dict(recordings=len(records),hours=hours,calibration_sha256=digest(out/"CALIBRATION_FREEZE.json"),
                outcomes=outcomes,hindsight=tails,band_ceilings=ceilings,record_sources=sources,
                target_changes_sha256=digest(target_path),candidate_changes_sha256=digest(candidate_path))
    dump(out/"RESULTS.json",result)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=("calibrate","both"))
    p.add_argument("--output",type=Path,default=OUT)
    args=p.parse_args()
    start=time.monotonic()
    try:
        records,regions,inventory=april(ARTIFACTS)
        feature_sha=feature_freeze(args.output,inventory)
        recipe_sha=recipe_freeze(args.output,feature_sha)
        models,frozen=fit_calibrate(args.output,regions,records,inventory,feature_sha,recipe_sha)
        if args.stage=="both":
            held(args.output,regions,records,inventory,feature_sha,models,frozen)
        print(f"{args.stage} finished in {time.monotonic()-start:.2f}s",flush=True)
    except Exception as error:
        log_error("dugong nuisance fit/calibrate/replay",error,stage=args.stage,output=str(args.output))
        raise


if __name__=="__main__":
    main()
