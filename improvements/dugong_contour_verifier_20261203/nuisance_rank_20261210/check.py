"""Independently recount Raven tables and diagnose frozen case ranks and boundary outcomes."""
import argparse
from collections import Counter
import csv
import gzip
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score

from inputs import ARTIFACTS, ASSEMBLY, GROUPS, HERE, KINDS, OUT, ROLES, SR, TAGS, Role, digest, read
from common import april, dump
from event import intervals, iou_matrix, match
from metrics import _matching
from raven_io import read_table
from replay_rank import METHODS, NEW_SCORES, PROFILES, assembly, events, new_values
from rank import Candidate, SIMPLE, feature_data

OWNER=ARTIFACTS/"review/public/human_annotation/april-b409d89fc5282a9d-review.json"
CLARIFY=HERE.parent/"alert_review/owner_clarifications_20261210.json"
ANCHOR="archive_extent"
INSPECT=("archive_box","archive_extent","reviewed_extent","selected","selected_no_assembly",
         "selected_geometry","selected_unguarded")
CHECK_PROFILES=("saved_f2","calibrated_f2","calibration_recall_match","review_10")
CHECK_IOU=(.30,.50)


def raven(out,method,profile,recording):
    return out/"predictions"/method/profile/"raven"/f"{recording}.Table.1.selections.txt"


def archived_ranks(out,role):
    data=read(out/"calibration"/role.rotation/"cuts.json")
    prior={}
    types={}
    for tag in TAGS:
        label=read(role.prior_root(tag)/"calibration.json")["selected"]
        with np.load(role.prior_scores(tag),allow_pickle=False) as d:
            prior[tag]=d[label].astype(np.float64)
            types[tag]=d[f"type_{label}"]
    with np.load(out/"scores"/role.rotation/role.group/f"{role.key}.npz",allow_pickle=False) as d:
        raw={k:d[k] for k in SIMPLE}
    with np.load(out/"calibration"/role.rotation/"score_distributions.npz",allow_pickle=False) as d:
        maps={k:d[k] for k in d.files}
    from inputs import source_boxes
    identity=read(ARTIFACTS/"inventory.json")["recordings"][role.key]
    boxes=source_boxes(role,identity)
    c=Candidate(boxes,prior,types,raw,{})
    return c,new_values(c,maps),data["chooser"]


def rank_position(scores,index):
    value=scores[index]
    higher=(scores>value).sum()
    return dict(score=float(value), first=int(higher)+1,last=int((scores>=value).sum()),candidates=len(scores))


def case_audit(out,records,inventory):
    owner,decisions=read(OWNER),read(CLARIFY)
    if digest(OWNER)!=decisions["export_sha256"] or owner["packet"]!=decisions["packet"]:
        raise ValueError("Owner export differs from decisions receipt")
    classifications={x["case_id"]:x["owner_sound_source"] for x in decisions["clarifications"]}
    results=[]
    for display,case in enumerate(owner["cases"],1):
        key=case["file"]
        idx=int(case["box"]["id"])-1
        g=inventory["recordings"][key]["group"]
        role=Role(ROLES[g]["fit"],g,key)
        c,rank,choose=archived_ranks(out,role)
        geom=assembly(role,digest(role.path))
        before=case["arm"]
        label=owner["answers"][case["id"]]
        marks=[m for m in label["marks"] if m["tool"]=="Contour point"]
        segs=Counter(m["segment"] for m in marks)
        assert round(c.boxes[idx,0]*SR)==case["box"]["start"] and round(c.boxes[idx,1]*SR)==case["box"]["end"]
        sources=(("archive_extent","extent",c.previous[TAGS[0]],TAGS[0]),
                 ("reviewed_extent","extent",c.previous[TAGS[1]],TAGS[1]),
                 ("selected","guarded",rank[choose],TAGS[0]),
                 ("selected_geometry","geometry",rank[choose],TAGS[0]))
        points={}
        for name,mode,scores,tag in sources:
            ev=events(records[key],c,scores,mode,geom,tag)
            rep=int(ev.representatives[idx])
            survival={}
            for profile in CHECK_PROFILES:
                path=raven(out,name,profile,key)
                if not path.is_file():
                    continue
                _,ids,_=read_table(path)
                survival[profile]=dict(source_selected=bool(idx in ids),representative_selected=bool(rep in ids))
            owner_point_count=Counter()
            for m in marks:
                t,f=m["sample"]/SR,m["hz"]
                a,b,l,h=ev.rows[rep,:4]
                if a<=t<b and l<=f<=h:
                    owner_point_count[m["segment"]]+=1
            points[name]=dict(representative=rep+1,rank=rank_position(scores,idx),survival=survival,
                              point_coverage={seg:(owner_point_count[seg],n) for seg,n in segs.items()})
        results.append(dict(display=display,case=case["id"],file=key,candidate=idx+1,original_arm=before,
                            verdict=label["verdict"],classification=classifications.get(case["id"],label["detail"]),
                            chooser=choose,comparisons=points))
    return results


def band_case(out,record,truth,method,profile):
    p=raven(out,method,profile,record.key)
    if not p.exists():
        return None
    rows,ids,_=read_table(p)
    result={}
    for iou in CHECK_IOU:
        selected=_matching(truth,rows,iou,.10)
        result[str(iou)]={truth[i].selection:dict(candidate=int(ids[j])+1,iou=float(overlap),
                                                 box=rows[j,:4].tolist()) for i,j,overlap in selected}
    return result


def boundary_audit(out,records):
    checks={
        "apr13_chirp_153":("20260413",("153",),"chirp"),
        "apr09_faint_trill_141":("20260409",("141",),"trill"),
        "close_pair_633_634":("20260411",("633","634"),"chirp"),
    }
    all_results={}
    for name,(date,ids,kind) in checks.items():
        found=[]
        for key,record in records.items():
            if not record.path.name.startswith(date):
                continue
            truth=[x for x in record.targets if x.selection in ids and x.kind==kind]
            if not truth:
                continue
            methods={m:{p:band_case(out,record,truth,m,p) for p in CHECK_PROFILES} for m in INSPECT}
            g=next(a for a in GROUPS if a==read(ARTIFACTS/"inventory.json")["recordings"][key]["group"])
            role=Role(ROLES[g]["fit"],g,key)
            c,scores,choose=archived_ranks(out,role)
            geom=assembly(role,digest(role.path))
            current=events(record,c,scores[choose],"guarded",geom)
            pool={str(iou):{truth[i].selection:int(current.ids[j])+1
                            for i,j,_ in _matching(truth,current.rows[current.ids],iou,.10)} for iou in CHECK_IOU}
            found.append(dict(key=key,targets=[dict(id=x.selection,box=[x.start,x.end,x.low,x.high],faint=x.faint)
                                                for x in truth],selected_pool=pool,methods=methods))
        if not found:
            raise ValueError(f"Requested boundary case missing: {name}")
        all_results[name]=found
    return all_results


def mixed_annotation(records,out):
    # These are original annotation overlaps, not verified nuisance taxonomy.
    overlap={}
    for key,r in records.items():
        sources=[x for x in r.labels if x.kind in ("boat","pulse")]
        overlap[key]={i for i,t in enumerate(r.targets) if any(s.start<t.end and s.end>t.start for s in sources)}
    counts=Counter(records[k].targets[i].kind for k,indices in overlap.items() for i in indices)
    out_doc={"reference_totals":dict(counts),"profile_hits":{}}
    for m in INSPECT:
        out_doc["profile_hits"][m]={}
        for profile in CHECK_PROFILES:
            hits=Counter()
            for key,indices in overlap.items():
                if not indices or not raven(out,m,profile,key).exists():
                    continue
                rows,_,_=read_table(raven(out,m,profile,key))
                r=records[key]
                for i,_,_ in match(intervals(r.targets),rows[:,:2],.30):
                    if i in indices:
                        hits[r.targets[i].kind]+=1
            out_doc["profile_hits"][m][profile]=dict(hits)
    return out_doc


def ordinal_audit(records,inventory,out):
    scores= {m:[] for m in ("archive_box","reviewed_box",*NEW_SCORES,"selected")}
    eligible=[]
    target_ranks=[]
    for key,record in records.items():
        group=inventory["recordings"][key]["group"]
        role=Role(ROLES[group]["fit"],group,key)
        candidate,ranks,selected=archived_ranks(out,role)
        all_ranks=dict(archive_box=candidate.previous[TAGS[0]],reviewed_box=candidate.previous[TAGS[1]],
                       selected=ranks[selected],**ranks)
        truth=record.targets
        t = intervals(truth)
        f = np.asarray([(x.low,x.high) for x in truth]).reshape(-1,2)
        good=(iou_matrix(t,candidate.boxes[:,:2])>=.30)&(iou_matrix(f,candidate.boxes[:,2:4])>=.10)
        eligible.append(good.any(axis=0))
        for name,series in all_ranks.items():
            scores[name].append(series)
        for ref,valid in zip(truth,good,strict=True):
            if not valid.any():
                continue
            old,new=all_ranks["archive_box"],all_ranks["selected"]
            old_best=int(np.flatnonzero(valid)[np.argmax(old[valid])])
            new_best=int(np.flatnonzero(valid)[np.argmax(new[valid])])
            target_ranks.append((ref.kind,rank_position(old,old_best)["first"],
                                 rank_position(new,new_best)["first"]))
    y=np.concatenate(eligible)
    rank_receipt={}
    for k in KINDS:
        pairs=np.asarray([(o,n) for kind,o,n in target_ranks if kind==k])
        rank_receipt[k]=dict(n=len(pairs),median_archive=float(np.median(pairs[:,0])),
                             median_selected=float(np.median(pairs[:,1])),
                             better=int((pairs[:,1]<pairs[:,0]).sum()),
                             worse=int((pairs[:,1]>pairs[:,0]).sum()))
    return dict(total=len(y),joint_eligible=int(y.sum()),
                candidate_ap={m:float(average_precision_score(y,np.concatenate(v))) for m,v in scores.items()},
                best_candidate_rank_within_file=rank_receipt)


def verify_outputs(out,results,records):
    tables=0
    for method,profiles in results["outcomes"].items():
        for profile,pair in profiles.items():
            pred=out/"predictions"/method/profile
            if pair is None or not pred.exists():
                continue
            manifest=read(pred/"raven_manifest.json")
            if set(manifest)!=set(records):
                raise ValueError(f"Raven exposure mismatch: {pred}")
            points={str(iou):Counter() for iou in CHECK_IOU}
            for key,r in records.items():
                p=raven(out,method,profile,key)
                assert digest(p)==manifest[key]["sha256"],p
                rows,ids,_=read_table(p)
                assert len(rows)==len(np.unique(ids))==manifest[key]["rows"],p
                if method in ("archive_box","archive_extent","reviewed_box","reviewed_extent") and (
                        profile=="saved_f2" or profile.startswith("review_")):
                    tag=TAGS[int(method.startswith("reviewed"))]
                    geom="extent" if method.endswith("extent") else "baseline"
                    original=ASSEMBLY/"predictions"/tag/geom/profile/"raven"/f"{key}.Table.1.selections.txt"
                    assert digest(p)==digest(original),(method,profile,key)
                rows=rows[np.argsort(ids)]
                truth=r.targets
                for iou in CHECK_IOU:
                    pairs=match(intervals(truth),rows[:,:2],iou)
                    points[str(iou)].update(tp=len(pairs),unmatched=len(rows)-len(pairs),missed=len(truth)-len(pairs))
                    points[str(iou)].update(truth[i].kind for i,_,_ in pairs)
                tables+=1
            for iou,v in points.items():
                row=pair[iou]
                assert all(row[k]==v[k] for k in ("tp","unmatched","missed")), (method,profile,iou)
                assert all(row["hits"][k]==v[k] for k in KINDS)
    return tables


def export_primary_changes(out,destination):
    with (gzip.open(out/"target_changes.tsv.gz","rt",newline="") as src,destination.open("w",newline="") as dst):
        reader=csv.DictReader(src,delimiter="\t")
        wr=csv.DictWriter(dst,reader.fieldnames,delimiter="\t",lineterminator="\n")
        wr.writeheader()
        wr.writerows(row for row in reader if row["profile"]=="review_10" and
                     row["method"] in ("selected","selected_geometry","selected_no_assembly"))


def verify_frozen(out,inventory,freeze):
    recipe=read(out/"RANK_FREEZE.json")
    assert digest(out/"FEATURE_FREEZE.json")==recipe["feature_freeze_sha256"]
    assert all(digest(HERE/k)==v for k,v in recipe["sources"].items())
    for group in GROUPS:
        saved=read(out/"calibration"/group/"cuts.json")
        model=out/"fits"/group/"models.joblib"
        lineage=read(model.with_suffix(".json"))
        assert lineage["experiment_sha256"]==freeze["recipe_sha256"]
        assert digest(model)==lineage["model_sha256"]==saved["model_sha256"]
        assert lineage["rotation"]==saved["rotation"]==group
        assert lineage["calibration"]==saved["calibration_group"]==ROLES[group]["calibration"]
        assert set(lineage["fitting"])==set(saved["fit"])==set(ROLES[group]["fit"])
        assert saved["chooser"]==max(NEW_SCORES,key=lambda k:saved["profiles"][k]["calibrated_f2"]["f2"])
        assert digest(out/"calibration"/group/"score_distributions.npz")==saved["distribution_sha256"]
        for key,e in lineage["inputs"].items():
            source_group=inventory["recordings"][key]["group"]
            assert {source_group,e["generator"]}==set(lineage["fitting"])
            assert digest(Role(e["generator"],source_group,key).features(out))==e["features_sha256"]
        for scope in (group,ROLES[group]["calibration"]):
            rows=[(key,item) for key,item in inventory["recordings"].items() if item["group"]==scope]
            for key,_ in rows:
                score=out/"scores"/group/scope/f"{key}.npz"
                score_meta=read(score.with_suffix(".json"))
                assert digest(score)==score_meta["raw_scores_sha256"]
                assert score_meta["model_sha256"]==lineage["model_sha256"]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=OUT)
    p.add_argument("--receipt",type=Path,default=HERE/"metrics_compact.json")
    args=p.parse_args()
    out=args.output
    records,_,inventory=april(ARTIFACTS)
    source=read(out/"RESULTS.json")
    check=read(out/"CALIBRATION_FREEZE.json")
    assert source["calibration_sha256"]==digest(out/"CALIBRATION_FREEZE.json")
    assert check["recipe_sha256"]==digest(out/"RANK_FREEZE.json")
    assert all(digest(out/"calibration"/g/"cuts.json")==sha for g,sha in check["rotations"].items())
    verify_frozen(out,inventory,check)
    assert source["recordings"]==150 and round(source["hours"],5)==123.31889
    assert source["target_changes_sha256"]==digest(out/"target_changes.tsv.gz")
    assert source["candidate_changes_sha256"]==digest(out/"review10_candidate_changes.tsv.gz")
    tables=verify_outputs(out,source,records)
    owner=case_audit(out,records,inventory)
    boundary=boundary_audit(out,records)
    mixed=mixed_annotation(records,out)
    ranking=ordinal_audit(records,inventory,out)
    diagnostics=dict(owner=owner,boundary_cases=boundary,original_pulse_boat_overlap=mixed,ranking=ranking)
    dump(out/"DIAGNOSTICS.json",diagnostics)
    keys=("tp","unmatched","missed","selections","hits","precision","f2","unmatched_per_hour")
    diagnostics_keys=("strata","paired","candidate_changes","diagnostics","timing","deltas_by_day")
    primary={}
    for method,profiles in source["outcomes"].items():
        primary[method]={}
        for k,paired in profiles.items():
            fields=keys+diagnostics_keys if k=="review_10" and method in INSPECT else keys
            primary[method][k]=None if not paired else {
                iou:{f:row[f] for f in fields if f in row} for iou,row in paired.items()}
    cuts={}
    for g in GROUPS:
        doc=read(out/"calibration"/g/"cuts.json")
        cuts[g]=dict(chooser=doc["chooser"],fitting=doc["fit"],calibration=doc["calibration_group"],
                     profiles={m:{k:(x["cutoff"] if isinstance(x,dict) else x) for k,x in v.items()}
                               for m,v in doc["profiles"].items()})
    receipt=dict(raven_tables_verified=tables,results_sha256=digest(out/"RESULTS.json"),
                 calibration_sha256=source["calibration_sha256"],diagnostics_sha256=digest(out/"DIAGNOSTICS.json"),
                 recordings=source["recordings"],hours=source["hours"],cutoffs=cuts,outcomes=primary,
                 hindsight=source["hindsight"],band_ceilings=source["band_ceilings"],
                 rank_diagnostics=ranking)
    crossed=out/"CROSSED_GEOMETRY.json"
    if crossed.exists():
        side=read(crossed)
        assert side["frozen_rank_sha256"]==digest(out/"RANK_FREEZE.json")
        receipt["post_freeze_crossed_geometry"]=dict(sha256=digest(crossed),results={
            tag:{p:{iou:{k:x[k] for k in keys} for iou,x in pair.items()}
                 for p,pair in doc["metrics"].items()} for tag,doc in side["results"].items()})
    dump(args.receipt,receipt)
    export_primary_changes(out,args.receipt.with_name("target_changes_10h.tsv"))
    print(f"Read back {tables} Raven tables, checked four calibration receipts and diagnosed 12 owner cases",flush=True)


if __name__=="__main__":
    main()
