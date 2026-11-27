"""Check time and frequency alignment of predictions at locked settings."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path

import numpy as np

from fit import PRIMARY,SECONDARY,write_json
from labels import TARGETS,load
from pilot_audit import paired_audit

SHIFTS = (0,1.77,19.13,-37.89,211.71,701.33)


def predictions(path):
    with path.open() as stream:
        return np.array([(float(r["start"]),float(r["end"]),float(r["low"]),float(r["high"]),
                          float(r["center"])) for r in csv.DictReader(stream)],dtype=np.float64).reshape(-1,5)


def validate(folder, result, audit):
    headers,disposition,coverage = load(folder)
    markers_by_file = {}
    if audit:
        supplemental = json.loads(Path(audit).read_text())
        for marker in supplemental["point_markers"]:
            markers_by_file.setdefault(marker["file"],[]).append(marker)
    raw = json.loads((result/"metrics.json").read_text())[folder]
    true_count = 0
    total = {(t,s):Counter() for t in (PRIMARY,SECONDARY) for s in SHIFTS}
    per_file = {}
    empty = Counter()
    scopes = {}
    with_rows = set(headers) - set(coverage["files_without_rows"])
    no_rows = set(coverage["files_without_rows"])
    for name,group in (("any_Raven_rows",with_rows),("zero_Raven_rows",no_rows)):
        metrics = [a for a in raw["by_file"] if a["file"] in group]
        hours = sum(h["seconds"] for f,h in headers.items() if f in group)/3600
        unmatched = sum(r["primary"]["fp"] for r in metrics)
        scopes[name] = dict(files_in_inventory=len(group), files_with_audio=sum(headers[f]["frames"] > 0 for f in group),
                            hours=hours, unmatched=unmatched,
                            unmatched_per_hour=unmatched/hours if hours else None)
    for filename, header in headers.items():
        truths = [label for label in disposition[filename] if label.kind in TARGETS]
        true_count += len(truths)
        rows = predictions(result/"predictions"/folder/(filename+".csv"))
        anchors = Counter()
        for marker in markers_by_file.get(filename,[]):
            kind = marker["kind"]
            active = (rows[:,0] <= marker["offset"]) & (rows[:,1] >= marker["offset"])
            anchors[kind+"_markers"] += 1
            anchors[kind+"_markers_with_overlapping_candidate"] += bool(active.any())
        empty.update(anchors)
        if not truths or not len(rows):
            per_file[filename] = dict(targets=len(truths),predictions=len(rows),anchors=anchors,checks=[])
            continue
        checks = []
        for tiou in (PRIMARY,SECONDARY):
            for shift in SHIFTS:
                v=paired_audit(truths,rows,tiou,shift,header["seconds"])
                checks.append(v)
                total[tiou,shift].update({k:v[k] for k in ("time","time_plus_center_in_raven_band",
                                                          "chosen_time_only_pairs_with_center_in_band")})
        per_file[filename] = dict(targets=len(truths),predictions=len(rows),anchors=anchors,checks=checks)
    return dict(folder=folder,description="Fixed scores and all file durations. The shift control wraps proposal starts within each file and retains durations and frequencies. The diagnostic additionally tests center frequency inside the Raven bounds. No frequency criterion enters primary timing scores.",
                results=raw["results"], files=len(headers),targets=true_count,coverage_scopes=scopes,
                marker_overlap=empty,issues=coverage["issues"],
                controls=[dict(iou=t,shift_s=s,**{k:total[t,s][k] for k in (
                    "time","time_plus_center_in_raven_band","chosen_time_only_pairs_with_center_in_band")})
                          for t in (PRIMARY,SECONDARY) for s in SHIFTS],by_file=per_file)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder")
    p.add_argument("evaluation",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--audit",type=Path)
    args=p.parse_args()
    result={}
    for key in ("primary","review"):
        result[key]=validate(args.folder,args.evaluation/key,args.audit)
        print(key,result[key]["controls"][:len(SHIFTS)],flush=True)
    write_json(args.output,result)


if __name__=="__main__":
    main()
