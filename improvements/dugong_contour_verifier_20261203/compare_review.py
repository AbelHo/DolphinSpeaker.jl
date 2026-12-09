"""Compare held 0.075 results and check the six owner-corrected chirps in Raven."""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

from common import ARTIFACTS, GROUPS, HERE, KINDS, april, digest, dump
from event import intervals, match
from metrics import _matching
from raven_io import read_table
from review_reference import adjudicated_records
from verify_results import read

PROFILES = ("f2", "f1", "review_2", "review_10", "review_50")
FLOOR = "floor-0.075"


def summary(output, tag):
    return output / "evaluation" / tag / FLOOR / "summary.json"


def metrics_at(experiment, arm, profile):
    return experiment["results"][arm]["profiles"][profile]["metrics"]["thresholds"]["0.3"]


def counts(metrics):
    return {k: metrics[k] for k in ("tp", "fp", "fn", "precision", "f1", "f2")} | {
        "selections": metrics["tp"]+metrics["fp"],
        "by_type": metrics["by_type"],
        "unmatched_per_hour": metrics["unmatched_per_hour"],
    }


def match_corrected(profile_root, by_record, revised):
    manifest = read(profile_root/"raven_manifest.json")
    items = {}
    for key, marks in by_record.items():
        path = profile_root/"raven"/f"{key}.Table.1.selections.txt"
        assert digest(path) == manifest["files"][key]["sha256"]
        rows, ids, scores = read_table(path)
        order = np.argsort(ids)
        rows, ids, scores = rows[order], ids[order], scores[order]
        truth = revised[key].targets
        by_selection = {label.selection:i for i, label in enumerate(truth)}
        timing = {i:(j,iou) for i,j,iou in match(intervals(truth), rows[:, :2], .30)}
        band = {i:j for i,j,_ in _matching(truth, rows, .30, .10)}
        for original_selection, mark in marks.items():
            i = by_selection[original_selection]
            assert truth[i].kind == "chirp"
            item = dict(timing_match=i in timing, time_and_band_match=i in band, estimated_type=None)
            if i in timing:
                j,iou = timing[i]
                item.update(estimated_type=KINDS[int(rows[j,5])], candidate_id=int(ids[j])+1,
                            time_iou=iou, score=float(scores[j]))
            items[mark["raven_selection"]] = item
    return items


def verify_freezes():
    result = {}
    source_root = HERE.parents[1]
    for name in ("FROZEN_APRIL.json","FROZEN_LOWER_FLOOR.json"):
        path = HERE/name
        frozen = read(path)
        for relative, sha in frozen["source_sha256"].items():
            assert digest(source_root/relative) == sha
        for kind in ("generator", "model_manifest", "calibration"):
            entry = frozen[kind]
            assert digest(HERE/entry["path"]) == entry["sha256"]
        manifest = HERE/frozen["model_manifest"]["path"]
        arm = read(manifest)["arms"][frozen["method"]]
        assert digest(manifest.parent/arm["path"]) == arm["sha256"]
        result[name] = digest(path)
    return result


def compare(output, old_tag, review_tag, overlay):
    records, _, inventory = april(output)
    updated = adjudicated_records(records, overlay, GROUPS)
    by_record = defaultdict(dict)
    for item in read(overlay)["items"]:
        for mark in item["annotations"]:
            if "supersedes" in mark:
                by_record[item["recording"]][mark["supersedes"]["selection"]] = mark
    assert sum(map(len,by_record.values())) == 6
    tags = (old_tag,review_tag)
    experiments = [read(summary(output,k)) for k in tags]
    verified = {}
    by_arm = {}
    selected = "calibration_selected"
    for arm in experiments[0]["results"]:
        if arm not in experiments[1]["results"]:
            continue
        a,b = [counts(metrics_at(x,arm,"f2")) for x in experiments]
        by_arm[arm] = dict(box_only=a, reviewed=b, delta_f2=b["f2"]-a["f2"])
    for profile in PROFILES:
        a,b = [counts(metrics_at(x, selected, profile)) for x in experiments]
        if profile.startswith("review_"):
            assert a["selections"] == b["selections"]
        verified[profile] = dict(box_only=a,reviewed=b,
                                 delta={k:b[k]-a[k] for k in ("tp","fp","fn","f2")})
    by_date = {}
    raw = [x["results"][selected]["profiles"]["f2"]["metrics"]["by_date"] for x in experiments]
    assert raw[0].keys() == raw[1].keys()
    for day in raw[0]:
        a,b = [counts(x[day]["0.3"]) for x in raw]
        by_date[day] = dict(box_only=a, reviewed=b, delta={k:b[k]-a[k] for k in ("tp","fp","fn","f2")})
    corrected = {}
    for profile in PROFILES:
        left,right = [match_corrected(summary(output,t).parent/selected/profile, by_record, updated) for t in tags]
        corrected[profile] = {k:dict(box_only=left[k],reviewed=right[k]) for k in left}
    correction_ids = {mark["raven_selection"]:dict(recording=key,original_selection=selection,
                    original_type="trill",owner_type="chirp") for key, marks in by_record.items()
                    for selection,mark in marks.items()}
    return dict(floor=.075, cohort="held April", recordings=len(records), annotation_tables=inventory["annotation_tables"],
                summary_sha256={k:digest(summary(output,k)) for k in tags},
                overlay_sha256=digest(overlay), scanner_freezes=verify_freezes(),
                profiles=verified, f2_by_arm=by_arm, paired_dates=by_date,
                corrected_chirp_ids=correction_ids, corrected_chirps=corrected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifacts",type=Path,default=ARTIFACTS)
    parser.add_argument("--review-tag",default="raven-20261209-corrected")
    parser.add_argument("--overlay",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    dump(args.output, compare(args.artifacts,"box-only",args.review_tag,args.overlay))


if __name__ == "__main__":
    main()
