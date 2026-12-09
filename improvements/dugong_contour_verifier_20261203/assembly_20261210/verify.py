"""Read back the final April Raven outputs and write a compact evidence receipt."""
import argparse
from collections import Counter
import csv
import gzip
from pathlib import Path

import numpy as np

from replay import (ARTIFACTS, FLOOR, HERE, IOUS, METHODS, OUT, SLOTS, TAGS, april, assembly_freeze,
                    digest, dump, read, read_table)
from event import intervals, match

EXPORTED = ("saved_f2", "calibrated_f2", "review_2", "review_10", "review_50")


def verify_tables(folder, records, profiles, archived=None):
    manifest = read(folder/"raven_manifest.json")
    assert set(manifest) == set(records)
    if archived is not None:
        old = read(archived/"raven_manifest.json")["files"]
        assert set(old) == set(records)
    emitted = {}
    counts = {str(iou):Counter() for iou in IOUS}
    for key, record in records.items():
        name = f"{key}.Table.1.selections.txt"
        p = folder/"raven"/name
        assert digest(p) == manifest[key]["sha256"], p
        rows, ids, scores = read_table(p)
        assert len(rows) == len(set(ids)) == manifest[key]["rows"], p
        emitted[key] = set(ids+1)
        if archived is not None:
            old_table = archived/"raven"/name
            assert digest(old_table) == old[key]["sha256"], old_table
            for a,b in zip((rows,ids,scores),read_table(old_table),strict=True):
                np.testing.assert_array_equal(a,b,err_msg=str(p))
        truth = record.targets
        ordered = rows[np.argsort(ids)]
        for iou in IOUS:
            pairs = match(intervals(truth),ordered[:,:2],iou)
            block = counts[str(iou)]
            block.update(dict(tp=len(pairs),unmatched=len(rows)-len(pairs),missed=len(truth)-len(pairs)))
            block.update(truth[i].kind for i,_,_ in pairs)
    for threshold,c in counts.items():
        expected = profiles[threshold]
        assert all(c[k] == expected[k] for k in ("tp","unmatched","missed")), (folder,threshold)
        assert all(c[k] == v for k,v in expected["hits"].items()), (folder,threshold)
    membership = Counter()
    seen = set()
    with gzip.open(folder/"group_members.tsv.gz","rt",newline="") as stream:
        for row in csv.DictReader(stream,delimiter="\t"):
            key,anchor,member = row["recording"],int(row["representative"]),int(row["member"])
            assert anchor in emitted[key]
            assert (key,member) not in seen
            seen.add((key,member))
            if anchor == member:
                membership[key] += 1
    assert all(membership[key]==len(ids) for key,ids in emitted.items())
    return emitted


def compact_points(fits):
    points = {}
    fields = ("tp","unmatched","missed","selections","hits","precision","f2","unmatched_per_hour")
    for tag,f in fits.items():
        points[tag] = {}
        for method,profiles in f["profiles"].items():
            points[tag][method] = {}
            for profile,rows in profiles.items():
                points[tag][method][profile] = None if rows is None else {
                    iou:{k:value[k] for k in fields} for iou,value in rows.items()}
            points[tag][method]["review_10_detail"] = {
                k:profiles["review_10"]["0.3"].get(k) for k in ("paired","strata","timing","diagnostics","deltas_by_day")}
            points[tag][method]["matched_recall_hindsight"] = f["hindsight"][method]
    return points


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--receipt", type=Path, default=HERE/"metrics_compact.json")
    args = p.parse_args()
    records, _, inventory = april(ARTIFACTS)
    metrics = read(OUT/"metrics.json")
    freeze = read(OUT/"CALIBRATION_FREEZE.json")
    diag = read(OUT/"diagnostics.json")
    prev = OUT/"CALIBRATION_FREEZE-before-json-fix.json"
    if "prior_calibration_sha256" in freeze:
        assert digest(prev)==freeze["prior_calibration_sha256"] and read(prev)["cuts"]==freeze["cuts"]
    assert metrics["inference_sha256"] == freeze["inference_sha256"] == assembly_freeze(ARTIFACTS,OUT,inventory)
    assert metrics["calibration_sha256"] == digest(OUT/"CALIBRATION_FREEZE.json")
    assert freeze["replay_sha256"] == digest(HERE/"replay.py")
    assert metrics["target_changes_sha256"] == digest(OUT/"target_changes.tsv.gz")
    assert metrics["recordings"] == len(records)==150
    assert round(metrics["exposure_hours"],5)==123.31889
    tables, backfill = 0, {}
    for tag in TAGS:
        profiles = metrics["fits"][tag]["profiles"]
        originals = {}
        backfill[tag] = {}
        for method in METHODS:
            backfill[tag][method] = {}
            for profile in EXPORTED:
                folder = OUT/"predictions"/tag/method/profile
                archived = None
                if method == "baseline":
                    key = "f2" if profile in ("saved_f2","calibrated_f2") else profile
                    archived = ARTIFACTS/"evaluation"/tag/f"floor-{FLOOR:g}"/"calibration_selected"/key
                anchors = verify_tables(folder,records,profiles[method][profile],archived)
                tables += len(anchors)
                if profile.startswith("review_"):
                    rate = int(profile.split("_")[-1])
                    assert profiles[method][profile]["0.3"]["selections"]==SLOTS[rate]
                    if method == "baseline":
                        originals[profile] = anchors
                    else:
                        original = originals[profile]
                        removed = sum(len(original[k]-ids) for k,ids in anchors.items())
                        added = sum(len(ids-original[k]) for k,ids in anchors.items())
                        assert removed==added
                        backfill[tag][method][profile] = dict(removed=removed,added=added)
    cases = [{
        k:x[k] for k in ("display","case","description","is_verified_negative","has_qualifying_path","features")
    } for x in diag["owner"]["candidates"]]
    with (gzip.open(OUT/"target_changes.tsv.gz","rt",newline="") as source,
          args.receipt.with_name("target_changes_primary_10h.tsv").open("w",newline="") as target):
        reader = csv.DictReader(source,delimiter="\t")
        writer = csv.DictWriter(target,reader.fieldnames,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(x for x in reader if x["profile"] == "review_10")
    cuts = {tag:{g:dict(group=doc["group"],fit=doc["fit"],selected=doc["selected"],
                       saved_f2=doc["original_f2"], methods={
                           m:{k: p["cutoff"] if p else None for k,p in row.items()} for m,row in doc["methods"].items()
                       }) for g,doc in rotations.items()} for tag,rotations in freeze["cuts"].items()}
    receipt = dict(recordings=len(records),exposure_hours=metrics["exposure_hours"],checked_raven_tables=tables,
                   inference_sha256=metrics["inference_sha256"],calibration_sha256=metrics["calibration_sha256"],
                   full_metrics_sha256=digest(OUT/"metrics.json"), diagnostics_sha256=digest(OUT/"diagnostics.json"),
                   target_changes_sha256=metrics["target_changes_sha256"],
                   points=compact_points(metrics["fits"]), owner_case_features=cases, calibration_cuts=cuts,
                   review_candidates_replaced=backfill,
                   close_pair=diag["close_pair"], long_trills=diag["long_trills"])
    dump(args.receipt,receipt)
    print(f"Verified preserved baseline identities, both IoUs and {tables} Raven tables")


if __name__ == "__main__":
    main()
