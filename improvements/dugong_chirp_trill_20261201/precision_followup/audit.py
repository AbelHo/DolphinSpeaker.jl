"""Audit the published April detections without changing or rescoring June."""
from collections import Counter, defaultdict
import json

import numpy as np

from data import HERE, RESEARCH, april_files, boxes_of, prediction_hits, rows, target_map
from scoring import dump

CATEGORY = ("matched", "timing_compatible_duplicate_with_band", "timing_compatible_duplicate_time_only",
            "timing_near_target", "other_annotation_overlap", "distant_in_target_file", "file_without_targets")
SLICES = {
    "mid_hz": (0, 1000, 2000, 4000, 6000, 8000, 10000, 13000, 16001),
    "duration": (0, .04, .08, .16, .32, .64, 1.28, 2.56, 4, 25),
    "head": (0, 1, 2),
    "score": (0, .11, .15, .2, .3, .4, .5, .65, .8, 1.01),
}


def audit(items, threshold):
    summaries, annotation_types, strata = Counter(), Counter(), defaultdict(Counter)
    rows_by_file = {}
    for item in items:
        det = rows(item, item.fold, "published", threshold)
        matched = prediction_hits(item, det) >= 0
        near, eligible, coincident = target_map(det, boxes_of(item.truth))
        other = defaultdict(list)
        for label in item.recording.labels:
            if label.kind not in ("chirp", "trill", "checkpoint") and label.end > label.start:
                other[label.kind].append(label)
        groups = np.select(
            [matched, coincident >= 0, eligible, near],
            [0, 1, 2, 3],
            default=5 if len(item.truth) else 6,
        )
        available = groups >= 5
        std = np.zeros(len(det), dtype=bool)
        for kind, labels in other.items():
            flag = np.zeros(len(det), dtype=bool)
            for label in labels:
                flag |= (det[:, 0] < label.end) & (det[:, 1] > label.start)
            annotation_types[kind] += int((flag & available).sum())
            std |= flag
        groups[available & std] = 4
        counts = Counter(CATEGORY[i] for i in groups)
        summaries.update(counts)
        rows_by_file[item.key] = dict(counts)
        columns = ((det[:,2] + det[:,3])/2, det[:,1]-det[:,0], det[:,7], det[:,4])
        for (name, boundaries), values in zip(SLICES.items(), columns):
            bins = np.searchsorted(boundaries, values, side="right") - 1
            assert (bins >= 0).all() and (bins < len(boundaries)-1).all()
            for i, group in zip(bins, groups):
                strata[name][f"{boundaries[i]:g} to {boundaries[i+1]:g} | {CATEGORY[group]}"] += 1
    assert summaries["matched"] == 974
    assert sum(summaries.values()) - summaries["matched"] == 313801
    return dict(cutoff=threshold, counts=dict(summaries), annotation_kind_counts=dict(annotation_types),
                strata={k:dict(v) for k,v in strata.items()}, files=rows_by_file, intervals=SLICES)


if __name__ == "__main__":
    cutoff = json.loads((RESEARCH / "frozen_april.json").read_text())["cutoff"]
    result = audit(april_files(), cutoff)
    dump(HERE / "artifacts" / "audit.json", result)
    print(result["counts"])
