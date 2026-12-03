"""Evaluate returned observations on held scores without changing Raven truth."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from common import ARTIFACTS, SR, april, digest, dump
from corpus import Region
from engine import analysis_root, load_models, rotation
from event import match
from features import extract
from generators import proposal_path
from infer import score_networks
from labels import Label
from metrics import _matching
from pilot_run import configure


def target(row, key, index):
    kinds = set(row["classes"]) & {"chirp", "trill"}
    if "uncertain" in row["classes"] or len(kinds) != 1 or row["confidence"] == "low":
        return None
    return Label(key, str(index), row["start_sample"]/SR, row["end_sample"]/SR,
                 row["low_hz"], row["high_hz"], next(iter(kinds)), False, "blind reviewer")


def enough_band(boxes, row):
    return (boxes[:, 2] < row["high_hz"]) & (boxes[:, 3] > row["low_hz"])


def coherent(first, other):
    return (len(first["annotations"]) == len(other["annotations"]) and
            {c for a in first["annotations"] for c in a["classes"]} ==
            {c for a in other["annotations"] for c in a["classes"]})


def run(args):
    records, _regions, _inventory = april(args.artifacts)
    device = configure()
    raw = json.loads(args.overlay.read_text())
    if raw.get("schema") != "dugong-review-overlay-v1":
        raise ValueError("Import a validated overlay before scoring returned annotations")
    key = json.loads(args.key.read_text())["items"]
    unique = {}
    for item in sorted(raw["items"], key=lambda x: x["item_id"]):
        unique.setdefault(item["unique_id"], []).append(item)
    headline, errors, observed_trace, trace_total = Counter(), [], 0, 0
    results, disagreements, inactive = {}, [], []
    for ident, repeats in unique.items():
        item = repeats[0]
        source = key[item["item_id"]]
        if (item["recording"], item["group"], item["unique_id"]) != (
                source["recording"], source["group"], source["unique_id"]):
            raise ValueError(f"Review identity mismatch: {ident}")
        if len(repeats) == 2 and not coherent(*repeats):
            disagreements.append(ident)
            continue
        if source["category"] not in ("continuous", "control"):
            continue
        record = records[item["recording"]]
        fold = rotation(item["group"])
        root = analysis_root(args.artifacts, fold, args.floor, args.tag)
        cuts = json.loads((root / "calibration.json").read_text())
        arm = cuts["selected"] if args.arm is None else args.arm
        cutoff = cuts["arms"][arm]["cutoffs"]["f2"]
        p = proposal_path(args.artifacts, fold.fitting, fold.evaluation, record.key)
        with np.load(p, allow_pickle=False) as f:
            source_boxes = f["reduced"]
        available = source_boxes[source_boxes[:, 4] >= args.floor]
        with np.load(root / "scores" / fold.evaluation / f"{record.key}.npz", allow_pickle=False) as f:
            rank = f[arm]
        a, b = (item[field]/SR for field in ("reviewed_start_sample", "reviewed_end_sample"))
        selected = (rank >= cutoff) & (available[:, 0] >= a) & (available[:, 1] <= b)
        truth, supported = [], []
        for i, annotation in enumerate(item["annotations"]):
            label = target(annotation, record.key, i)
            if label is None:
                classes = set(annotation["classes"])
                if "uncertain" in classes or classes & {"chirp", "trill"}:
                    selected &= ~((available[:, 0] < annotation["end_sample"]/SR)
                                  & (available[:, 1] > annotation["start_sample"]/SR)
                                  & enough_band(available, annotation))
                continue
            truth.append(label)
            supported.append(annotation["points"] if annotation["visibility"] == "clear" else [])
        boxes = available[selected]
        if source["category"] == "continuous":
            pairs = match(np.asarray([[x.start, x.end] for x in truth], dtype=float).reshape(-1, 2),
                          boxes[:, :2], .30)
            tp, fp, fn = len(pairs), len(boxes)-len(pairs), len(truth)-len(pairs)
            headline.update(windows=1, reviewed_samples=round((b-a)*SR), tp=tp, unmatched=fp, fn=fn)
            results[ident] = dict(recording=record.key, tp=tp, unmatched=fp, fn=fn)
        if not any(supported):
            continue
        trace_total += sum(map(len, supported))
        networks, _ = load_models(root, [arm], device)
        if not networks or next(iter(networks.values())).trace is None:
            inactive.append(ident)
            continue
        pairs = _matching(truth, boxes, .30, .10)
        trace_boxes = np.asarray([boxes[j] for i, j, _ in pairs if supported[i]], dtype=float).reshape(-1,8)
        region = Region(record.key, 0, record.frames, 0)
        x = extract(record, region, trace_boxes)
        _, points = score_networks(record, region, trace_boxes, x, networks, device,
                                   trace_mask=np.ones(len(trace_boxes), dtype=bool))
        eligible = [supported[i] for i, _, _ in pairs if supported[i]]
        for j, hand in enumerate(eligible):
            for mark in hand:
                if points.get(j):
                    nearest = min(points[j], key=lambda pt: abs(pt[0]-mark["sample"]/SR))
                    if abs(nearest[0]-mark["sample"]/SR) <= .008:
                        observed_trace += 1
                        errors.append(abs(nearest[1]-mark["frequency_hz"]))
    return dict(overlay_sha256=digest(args.overlay), cohort="April development reviewer windows",
                archive_diagnostic_items_only=True, nonresponse_excluded=True,
                continuous_windows=dict(headline), by_window=results, repeat_disagreements=disagreements,
                trace=dict(points=trace_total, covered=observed_trace, missing=trace_total-observed_trace,
                           inactive_items=inactive, tolerance_ms=8,
                           median_absolute_hz=float(np.median(errors)) if errors else None,
                           p90_absolute_hz=float(np.quantile(errors,.9)) if errors else None))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--overlay", type=Path, required=True)
    parser.add_argument("--key", type=Path, default=ARTIFACTS / "review/private/key.json")
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--floor", type=float, default=.075, choices=(.075,.05))
    parser.add_argument("--tag", default="box-only")
    parser.add_argument("--arm")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    dump(args.output, run(args))


if __name__ == "__main__":
    main()
