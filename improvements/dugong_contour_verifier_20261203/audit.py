"""Trace calibration or held misses to proposal and verifier decisions."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

import numpy as np

from common import ARTIFACTS, GROUPS, SR, TABLES, april, dump
from engine import analysis_root, rotation
from event import intervals, match
from generators import proposal_path
from metrics import _matching, _strata
from scoring import viable_predictions


def selected_ids(pairs):
    return {i: j for i, j, _ in pairs}


def cause(raw, time_pass, eligible_band, label):
    if eligible_band:
        return "competing maximum-cardinality match"
    if time_pass:
        return "time-compatible but wrong band"
    near = raw[(raw[:, 0] < label.end) & (raw[:, 1] > label.start)]
    return "overlapping peak with insufficient time IoU" if len(near) else "no overlapping raw peak"


def summarize(record, raw, suppressed, admitted, scores, cutoff):
    truth = record.targets
    times = intervals(truth)
    valid = admitted[scores >= cutoff]
    raw_time = selected_ids(match(times, raw[:, :2], .30))
    raw_joint = selected_ids(_matching(truth, raw, .30, .10))
    supp_joint = selected_ids(_matching(truth, suppressed, .30, .10))
    admit_time = selected_ids(match(times, admitted[:, :2], .30))
    admit_joint = selected_ids(_matching(truth, admitted, .30, .10))
    final = selected_ids(match(times, valid[:, :2], .30))
    final_joint = selected_ids(_matching(truth, valid, .30, .10))
    strata = {name: set(indices) for name, indices in _strata(truth).items()}
    rows = []
    for i, label in enumerate(truth):
        if i in final_joint:
            reason = "verified timing and band match"
        elif i in admit_joint:
            reason = "verifier cut or event competition"
        elif i in supp_joint:
            reason = "admission floor"
        elif i in raw_joint:
            reason = "time-and-band suppression"
        else:
            near = viable_predictions(times[i:i+1], raw, .30)
            overlap = np.minimum(near[:, 3], label.high) - np.maximum(near[:, 2], label.low)
            union = np.maximum(near[:, 3], label.high) - np.minimum(near[:, 2], label.low)
            reason = cause(raw, len(near) > 0, (overlap >= .10*union).any(), label)
        rows.append(dict(recording=record.key, source_table=TABLES.get(record.path.parent.name),
                         selection=label.selection, original_disposition=label.kind, note=label.note,
                         start_sample=round(label.start*SR), end_sample=round(label.end*SR),
                         low_hz=label.low, high_hz=label.high, raw_time_match=i in raw_time,
                         suppressed_band_match=i in supp_joint, admission_time_match=i in admit_time,
                         admission_band_match=i in admit_joint, selected_timing_match=i in final,
                         selected_band_match=i in final_joint, band_ledger=reason,
                         strata=[name for name, indices in strata.items() if i in indices]))
    matched = np.zeros(len(admitted), bool)
    matched[list(admit_time.values())] = True
    return rows, scores[matched], scores[~matched]


def run(args):
    records, regions, _ = april(args.artifacts)
    stats, ledger, grouped = defaultdict(Counter), [], defaultdict(lambda: [[], []])
    for group in GROUPS:
        split = rotation(group)
        target = group if args.cohort == "held" else split.calibration
        root = analysis_root(args.artifacts, split, args.floor, args.tag)
        calibration = json.loads((root / "calibration.json").read_text())
        arm = args.arm or calibration["selected"]
        cutoff = calibration["arms"][arm]["cutoffs"][args.profile]
        if cutoff is None:
            stats["infeasible"][group] += 1
            continue
        for r in regions[target]:
            record = records[r.key]
            source = proposal_path(args.artifacts, split.fitting, target, r.key)
            with np.load(source, allow_pickle=False) as p:
                raw, reduced = p["raw"], p["reduced"]
            admitted = reduced[reduced[:, 4] >= args.floor]
            with np.load(root / "scores" / target / f"{r.key}.npz", allow_pickle=False) as p:
                scores = p[arm]
            rows, matched, unmatched = summarize(record, raw, reduced, admitted, scores, cutoff)
            counts = grouped[(group, record.path.stem[:8])]
            counts[0].append(matched)
            counts[1].append(unmatched)
            for row in rows:
                row["rotation"] = group
                ledger.append(row)
                stats[row["original_disposition"]][row["band_ledger"]] += 1
    quantiles = {}
    for (fold, date), values in grouped.items():
        quantiles[f"{fold}/{date}"] = {}
        for name, chunks in zip(("timing_matched", "unmatched"), values):
            scores = np.concatenate(chunks)
            quantiles[f"{fold}/{date}"][name] = dict(n=len(scores),
                 p05_p50_p95=np.quantile(scores,[.05,.5,.95]).tolist() if len(scores) else None)
    return dict(cohort=args.cohort, floor=args.floor, profile=args.profile, ledger=ledger,
                stage_counts={k:dict(v) for k,v in stats.items()}, score_quantiles=quantiles)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--floor", type=float, default=.075, choices=(.075,.05))
    parser.add_argument("--tag", default="box-only")
    parser.add_argument("--cohort", choices=("calibration","held"), default="calibration")
    parser.add_argument("--profile", choices=("f2","f1","recall_first"), default="f2")
    parser.add_argument("--arm")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    dump(args.output, run(args))


if __name__ == "__main__":
    main()
