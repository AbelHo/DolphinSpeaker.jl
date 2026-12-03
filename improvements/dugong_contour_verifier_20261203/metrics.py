"""Natural-prevalence event metrics for the contour-verifier experiment.

``Scored.boxes`` is the admission-filtered N x 8 array used for evaluation;
``scores`` holds verifier ranking values aligned with boxes, while
``boxes[:, 4]`` remains the generator CNN confidence for common-pool identity.
``raw`` and ``reduced`` retain the generator's pre- and post-suppression rows
for stage ceilings. Every row uses the detector schema:
start, end, low Hz, high Hz, score, predicted type (0=chirp, 1=trill), center,
head. ``selected`` is an optional {recording.key: bool[N]} mapping aligned to
``boxes``. ``budget(files, rate)`` returns the same mapping.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linear_sum_assignment

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "dugong_chirp_trill_20261201"
RIDGE = HERE.parent / "tonal_ridge_20261128"
for _path in (str(RIDGE), str(OLD)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from corpus import KINDS, SR, Recording  # noqa: E402
from event import intervals, iou_matrix, match  # noqa: E402
from scoring import threshold_curve  # noqa: E402

IOUS = (0.30, 0.50)
BAND_IOU = 0.10
TIME_SHIFT_FRACTION = 0.37


@dataclass
class Scored:
    recording: Recording
    raw: np.ndarray
    reduced: np.ndarray
    boxes: np.ndarray
    scores: np.ndarray

    def __post_init__(self):
        self.raw = _rows(self.raw, "raw")
        self.reduced = _rows(self.reduced, "reduced")
        self.boxes = _rows(self.boxes, "boxes")
        self.scores = np.asarray(self.scores, dtype=np.float64).reshape(-1)
        if len(self.scores) != len(self.boxes):
            raise ValueError("scores must align with boxes")
        if not np.isfinite(self.scores).all():
            raise ValueError("scores must be finite")
        for name, rows in (("raw", self.raw), ("reduced", self.reduced), ("boxes", self.boxes)):
            if len(rows) and (not np.isfinite(rows[:, :5]).all() or np.any(rows[:, 1] < rows[:, 0])):
                raise ValueError(f"{name} contains invalid event rows")


@dataclass(frozen=True)
class _CurveBlock:
    region: object
    truth: list
    candidates: np.ndarray
    reduced: np.ndarray


def _rows(value, name):
    rows = np.asarray(value, dtype=np.float64)
    if rows.size == 0:
        return np.empty((0, 8), dtype=np.float64)
    if rows.ndim != 2 or rows.shape[1] != 8:
        raise ValueError(f"{name} must have shape (N, 8)")
    return rows


def _truth(item):
    return item.recording.targets


def _hours(item):
    return item.recording.frames / SR / 3600


def _blocks(files):
    blocks = []
    for item in files:
        ranked = item.boxes.copy()
        ranked[:, 4] = item.scores
        blocks.append(_CurveBlock(None, _truth(item), item.raw, ranked))
    return blocks


def _f1(tp, fp, fn):
    d = 2 * tp + fp + fn
    return 2 * tp / d if d else 0.0


def _f2(tp, fp, fn):
    d = 5 * tp + fp + 4 * fn
    return 5 * tp / d if d else 0.0


def _curve_row(row):
    tp = int(sum(row["hits"]))
    total = int(sum(row["totals"]))
    fp, fn = int(row["detections"] - tp), int(total - tp)
    return {**row, "tp": tp, "fp": fp, "fn": fn, "f1": _f1(tp, fp, fn), "f2": _f2(tp, fp, fn)}


def calibrate(files):
    """Choose common natural-prevalence F2/F1 cuts and a strict recall-first cut.

    Returns curves plus cutoffs and explicit recall-first feasibility. The
    recall-first cut is ``None`` when either type cannot exceed 90% recall;
    ``proposal_ceiling`` retains the best attainable minimum type recall.
    """
    files = list(files)
    curve = [_curve_row(x) for x in threshold_curve(_blocks(files), iou=0.30)]
    if not curve:
        curve = [_curve_row(dict(cutoff=1.0, detections=0, hits=[0, 0], totals=[0, 0],
                                 precision=0.0, recalls=[0.0, 0.0]))]
    # Tie order from the protocol: higher minimum per-type recall, fewer
    # detections, then higher cutoff.
    def tie(x):
        return (min(x["recalls"]), -x["detections"], x["cutoff"])
    f1_row = max(curve, key=lambda x: (x["f1"], *tie(x)))
    f2_row = max(curve, key=lambda x: (x["f2"], *tie(x)))
    feasible = [x for x in curve if min(x["recalls"]) > 0.90]
    rf_row = max(feasible, key=lambda x: (x["precision"], *tie(x))) if feasible else None
    ceiling = max(curve, key=lambda x: (min(x["recalls"]), x["precision"],
                                        -x["detections"], x["cutoff"]))
    return {
        "cutoffs": {"f2": f2_row["cutoff"], "f1": f1_row["cutoff"],
                    "recall_first": rf_row["cutoff"] if rf_row else None},
        "feasibility": {"recall_first": rf_row is not None,
                        "minimum_type_recall_required": 0.90,
                        "proposal_ceiling": ceiling},
        "operating_points": {"f2": f2_row, "f1": f1_row,
                             "recall_first": rf_row},
        "curve": curve,
    }


def budget(files, rate):
    """Select exactly round-half-up(rate * pooled audio hours) top-score boxes.

    Exact score ties are stable by recording key, then box coordinates/type/head,
    then original row index. Returned masks align with each item's ``boxes``.
    """
    if rate < 0:
        raise ValueError("rate must be nonnegative")
    files = list(files)
    slots = int(np.floor(sum(_hours(x) for x in files) * rate + 0.5))
    candidates = []
    for item in files:
        for i, row in enumerate(item.boxes):
            candidates.append((float(item.scores[i]), item.recording.key,
                               tuple(float(v) for v in row[:4]), int(row[5]), int(row[7]), i,
                               len(candidates)))
    candidates.sort(key=lambda x: (-x[0], x[1], x[2], x[3], x[4], x[5]))
    chosen = candidates[:slots]
    result = {x.recording.key: np.zeros(len(x.boxes), dtype=bool) for x in files}
    for _, key, _, _, _, index, _ in chosen:
        result[key][index] = True
    return result


def _matching(truth, rows, iou, band_iou=None):
    """Maximum-cardinality matching; optional band IoU constrains eligible edges."""
    if not len(truth) or not len(rows):
        return []
    temporal = iou_matrix(intervals(truth), rows[:, :2])
    valid = temporal >= iou
    if band_iou is not None:
        tlo = np.asarray([x.low for x in truth])[:, None]
        thi = np.asarray([x.high for x in truth])[:, None]
        overlap = np.maximum(0, np.minimum(thi, rows[None, :, 3]) - np.maximum(tlo, rows[None, :, 2]))
        union = np.maximum(thi, rows[None, :, 3]) - np.minimum(tlo, rows[None, :, 2])
        valid &= overlap / np.maximum(union, 1e-12) >= band_iou
    weights = np.where(valid, len(truth) + 1 + temporal, 0.0)
    ti, pi = linear_sum_assignment(weights, maximize=True)
    return [(int(i), int(j), float(temporal[i, j])) for i, j in zip(ti, pi) if valid[i, j]]


def _selection(item, selected):
    if selected is None:
        return np.ones(len(item.boxes), dtype=bool)
    if isinstance(selected, dict):
        mask = selected.get(item.recording.key)
    else:
        mask = selected
    if mask is None:
        return np.zeros(len(item.boxes), dtype=bool)
    mask = np.asarray(mask, dtype=bool).reshape(-1)
    if len(mask) != len(item.boxes):
        raise ValueError(f"selected mask for {item.recording.key} must align with boxes")
    return mask


def _strata(truth, annotations=None):
    isolated, faint, high = [], [], []
    annotations = truth if annotations is None else annotations
    for i, label in enumerate(truth):
        if label.faint:
            faint.append(i)
        if (label.low + label.high) / 2 >= 8000:
            high.append(i)
        # The definition uses any other annotated center, including non-target
        # dispositions, while denominators remain chirp/trill truth only.
        center = (label.start + label.end) / 2
        if not any(other is not label and abs((other.start + other.end) / 2 - center) <= 10
                   for other in annotations):
            isolated.append(i)
    return {"faint": faint, "isolated": isolated, "high_band": high}


def _summary(truth, rows, hours, iou, annotations=None):
    pairs = match(intervals(truth), rows[:, :2], iou)
    tp, fp, fn = len(pairs), len(rows) - len(pairs), len(truth) - len(pairs)
    hit_ids = {i for i, _, _ in pairs}
    type_counts = {}
    for kind in KINDS:
        total = [i for i, x in enumerate(truth) if x.kind == kind]
        hits = sum(i in hit_ids for i in total)
        type_counts[kind] = {"tp": hits, "total": len(total),
                             "recall": hits / len(total) if total else None}
    subgroup = {}
    for name, ids in _strata(truth, annotations).items():
        hits = sum(i in hit_ids for i in ids)
        subgroup[name] = {"tp": hits, "total": len(ids),
                          "recall": hits / len(ids) if ids else None}
    timing, confusion, band_compatible = [], Counter(), 0
    type_timing = {kind: [] for kind in KINDS}
    for i, j, overlap in pairs:
        target, row = truth[i], rows[j]
        timing.append((row[0] - target.start, row[1] - target.end, overlap))
        type_timing[target.kind].append((row[0] - target.start, row[1] - target.end))
        predicted = KINDS[int(row[5])] if int(row[5]) in (0, 1) else "unknown"
        confusion[f"{target.kind}->{predicted}"] += 1
        band_compatible += row[2] <= (target.low + target.high) / 2 <= row[3]
    t = np.asarray(timing, dtype=float).reshape(-1, 3)
    return {"tp": tp, "unmatched": fp, "fp": fp, "fn": fn,
            "precision": tp / len(rows) if len(rows) else None,
            "recall": tp / len(truth) if len(truth) else None,
            "f1": _f1(tp, fp, fn), "f2": _f2(tp, fp, fn),
            "detections_per_hour": len(rows) / hours if hours else None,
            "unmatched_per_hour": fp / hours if hours else None,
            "hours": hours, "by_type": type_counts, "subgroups": subgroup,
            "predicted_type_confusion": dict(confusion),
            "band_center_compatible": band_compatible,
            "band_center_compatibility": band_compatible / tp if tp else None,
            "timing_by_truth_type": {kind: {
                "median_abs_start_ms": float(np.median(np.abs(np.asarray(values)[:, 0])) * 1000) if values else None,
                "median_abs_end_ms": float(np.median(np.abs(np.asarray(values)[:, 1])) * 1000) if values else None}
                for kind, values in type_timing.items()},
            "timing": {"median_signed_start_ms": float(np.median(t[:, 0]) * 1000) if len(t) else None,
                       "median_signed_end_ms": float(np.median(t[:, 1]) * 1000) if len(t) else None,
                       "median_abs_start_ms": float(np.median(np.abs(t[:, 0])) * 1000) if len(t) else None,
                       "median_abs_end_ms": float(np.median(np.abs(t[:, 1])) * 1000) if len(t) else None,
                       "median_iou": float(np.median(t[:, 2])) if len(t) else None}}


def _date(item):
    return item.recording.path.stem[:8]


def _aggregate(items, rows_by_key, iou):
    truth = [x for item in items for x in _truth(item)]
    annotations = [label for item in items for label in item.recording.labels]
    rows = [rows_by_key[item.recording.key] for item in items]
    pred = np.concatenate(rows) if rows else np.empty((0, 8))
    hours = sum(_hours(item) for item in items)
    return _summary(truth, pred, hours, iou, annotations)


def _circular_shift(rows, duration, fraction=TIME_SHIFT_FRACTION):
    """Rotate intervals within a file, splitting only intervals across EOF."""
    if not len(rows) or duration <= 0:
        return rows.copy()
    shifted = []
    offset = duration * fraction
    for row in rows:
        length = min(max(0.0, row[1] - row[0]), duration)
        start = (row[0] + offset) % duration
        stop = start + length
        if stop <= duration:
            copy = row.copy(); copy[0], copy[1] = start, stop; shifted.append(copy)
        else:
            first = row.copy(); first[0], first[1] = start, duration; shifted.append(first)
            second = row.copy(); second[0], second[1] = 0.0, stop - duration; shifted.append(second)
    return np.asarray(shifted, dtype=np.float64).reshape(-1, 8)


def _curves(files):
    curve = [_curve_row(x) for x in threshold_curve(_blocks(files), iou=0.30)]
    roc, pr = [], []
    # Candidate ROC labels are assigned by a one-to-one maximum match at the
    # permissive admission pool; this is a candidate-level diagnostic only.
    all_scores, all_labels = [], []
    for item in files:
        truth = _truth(item)
        matched = {j for _, j, _ in match(intervals(truth), item.boxes[:, :2], 0.30)}
        y = np.zeros(len(item.boxes), dtype=bool)
        if matched:
            y[list(matched)] = True
        all_scores.append(item.scores)
        all_labels.append(y)
    scores = np.concatenate(all_scores) if all_scores else np.empty(0)
    labels = np.concatenate(all_labels) if all_labels else np.empty(0, dtype=bool)
    if len(scores):
        positives, negatives = int(labels.sum()), int((~labels).sum())
        cuts = np.unique(scores)
        if len(cuts) > 2048:
            cuts = cuts[np.linspace(0, len(cuts) - 1, 2048, dtype=np.int64)]
        for cut in cuts:
            sel = scores >= cut
            tp = int(np.sum(labels & sel)); fp = int(np.sum(~labels & sel))
            fn, tn = positives - tp, negatives - fp
            pr.append((tp / (tp + fp) if tp + fp else 0.0,
                       tp / (tp + fn) if tp + fn else 0.0))
            roc.append((fp / (fp + tn) if fp + tn else 0.0,
                        tp / (tp + fn) if tp + fn else 0.0))
    return curve, {"precision_recall": pr, "candidate_roc": roc}


def evaluate(files, selected=None, destination=None):
    """Evaluate one set of per-recording scored arrays at IoU .30 and .50.

    ``destination`` optionally writes compact JSON and PR/FROC/ROC plots.
    Selected predictions are box-aligned; stage ceilings use raw, reduced,
    and admission-filtered boxes independently.
    """
    files = list(files)
    masks = {x.recording.key: _selection(x, selected) for x in files}
    selected_rows = {x.recording.key: x.boxes[masks[x.recording.key]] for x in files}
    output = {"thresholds": {}, "stages": {}, "by_recording": {}, "by_date": {}, "by_folder": {}}
    for iou in IOUS:
        output["thresholds"][str(iou)] = _aggregate(files, selected_rows, iou)
    primary = output["thresholds"]["0.3"]
    primary["original_goal_gate"] = {
        "pass": (all(primary["by_type"][kind]["recall"] is not None
                      and primary["by_type"][kind]["recall"] > 0.90 for kind in KINDS)
                 and primary["precision"] is not None and primary["precision"] > 0.80),
        "required_each_type_recall_gt": 0.90,
        "required_pooled_precision_gt": 0.80,
    }
    for item in files:
        key = item.recording.key
        rows = selected_rows[key]
        output["by_recording"][key] = {str(i): _summary(_truth(item), rows, _hours(item), i, item.recording.labels) for i in IOUS}
    for grouping, key_fn in (("by_date", _date), ("by_folder", lambda x: x.recording.path.parent.name)):
        groups = defaultdict(list)
        for item in files:
            groups[key_fn(item)].append(item)
        output[grouping] = {key: {str(i): _aggregate(group, selected_rows, i) for i in IOUS}
                            for key, group in sorted(groups.items())}
    target = lambda item: bool(_truth(item))
    output["exposure"] = {
        "with_targets": _aggregate([x for x in files if target(x)], selected_rows, 0.30),
        "without_targets": _aggregate([x for x in files if not target(x)], selected_rows, 0.30),
    }
    output["paired_day_sensitivity"] = {}
    dates = sorted({_date(item) for item in files})
    for date in dates:
        group = [item for item in files if _date(item) == date]
        selected_day = _aggregate(group, selected_rows, 0.30)
        admitted_day = _aggregate(group, {x.recording.key: x.boxes for x in group}, 0.30)
        output["paired_day_sensitivity"][date] = {
            "selected": selected_day, "admission": admitted_day,
            "delta_tp": selected_day["tp"] - admitted_day["tp"],
            "delta_unmatched_per_hour": selected_day["unmatched_per_hour"] - admitted_day["unmatched_per_hour"]
            if selected_day["unmatched_per_hour"] is not None and admitted_day["unmatched_per_hour"] is not None else None,
            "delta_f2": selected_day["f2"] - admitted_day["f2"],
        }
    stage = {}
    for name, rows_for in (("raw", lambda x: x.raw), ("suppressed", lambda x: x.reduced),
                           ("admission", lambda x: x.boxes), ("selected", lambda x: selected_rows[x.recording.key])):
        stage[name] = {str(i): _aggregate(files, {x.recording.key: rows_for(x) for x in files}, i) for i in IOUS}
    output["stages"] = stage
    # Joint ceiling rematches only pairs compatible in both time and band.
    joint = {"tp": 0, "truth": 0, "detections": 0}
    timing_ceiling = {"tp": 0, "truth": 0, "detections": 0}
    shifted = {"tp": 0, "truth": 0, "detections": 0}
    for item in files:
        truth, rows = _truth(item), item.boxes
        timing_ceiling["tp"] += len(match(intervals(truth), rows[:, :2], 0.30))
        joint["tp"] += len(_matching(truth, rows, 0.30, BAND_IOU))
        timing_ceiling["truth"] += len(truth); timing_ceiling["detections"] += len(rows)
        joint["truth"] += len(truth); joint["detections"] += len(rows)
        duration = item.recording.frames / SR
        if duration:
            moved = _circular_shift(rows, duration)
            shifted["tp"] += len(match(intervals(truth), moved[:, :2], 0.30))
            shifted["truth"] += len(truth); shifted["detections"] += len(moved)
    output["ceilings"] = {"timing_only": _ceiling(timing_ceiling), "joint_time_band": _ceiling(joint),
                          "joint_band_iou": BAND_IOU,
                          "time_shift_37_percent": _ceiling(shifted)}
    curve, diagnostics = _curves(files)
    output["curves"] = {"event_pr_froc": curve, **diagnostics,
                        "froc": [(x["fp"] / sum(_hours(y) for y in files)
                                  if sum(_hours(y) for y in files) else 0.0, x["recalls"]) for x in curve]}
    if destination is not None:
        _write_results(Path(destination), output)
    return output


def _ceiling(tally):
    tp, total, det = tally["tp"], tally["truth"], tally["detections"]
    return {**tally, "unmatched": det - tp, "fn": total - tp,
            "recall": tp / total if total else None,
            "precision": tp / det if det else None}


def _write_results(destination, result):
    import json
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "metrics.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        return
    pr = result["curves"]["precision_recall"]
    roc = result["curves"]["candidate_roc"]
    froc = result["curves"]["froc"]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    if pr:
        axes[0].plot([x[1] for x in pr], [x[0] for x in pr]); axes[0].set(xlabel="Recall", ylabel="Precision", title="Event PR")
    if froc:
        axes[1].plot([x[0] for x in froc], [np.mean(x[1]) for x in froc]); axes[1].set(xlabel="Unmatched/hour", ylabel="Mean type recall", title="Event FROC")
    if roc:
        axes[2].plot([x[0] for x in roc], [x[1] for x in roc]); axes[2].set(xlabel="Candidate false-positive rate", ylabel="Candidate true-positive rate", title="Candidate ROC")
    fig.tight_layout(); fig.savefig(destination / "metrics_curves.png", dpi=150); plt.close(fig)
