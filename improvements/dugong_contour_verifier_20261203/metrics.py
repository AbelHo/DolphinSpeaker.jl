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
from scoring import threshold_curve, viable_predictions  # noqa: E402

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
    return top_mask(files, slots)


def top_mask(files, slots):
    if slots < 0:
        raise ValueError("Review slots must be nonnegative")
    files = sorted(files, key=lambda x: x.recording.key)
    result = {x.recording.key: np.zeros(len(x.boxes), dtype=bool) for x in files}
    n = sum(len(x.boxes) for x in files)
    if not slots or not n:
        return result
    if slots >= n:
        return {key: np.ones_like(mask) for key, mask in result.items()}
    scores = np.concatenate([item.scores for item in files])
    cutoff = np.partition(scores, n - slots)[n - slots]
    remaining = slots - int((scores > cutoff).sum())
    for item in files:
        mask = item.scores > cutoff
        if remaining:
            equal = np.flatnonzero(item.scores == cutoff)
            rows = item.boxes[equal]
            order = np.lexsort((equal, rows[:, 7], rows[:, 5], rows[:, 3],
                                rows[:, 2], rows[:, 1], rows[:, 0]))
            take = equal[order[:remaining]]
            mask[take] = True
            remaining -= len(take)
        result[item.recording.key] = mask
    assert not remaining
    return result


def _matching(truth, rows, iou, band_iou=None):
    """Maximum-cardinality matching; optional band IoU constrains eligible edges."""
    if not len(truth) or not len(rows):
        return []
    # Restrict the assignment matrix to rows with a possible temporal edge.
    index = viable_predictions(intervals(truth), np.column_stack((rows, np.arange(len(rows)))), iou)
    if not len(index):
        return []
    indices = index[:, -1].astype(int)
    rows = rows[indices]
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
    return [(int(i), int(indices[j]), float(temporal[i, j])) for i, j in zip(ti, pi) if valid[i, j]]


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


def _strata(truth):
    centers = np.asarray([(x.start + x.end) / 2 for x in truth])
    count = (abs(centers[:, None] - centers[None, :]) <= 10).sum(axis=1)
    return {
        "faint": np.flatnonzero([label.faint for label in truth]),
        "isolated": np.flatnonzero(count == 1),
        "high_band": np.flatnonzero([(x.low + x.high)/2 >= 8000 for x in truth]),
    }


def _summary(truth, rows, hours, iou, _annotations=None):
    return _summaries([(truth, rows, hours)], iou)


def _summaries(recordings, iou):
    # Recording-relative times only identify a candidate inside its own recording.
    tp, positives, predictions, hours, band_compatible = 0, 0, 0, 0., 0
    timing, confusion = [], Counter()
    by_kind, kind_hits, by_sub, sub_hits = Counter(), Counter(), Counter(), Counter()
    type_timing = {kind: [] for kind in KINDS}
    for truth, rows, exposure in recordings:
        pairs = match(intervals(truth), rows[:, :2], iou)
        matched = {i for i, _, _ in pairs}
        tp += len(pairs)
        positives += len(truth)
        predictions += len(rows)
        hours += exposure
        by_kind.update(label.kind for label in truth)
        kind_hits.update(truth[i].kind for i in matched)
        for name, ids in _strata(truth).items():
            by_sub[name] += len(ids)
            sub_hits[name] += sum(i in matched for i in ids)
        for i, j, overlap in pairs:
            target, row = truth[i], rows[j]
            timing.append((row[0] - target.start, row[1] - target.end, overlap))
            type_timing[target.kind].append((row[0] - target.start, row[1] - target.end))
            predicted = KINDS[int(row[5])] if int(row[5]) in (0, 1) else "unknown"
            confusion[f"{target.kind}->{predicted}"] += 1
            band_compatible += int(row[2] <= (target.low + target.high) / 2 <= row[3])
    fp, fn = predictions - tp, positives - tp
    type_counts = {name: dict(tp=kind_hits[name], total=by_kind[name],
                              recall=kind_hits[name]/by_kind[name] if by_kind[name] else None)
                   for name in KINDS}
    subgroup = {name: dict(tp=int(sub_hits[name]), total=by_sub[name],
                           recall=float(sub_hits[name]/by_sub[name]) if by_sub[name] else None)
                for name in ("faint", "isolated", "high_band")}
    t = np.asarray(timing, dtype=float).reshape(-1, 3)
    return {"tp": tp, "unmatched": fp, "fp": fp, "fn": fn,
            "precision": tp / predictions if predictions else None,
            "recall": tp / positives if positives else None,
            "f1": _f1(tp, fp, fn), "f2": _f2(tp, fp, fn),
            "detections_per_hour": predictions / hours if hours else None,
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
    return _summaries(((_truth(item), rows_by_key[item.recording.key], _hours(item)) for item in items), iou)


def _circular_shift(rows, duration, fraction=TIME_SHIFT_FRACTION):
    """Rotate centers within each file, clipping at the file edge without adding rows."""
    shifted = rows.copy()
    if len(rows) and duration > 0:
        shifted[:, 6] = (rows[:, 6] + duration*fraction) % duration
        delta = shifted[:, 6] - rows[:, 6]
        shifted[:, :2] = np.clip(rows[:, :2] + delta[:, None], 0., duration)
    return shifted


def _curves(files):
    curve = [_curve_row(x) for x in threshold_curve(_blocks(files), iou=0.30)]
    from sklearn.metrics import auc, roc_curve

    all_scores, all_labels = [], []
    for item in files:
        matches = match(intervals(_truth(item)), item.boxes[:, :2], .30)
        y = np.zeros(len(item.boxes), dtype=bool)
        for _, j, _ in matches:
            y[j] = True
        all_scores.append(item.scores)
        all_labels.append(y)
    scores = np.concatenate(all_scores) if all_scores else np.empty(0)
    labels = np.concatenate(all_labels) if all_labels else np.empty(0, dtype=bool)
    roc, area = [], None
    if labels.any() and (~labels).any():
        false, true, _ = roc_curve(labels, scores)
        area = float(auc(false, true))
        take = np.linspace(0, len(false)-1, min(2048, len(false)), dtype=int)
        roc = np.c_[false[take], true[take]].tolist()
    return curve, {"precision_recall": [(x["precision"], x["tp"]/sum(x["totals"]))
                                         for x in curve if sum(x["totals"])],
                   "candidate_roc": roc, "candidate_auc": area}


def evaluate(files, selected=None, destination=None, *, diagnostics=True, curves=True):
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
    if not diagnostics:
        if destination is not None:
            from scoring import dump
            dump(Path(destination) / "metrics.json", output)
        return output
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
    joint_stages = {}
    for name, field in (("raw", "raw"), ("suppressed", "reduced"), ("admission", "boxes")):
        counts = Counter()
        for item in files:
            truth = _truth(item)
            pairs = _matching(truth, getattr(item, field), .30, BAND_IOU)
            counts.update(truth[i].kind for i, _, _ in pairs)
        joint_stages[name] = {kind: counts[kind] for kind in KINDS}
    for item in files:
        truth, rows = _truth(item), item.boxes
        timing_ceiling["tp"] += len(match(intervals(truth), rows[:, :2], 0.30))
        joint["tp"] += len(_matching(truth, rows, 0.30, BAND_IOU))
        timing_ceiling["truth"] += len(truth); timing_ceiling["detections"] += len(rows)
        joint["truth"] += len(truth); joint["detections"] += len(rows)
        duration = item.recording.frames / SR
        if duration:
            moved = _circular_shift(selected_rows[item.recording.key], duration)
            shifted["tp"] += len(match(intervals(truth), moved[:, :2], 0.30))
            shifted["truth"] += len(truth); shifted["detections"] += len(moved)
    output["ceilings"] = {"timing_only": _ceiling(timing_ceiling), "joint_time_band": _ceiling(joint),
                          "joint_band_iou": BAND_IOU, "joint_stages_by_type": joint_stages,
                          "time_shift_37_percent": _ceiling(shifted)}
    if curves:
        curve, plotted = _curves(files)
        hours = sum(_hours(item) for item in files)
        output["curves"] = {"event_pr_froc": curve, **plotted,
                            "froc": [(x["fp"] / hours if hours else 0.0, x["recalls"]) for x in curve]}
    if destination is not None:
        _write_results(Path(destination), output)
    return output


def _ceiling(tally):
    tp, total, det = tally["tp"], tally["truth"], tally["detections"]
    return {**tally, "unmatched": det - tp, "fn": total - tp,
            "recall": tp / total if total else None,
            "precision": tp / det if det else None}


def _write_results(destination, result):
    destination.mkdir(parents=True, exist_ok=True)
    from scoring import dump
    dump(destination / "metrics.json", result)
    if "curves" not in result:
        return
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
