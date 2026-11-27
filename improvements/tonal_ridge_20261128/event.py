"""One-to-one Raven matching and label-independent candidate consolidation."""
from collections import Counter
import numpy as np
from numba import njit
from scipy.optimize import linear_sum_assignment

from labels import TARGETS


def intervals(labels):
    return np.asarray([(label.start, label.end) for label in labels], dtype=np.float64).reshape(-1, 2)


def iou_matrix(truth, pred):
    start = np.maximum(truth[:, 0, None], pred[:, 0])
    end = np.minimum(truth[:, 1, None], pred[:, 1])
    union = np.maximum(truth[:, 1, None], pred[:, 1]) - np.minimum(truth[:, 0, None], pred[:, 0])
    return np.maximum(0, end - start) / np.maximum(1e-12, union)


def match(truth, pred, threshold):
    if len(truth) == 0 or len(pred) == 0:
        return []
    order = np.argsort(pred[:, 0], kind="stable")
    sorted_pred = pred[order]
    longest = np.max(sorted_pred[:, 1] - sorted_pred[:, 0])
    possibilities = []
    truth_ids = []
    for index, (start, end) in enumerate(truth):
        lo = np.searchsorted(sorted_pred[:, 0], start - longest, side="left")
        hi = np.searchsorted(sorted_pred[:, 0], end, side="left")
        candidate_ids = np.arange(lo, hi)
        if not len(candidate_ids):
            continue
        overlap = iou_matrix(truth[index:index+1], sorted_pred[lo:hi])[0]
        good = overlap >= threshold
        if good.any():
            truth_ids.append(index)
            possibilities.append((candidate_ids[good], overlap[good]))
    if not len(possibilities):
        return []
    candidates = np.unique(np.concatenate([x[0] for x in possibilities]))
    weights = np.zeros((len(possibilities), len(candidates)))
    # By construction, a larger matching always beats improvements in summed IoU.
    for i, (idx, overlap) in enumerate(possibilities):
        weights[i, np.searchsorted(candidates, idx)] = (len(truth) + 1) + overlap
    truth_i, pred_i = linear_sum_assignment(weights, maximize=True)
    return [(truth_ids[i], int(order[candidates[j]]), float(weights[i,j] - len(truth) - 1))
            for i, j in zip(truth_i, pred_i) if weights[i,j] > 0]


@njit(cache=True)
def dedup(rows, scores, threshold, nms, split_hz=450.0):
    valid = np.nonzero(scores >= threshold)[0]
    chronological = valid[np.argsort(rows[valid, 0])]
    priority = np.argsort(-scores[chronological], kind="mergesort")
    output = np.empty(len(valid), np.int64)
    n = 0
    muted = np.zeros(len(valid), np.bool_)
    times = rows[chronological, 0].copy()
    for i in priority:
        if muted[i]:
            continue
        index = chronological[i]
        start, end, lo, hi, mid = rows[index, :5]
        output[n] = index
        n += 1
        duration = end - start
        left = np.searchsorted(times, start - 4.6)
        right = np.searchsorted(times, end)
        for j in range(left, right):
            if j == i or muted[j]:
                continue
            other = chronological[j]
            if scores[other] > scores[index] or (scores[other] == scores[index] and j < i):
                continue
            a, b, low, high, center = rows[other, :5]
            overlap = min(end, b) - max(start, a)
            if overlap <= 0:
                continue
            iou = overlap / (max(end, b) - min(start, a))
            near = abs(mid - center) <= split_hz or min(hi, high) - max(lo, low) >= 0.0
            ratio = max(mid, center) / max(1.0, min(mid, center))
            harmonic = abs(ratio - round(ratio)) < 0.11 and ratio > 1.8
            containment = overlap / min(duration, b - a)
            if (near and (iou >= nms or containment > 0.80)) or (harmonic and iou >= max(0.52, nms)):
                muted[j] = True
    return output[:n]


def hand_score(x):
    return x[:,5] + 0.5 * x[:,7] + 3 * np.minimum(0.3, x[:,1] - x[:,0]) + np.minimum(1000, x[:,3] - x[:,2]) * 0.002 - 1.3 * x[:,11]


def counts(n_tp, n_fp, n_fn, hours):
    return dict(tp=n_tp, fp=n_fp, fn=n_fn, hours=hours,
                recall=n_tp / (n_tp + n_fn) if n_tp + n_fn else None,
                precision=n_tp / (n_tp + n_fp) if n_tp + n_fp else None,
                jaccard=n_tp / (n_tp + n_fp + n_fn) if n_tp + n_fp + n_fn else None,
                f1=2*n_tp / (2*n_tp + n_fp + n_fn) if 2*n_tp + n_fp + n_fn else None,
                unmatched_per_hour=n_fp / hours if hours else None)


def evaluate(rows, labels, seconds, threshold):
    truth = [label for label in labels if label.kind in TARGETS]
    matches = match(intervals(truth), rows[:, :2], threshold)
    matched = {i for i, _, _ in matches}
    groups = Counter()
    for i, label in enumerate(truth):
        for group in (label.kind, "faint" if label.faint else "nonfaint",
                      f"{label.kind} / {'faint' if label.faint else 'nonfaint'}"):
            groups[(group, "rows")] += 1
            groups[(group, "matched")] += i in matched
    timing = [(float(rows[j,0] - truth[i].start), float(rows[j,1] - truth[i].end), iou)
              for i, j, iou in matches]
    exclusions = {kind: [label for label in labels if label.kind == kind]
                  for kind in ("ambiguous", "harmonic", "checkpoint", "boat", "pulse")}
    unm = sorted(set(range(len(rows))) - {j for _, j, _ in matches})
    aux = {kind: dict(rows=len(group), matched=len(match(intervals(group), rows[unm, :2], threshold)))
           for kind, group in exclusions.items()}
    for kind in ("boat", "pulse"):
        group = intervals(exclusions[kind])
        overlaps = 0
        for a, b in group:
            intersections = np.maximum(0, np.minimum(b, rows[unm, 1]) - np.maximum(a, rows[unm, 0]))
            overlaps += int(np.sum(intersections >= 0.5 * (rows[unm, 1] - rows[unm, 0])))
        aux[kind]["unmatched_mid_interval_pairs"] = overlaps
    return counts(len(matches), len(rows) - len(matches), len(truth) - len(matches), seconds / 3600), groups, timing, matches, aux
