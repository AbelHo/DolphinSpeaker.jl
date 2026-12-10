"""Decode frozen binary frame scores into timing-only events and a ranked review pool."""
import numpy as np
from numba import njit
from scipy.special import expit

from qualification import MODEL_HOP, MODEL_SR, SR

CUTS = (.01, .02, .05, .10, .15, .20, .25, .30, .35, .40, .45, .50, .55,
        .60, .65, .70, .75, .80, .85, .90, .95, .98, .99, .995, .999)
# Columns 2 and 3 are zero placeholders in internal detector-schema adapters. DRASDIC
# has no Hz prediction and exported tables leave them blank.
EMPTY = np.empty((0, 8), dtype=np.float64)


def clock(stretch):
    return MODEL_HOP / (MODEL_SR * stretch)


def heuristics(min_seconds, stretch):
    duration = min_seconds * stretch
    model_frame = MODEL_HOP / MODEL_SR
    gap = int(min(.5 * duration, 1.) / model_frame)
    run = int(min(.5 * duration, .5) / model_frame)
    # Upstream fills gaps of length strictly less than max_hole and accidentally
    # mishandles edge positives; the corrected decoder retains both real edges.
    return gap, max(1, run)


@njit(cache=True)
def segments(probability, cut, min_gap, min_run):
    opens = np.flatnonzero(np.diff(np.concatenate((np.zeros(1, np.int8),
                            (probability >= cut).astype(np.int8), np.zeros(1, np.int8)))))
    output = np.empty((len(opens) // 2, 3), np.int64)
    written = 0
    k = 0
    while k < len(opens):
        a, b = opens[k], opens[k + 1]
        k += 2
        while k < len(opens) and opens[k] - b < min_gap:
            b = opens[k + 1]
            k += 2
        if b - a >= min_run:
            peak = a + np.argmax(probability[a:b])
            output[written, 0] = a
            output[written, 1] = b
            output[written, 2] = peak
            written += 1
    return output[:written]


def stream(probs, cut, shape, mode, stretch, frames):
    bounds = segments(probs, cut, *shape)
    rows = np.zeros((len(bounds), 8), dtype=np.float64)
    rows[:, :2] = (bounds[:, :2] * clock(stretch)).clip(0., frames / SR)
    rows[:, 4] = probs[bounds[:, 2]]
    rows[:, 5] = mode
    rows[:, 6] = bounds[:, 2] * clock(stretch)
    rows[:, 7] = stretch
    return rows[rows[:, 0] < rows[:, 1]]


def pool(probs, minimum, stretch, frames):
    shapes = [heuristics(value, stretch) for value in minimum]
    by_type = [np.concatenate([stream(values, cut, shapes[mode], mode, stretch, frames) for cut in CUTS])
               for mode, values in enumerate(probs)]
    rows = np.concatenate(by_type) if by_type else EMPTY
    if not len(rows):
        return rows.copy(), rows
    # Low-cut contour arrives first for equal peak identity, yielding the outer interval.
    _, pick = np.unique(rows[:, 5:7], axis=0, return_index=True)
    return rows, rows[np.sort(pick)]


def percentile(rows, maps):
    result = np.zeros(len(rows), dtype=np.float64)
    for kind, reference in enumerate(maps):
        selected = rows[:, 5] == kind
        values = rows[selected, 4]
        if len(reference):
            counts = np.searchsorted(reference, values, side="right")
            # Preserve cross-recording ordering for new high scores above calibration max.
            result[selected] = (counts + values) / (len(reference) + 1)
        else:
            result[selected] = values
    return result


@njit(cache=True)
def _cross_nms(rows, ranking, time_order, starts):
    killed = np.zeros(len(rows), np.bool_)
    retained = np.zeros(len(rows), np.bool_)
    longest = (rows[:, 1] - rows[:, 0]).max()
    for index in ranking:
        if killed[index]:
            continue
        retained[index] = True
        start, end, kind = rows[index, 0], rows[index, 1], rows[index, 5]
        left = np.searchsorted(starts, start - longest, side="left")
        right = np.searchsorted(starts, end, side="left")
        for j in range(left, right):
            other = time_order[j]
            if retained[other] or killed[other] or kind == rows[other, 5] or rows[other, 1] <= start:
                continue
            overlap = min(end, rows[other, 1]) - max(start, rows[other, 0])
            union = max(end, rows[other, 1]) - min(start, rows[other, 0])
            if overlap >= .70 * union and overlap >= .80 * max(end - start, rows[other, 1] - rows[other, 0]):
                killed[other] = True
    return retained


def merge(rows, maps):
    if len(rows) < 2:
        return rows, percentile(rows, maps), 0
    rank = percentile(rows, maps)
    order = np.lexsort((np.arange(len(rows)), rows[:, 5], rows[:, 1], rows[:, 0], -rows[:, 4], -rank))
    time_order = np.argsort(rows[:, 0], kind="stable")
    retained = _cross_nms(rows, order, time_order, rows[time_order, 0])
    return rows[retained], rank[retained], int((~retained).sum())


def decode(probs, cut, minimum, stretch, frames, maps, native_duration=True):
    if cut is None:
        return EMPTY.copy(), np.empty(0), 0
    chunks = [stream(values, cut, heuristics(minimum[kind], stretch) if native_duration else (0, 1),
                     kind, stretch, frames) for kind, values in enumerate(probs)]
    return merge(np.concatenate(chunks), maps)


def probabilities(logits):
    return np.asarray(expit(logits), dtype=np.float32)
