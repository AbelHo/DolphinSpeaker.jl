"""Turn the ear's cell-wise voice odds into events with a contour.

Best-path linking over the sparse set of plausible cells. A link may skip a few
frames (a snap, a fade) at a cost, and must agree with the predicted slope. The
event score is the sum of log-odds along its path.
"""
from numba import njit
import numpy as np

import dream

FRAME = dream.HOP / dream.SR
TOP = 6.0                                                            # a single cell counts at most this much


@njit(cache=True)
def _link(t, k, v, s, first, reach, gap_cost, off_cost, drop):
    """Cells sorted by frame. first[f] is the index of the first cell of frame f."""
    n = len(t)
    score = np.empty(n, np.float32)
    peak = np.empty(n, np.float32)
    prev = np.full(n, -1, np.int64)
    for i in range(n):
        best, arg = 0.0, -1
        for d in range(1, reach + 1):
            f = t[i] - d
            if f < 0:
                break
            for j in range(first[f], first[f + 1]):
                drift = 0.5 * (s[i] + s[j]) * d
                off = abs(k[i] - k[j] - drift)
                if off > 1.5 + 0.75 * d:
                    continue
                c = score[j] - gap_cost * (d - 1) - off_cost * max(0.0, off - 0.75)
                if c > best and c > peak[j] - drop:
                    best, arg = c, j
        score[i] = best + v[i]
        prev[i] = arg
        peak[i] = max(peak[arg], score[i]) if arg >= 0 else score[i]
    return score, prev


@njit(cache=True)
def _harvest(t, k, score, prev, floor, frames, bins, guard):
    order = np.argsort(-score)
    used = np.zeros((frames, bins), np.bool_)
    n = len(t)
    cells = np.empty(n, np.int64)
    start, length, value = np.empty(n, np.int64), np.empty(n, np.int64), np.empty(n, np.float32)
    count = filled = 0
    for i in order:
        if score[i] < floor:
            break
        if used[t[i], k[i]]:
            continue
        j, end, base = i, filled, 0.0
        while j >= 0:
            if used[t[j], k[j]]:
                base = score[j]
                break
            cells[end] = j
            end += 1
            j = prev[j]
        for c in range(filled, end):
            a = cells[c]
            used[t[a], max(0, k[a] - guard):min(bins, k[a] + guard + 1)] = True
            b = prev[a]                                              # also claim skipped frames
            if b >= 0 and t[a] - t[b] > 1:
                for f in range(t[b] + 1, t[a]):
                    m = int(round(k[b] + (k[a] - k[b]) * (f - t[b]) / (t[a] - t[b])))
                    used[f, max(0, m - guard):min(bins, m + guard + 1)] = True
        if score[i] - base >= floor:
            start[count], length[count], value[count] = filled, end - filled, score[i] - base
            count += 1
            filled = end
    return start[:count], length[:count], value[:count], cells[:filled]


def decode(logit, slope, order, floor=6.0, cell=-1.0, prior=1.6, reach=10, gap_cost=1.0, off_cost=1.0, drop=12.0):
    """Events from maps [frames, BINS] (numpy). `prior` undoes the training weight on voice cells."""
    v = logit.astype(np.float32) - prior
    # keep ridge tops: cells no weaker than their two neighbours in frequency
    w = np.pad(v, ((0, 0), (1, 1)), constant_values=-99)
    top = (v >= w[:, :-2]) & (v >= w[:, 2:]) & (v > cell)
    t, k = np.nonzero(top)
    if not len(t):
        return []
    val = np.minimum(v[t, k], TOP)
    step = slope[t, k].astype(np.float32) * 50000.0 * FRAME / dream.DF          # bins per frame
    first = np.searchsorted(t, np.arange(len(v) + 1))
    score, prev = _link(t, k, val, step, first, reach, gap_cost, off_cost, drop)
    a, n, s, cells = _harvest(t, k, score, prev, floor, len(v), v.shape[1], 3)
    out = []
    for i in range(len(s)):
        c = cells[a[i]:a[i] + n[i]][::-1]
        tt, kk = t[c], k[c]
        f = (kk + dream.B0) * dream.DF
        o = np.bincount(order[tt, kk], minlength=6)[1:6]
        out.append(dict(score=float(s[i]), frame=tt.astype(np.int32), freq=f.astype(np.float32), odds=v[tt, kk],
                        slope=(step[c] * dream.DF / FRAME).astype(np.float32), order=o,
                        start=float((tt[0] - 0.5) * FRAME), end=float((tt[-1] + 0.5) * FRAME),
                        low=float(f.min()), high=float(f.max())))
    return sorted(out, key=lambda e: e["start"])
