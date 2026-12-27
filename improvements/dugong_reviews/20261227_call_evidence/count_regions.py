"""Recompute event agreement on every released interval. Restrict matching to each file."""

import numpy as np
from scipy.optimize import linear_sum_assignment

from corpus import ART, SUM, OUT, POOLS, SR, BUDGET, LENS, FIRST, Tracks, load, arrays, tsv
from pair_ears import Together
from graph import FILE, KIND, REF, TIME, FREQ, FAINT, SOLO, counts, by_record

METRICS = ("time30", "time50", "joint", "strict", "three", "half")


def assessment(t, regions, types=None):
    result = {k: np.full(len(REF), -1, np.int32) for k in METRICS}
    if types is not None:
        result.update({k: np.full(len(REF), -1, np.int32) for k in ("typed", "typed50")})
    src = regions[:, 0].astype(int)
    file = t.file[src]
    start = regions[:, 1].astype(np.int64)
    end = regions[:, 2].astype(np.int64)
    low, high = regions[:, 3:5].T
    twin = multi = 0
    for f, rr in enumerate(by_record(FILE)):
        if not len(rr):
            continue
        q = np.flatnonzero(file == f)
        q = q[np.argsort(start[q], kind="stable")]
        a, b = TIME[rr].T
        overlap = np.minimum(b[:, None], end[q]) - np.maximum(a[:, None], start[q])
        extent = np.maximum(b[:, None], end[q]) - np.minimum(a[:, None], start[q])
        # Retain positive overlaps even below threshold for historical tie ordering.
        active = (overlap > 0).any(0)
        if not active.any():
            continue
        q = q[active]
        iou = overlap[:, active] / extent[:, active]
        lower, upper = FREQ[rr].T
        band = np.minimum(upper[:, None], high[q]) - np.maximum(lower[:, None], low[q])
        band_ok = 10 * band >= np.maximum(upper[:, None], high[q]) - np.minimum(lower[:, None], low[q])
        joint = (iou >= 0.3) & band_ok
        three = np.zeros_like(joint)
        half = np.zeros_like(joint)
        twin += int(joint.any(0).sum())
        multi += int((joint.sum(0) > 1).sum())
        for i, k in zip(*np.nonzero(joint)):
            j = src[q[k]]
            sl = t.slice(j)
            time = t.clock[sl]
            freq = t.freq[sl].astype(float)
            u, v = regions[q[k], 5:7]
            begin = time[0] + t.hop[j] * u
            stop = time[0] + t.hop[j] * v
            valid = (
                (time >= max(begin, a[i]))
                & (time < min(stop, b[i]))
                & (freq >= lower[i])
                & (freq <= upper[i])
            )
            x = time[valid]
            h = t.hop[j] // 2
            three[i, k] = len(x) >= 3
            half[i, k] = 2 * (np.minimum(b[i], x + h) - np.maximum(a[i], x - h)).sum() >= b[i] - a[i]
        options = dict(
            time30=iou >= 0.30,
            time50=iou >= 0.50,
            joint=joint,
            strict=(iou >= 0.5) & band_ok,
            three=three,
            half=half,
        )
        if types is not None:
            same = types[q] == KIND[rr, None]
            options["typed"] = joint & same
            options["typed50"] = options["strict"] & same
        for metric, ok in options.items():
            left, right = linear_sum_assignment(np.where(ok, len(rr) + 1.0 + iou, 0.0), maximize=True)
            valid = ok[left, right]
            result[metric][rr[left[valid]]] = q[right[valid]]
    stats = {}
    for m, x in result.items():
        stats[m + "_c"], stats[m + "_t"] = counts(x >= 0)
    ok = result["joint"] >= 0
    stats.update(
        duplicates=twin - int(ok.sum()), multi=multi, isolated=(ok & SOLO).sum(), faint=(ok & FAINT).sum()
    )
    return stats, result


def burden(t, v):
    ids = v[:, 0].astype(int)
    f = t.file[ids]
    a = np.maximum(FIRST[f], v[:, 1].astype(np.int64) - SR)
    b = np.minimum(LENS[f], v[:, 2].astype(np.int64) + SR)
    # Union using a file separator longer than any recording.
    gap = int(LENS.max() + 1)
    begin = f.astype(np.int64) * gap + a
    stop = f.astype(np.int64) * gap + b
    i = np.argsort(begin, kind="stable")
    merged = np.maximum(
        0, stop[i] - np.maximum(begin[i], np.r_[0, np.maximum.accumulate(stop[i])[:-1]])
    ).sum()
    return dict(
        parents=len(np.unique(ids)),
        intervals=len(ids),
        within=int(len(ids) <= BUDGET),
        merged_s=round(merged / SR, 3),
        center_s=round((v[:, 2] - v[:, 1]).sum() / SR, 3),
    )


def run(p, q):
    t = Together(Tracks(p), Tracks(q))
    dest = ART / p / "regions"
    regions = load(dest / "outputs.npz")
    rows = []
    evidence = {}
    for key, m in regions.items():
        queue, method = key.split("__")
        s, match = assessment(t, m)
        row = dict(pool=p, queue=queue, method=method, **burden(t, m), **s)
        rows.append(row)
        evidence.update({key + "__" + k: v for k, v in match.items()})
        if queue in ("pair28", "capped28", "pair24"):
            print(
                p,
                queue,
                method,
                len(m),
                *[s[k] for k in ("joint_c", "joint_t", "strict_c", "strict_t", "three_c", "three_t")],
            )
    # Parent-level comparisons recounted via the previously frozen code must agree.
    for key, place, other in [
        ("switch28", OUT / p / "concrete.npz", "old__R28"),
        ("pair24", ART / p / "paired" / "matches.npz", "aligned__sum__cut24"),
        ("pair28", ART / p / "paired" / "matches.npz", "aligned__sum__cut28"),
    ]:
        z = load(place)
        for name in ("joint", "strict", "time30", "time50"):
            a = evidence[key + "__whole__" + name]
            b = z[other + "__" + name]
            assert np.array_equal(a >= 0, b >= 0)
            assert np.array_equal(regions[key + "__whole"][a[a >= 0], 0], b[b >= 0])
    arrays(dest / "matches.npz", **evidence)
    tsv(dest / "table.tsv", rows)
    return rows


if __name__ == "__main__":
    tsv(SUM / "regions.tsv", run(*POOLS) + run(*POOLS[::-1]))
