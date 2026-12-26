"""Combine measured bands. Each row belongs to one listening parent at most."""

from collections import defaultdict
from itertools import product
import numpy as np
from lab import OUT, POOLS, SR, arrays
from tracks import FIRST, LENS, Tracks, tsv

CASES = ("old", "old_shift", "short256", "short512", "short", "long", "null", "null_long", "shift")
RATIOS = np.array(sorted({p / q for p, q in product(range(1, 8), range(1, 8)) if min(p, q) <= 4}))
LOG_R = np.log(RATIOS)


def displacement(t, case):
    out = np.zeros(len(t), np.int64)
    if case not in ("shift", "old_shift"):
        return out
    eligible = (~t.old & ~t.null & (t.view <= 2)) if case == "shift" else t.member > 0
    file = t.file[eligible]
    # Rotate starts through the admissible range. Keep every line complete.
    width = LENS[file] - FIRST[file]
    room = width - (t.end - t.start)[eligible] + 1
    delta = (np.rint(0.37 * width)).astype(np.int64)
    x = t.start[eligible] - FIRST[file]
    out[eligible] = (x + delta) % room - x
    return out


def relation(t, i, j):
    """Agreement in simultaneous observations on the coarser grid, or a simple harmonic ratio."""
    if t.hop[j] > t.hop[i]:
        i, j = j, i
    sl = t.slice(i)
    sr = t.slice(j)
    ti, tj = t.clock[sl], t.clock[sr]
    idx = np.searchsorted(tj, ti)
    high = idx.clip(0, len(tj) - 1)
    low = (idx - 1).clip(0, len(tj) - 1)
    near = np.where(abs(tj[low] - ti) <= abs(tj[high] - ti), low, high)
    # Small offset between grid origins allowed, no long-gap interpolation.
    good = abs(tj[near] - ti) <= max(t.hop[i] // 2, t.hop[j] // 2)
    needed = max(3, int(np.ceil(0.5 * min(len(ti), len(tj) * t.hop[j] / t.hop[i]))))
    if good.sum() < needed:
        return None
    fi = t.freq[sl][good]
    fj = t.freq[sr][near[good]]
    log = np.log(fi / fj)
    center = np.median(log)
    dist = np.abs(LOG_R - center)
    k = dist.argmin()
    bins = 0.5 * (SR / (4 * t.hop[i]) / np.median(fi) + SR / (4 * t.hop[j]) / np.median(fj))
    err = max(0.025, min(0.065, 0.8 * bins))
    spread = max(0.02, min(0.055, 0.6 * bins))
    mad = np.median(abs(log - center))
    if mad > spread or dist[k] > err:
        return None
    return (int(RATIOS[k] != 1), float(dist[k] / err + mad / spread), -int(good.sum()))


def associate(t, case):
    assert case in CASES
    owner = np.full(len(t), -1, np.int32)
    owner[t.old] = t.lead[t.incumbent[t.old]]
    extra = np.zeros(len(t), np.int8)
    if case in ("old", "old_shift"):
        return owner, extra
    active = np.isin(
        t.view, {"short256": [1], "short512": [2], "long": [3, 4], "null_long": [3, 4]}.get(case, [1, 2])
    )
    active &= t.null == (case in ("null", "null_long"))
    # One ordering for all partitions. Displaced controls must be re-associated on their moved clocks.
    delta = displacement(t, case)
    a = t.start + delta
    b = t.end + delta
    real = t.clock
    if case == "shift":
        t.clock = (real + np.repeat(delta, np.diff(t.offset))).astype(np.int32)
    try:
        for rows in t.rows:
            new = rows[active[rows]]
            if not len(new):
                continue
            # Index by half-second buckets. Only actual old members and new roots can anchor another line.
            buckets = defaultdict(list)

            def slots(j):
                return range(a[j] // 24000, (b[j] - 1) // 24000 + 1)

            def add(j):
                for s in slots(j):
                    buckets[s].append(j)

            for j in rows[t.old[rows]]:
                add(j)
            for i in new[np.lexsort((new, -t.score[new], -t.conf[new]))]:
                options = []
                candidates = {j for key in slots(i) for j in buckets[key]}
                for j in sorted(candidates):
                    overlap = min(b[j], b[i]) - max(a[j], a[i])
                    if overlap * 2 < min(b[j] - a[j], b[i] - a[i]):
                        continue
                    rel = relation(t, i, j)
                    if rel is not None:
                        options.append((int(not t.old[j]), *rel, int(owner[j]), int(j)))
                if options:
                    _, harm, _, _, root, _ = min(options)
                    owner[i] = root
                    extra[i] = 1 + harm
                else:
                    owner[i] = i
                    add(i)
    finally:
        t.clock = real
    assert np.array_equal(owner >= 0, t.old | active)
    used = np.flatnonzero(owner >= 0)
    assert np.array_equal(owner[owner[used]], owner[used])
    assert np.all(t.file[owner[used]] == t.file[used])
    return owner, extra


def describe(t, case, owner, extra):
    new = ~t.old & (owner >= 0)
    active = owner[new]
    unique = np.unique(active)
    anchored = unique[t.old[unique]]
    orphan = unique[~t.old[unique]]
    return dict(
        pool=t.pool,
        case=case,
        base=len(t.lead),
        lines=new.sum(),
        unison=(extra == 1).sum(),
        harmonic=(extra == 2).sum(),
        attached_to_old=t.old[active].sum(),
        old_affected=len(anchored),
        additional_parents=len(orphan),
        total=len(t.lead) + len(orphan),
    )


if __name__ == "__main__":
    summary = []
    for p in POOLS:
        t = Tracks(p)
        result = {}
        for case in CASES:
            owners, why = associate(t, case)
            summary.append(describe(t, case, owners, why))
            result[case] = owners
            result[case + "_why"] = why
            print(p, case, summary[-1]["lines"], summary[-1]["additional_parents"], flush=True)
        arrays(OUT / p / "families.npz", **result)
    tsv(OUT / "families.tsv", summary)
