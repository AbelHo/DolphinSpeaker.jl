"""Reference-independent multiscale interval candidates on the original PCM clock."""

from numba import njit
import numpy as np
from lab import OUT, POOLS, AUDIT, arrays, load, save, sha
from tracks import Tracks, FIRST, LENS

WIDTHS = np.array([3072, 6144, 12288, 24576, 49152, 98304], np.int64)


@njit(cache=True)
def intervals(offset, clock, freq, hop, lo, hi):
    n = len(hop)
    # Reserve at most one full and ceil(4*span/width) starts per scale.
    size = n * 7
    for i in range(n):
        span = clock[offset[i + 1] - 1] - clock[offset[i]] + hop[i]
        for w in WIDTHS:
            if span > w:
                size += 4 * span // w
    line = np.empty(size, np.int32)
    start = np.empty(size, np.int32)
    stop = np.empty(size, np.int32)
    first = np.empty(size, np.int32)
    last = np.empty(size, np.int32)
    low = np.empty(size, np.float64)
    high = np.empty(size, np.float64)
    pos = 0
    for i in range(n):
        a, b = offset[i], offset[i + 1]
        step = hop[i]
        t = clock[a:b]
        span = t[-1] - t[0] + step
        window_start = pos
        kept = set()
        for ix in range(-1, len(WIDTHS)):
            whole = ix < 0
            w = span if whole else WIDTHS[ix]
            if not whole and w >= span:
                continue
            u = 0
            while True:
                x = a + np.searchsorted(t, t[0] + u)
                y = a + np.searchsorted(t, t[0] + u + w)
                if (whole or 2 * (y - x) * step >= w) and (x, y) not in kept:
                    kept.add((x, y))
                    pitch = freq[x:y].astype(np.float64)
                    margin = max(150.0, 0.08 * np.median(pitch))
                    assert pos < size
                    line[pos] = i
                    first[pos] = x
                    last[pos] = y
                    start[pos] = max(lo[i], clock[x] - step // 2)
                    stop[pos] = min(hi[i], clock[y - 1] + step // 2)
                    low[pos] = max(0.0, np.min(pitch) - margin)
                    high[pos] = np.max(pitch) + margin
                    pos += 1
                if u >= span - w:
                    break
                u = min(u + w // 4, span - w)
        assert pos > window_start
    return (line[:pos], start[:pos], stop[:pos], first[:pos], last[:pos], low[:pos], high[:pos])


def build(t):
    vals = intervals(t.offset, t.clock, t.freq, t.hop, t.start, t.end)
    return dict(zip(("row", "start", "end", "first", "last", "low", "high"), vals))


def old_parity(t, v):
    ref = load(AUDIT / t.pool / "fragments.npz")
    j = v["row"]
    old = t.old[j]
    r = j[old]

    def order(x):
        return np.lexsort((x[:, 3], x[:, 2], x[:, 1], x[:, 0]))

    got = np.c_[t.incumbent[r], t.member[r], v["start"][old], v["end"][old], v["low"][old], v["high"][old]]
    expected = np.c_[ref["parent"], ref["member"], ref["frames"] * 256 - 128, ref["bands"]]
    file = t.file[t.lead[ref["parent"]]]
    clipped = (expected[:, 2] < FIRST[file]) | (expected[:, 3] > LENS[file])
    # Archived centers may lie on the last boundary. Measure old parity with the
    # interval intersected with the physical recording, as for the new scans.
    excess = np.max(np.r_[expected[:, 3] - LENS[file], FIRST[file] - expected[:, 2], 0])
    assert excess <= 128
    expected[:, 2] = np.maximum(expected[:, 2], FIRST[file])
    expected[:, 3] = np.minimum(expected[:, 3], LENS[file])
    print(t.pool, "PCM endpoint clamps:", clipped.sum(), "max samples", int(excess))
    np.testing.assert_array_equal(got[order(got)], expected[order(expected)])
    return len(r)


if __name__ == "__main__":
    report = {}
    for p in POOLS:
        t = Tracks(p)
        z = build(t)
        n = old_parity(t, z)
        out = OUT / p / "pieces.npz"
        arrays(out, **z)
        report[p] = dict(digest=sha(out), old=n, total=len(z["row"]), widths_samples=WIDTHS)
        print(p, report[p], flush=True)
    save(OUT / "pieces.json", report)
