"""Localize higher-SNR evidence within long carriers. No reference labels or reviewer inputs."""

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

from capacity import DT, projections
from screen import Signals
from shared import LAB, OUT, POOLS, load, save, sha

MODES = ("peaks", "mirror", "uniform", "multi", "mirror_multi", "uniform_multi")
OLD = ("grown", "conservative", "equal_conservative")
MINIMUM = round(0.064 / DT)


def active(energy):
    """Disjoint half-open intervals. A peak does not imply a new emission."""
    n = len(energy)
    if n * DT < 0.40:
        return [(0, n)]
    z = gaussian_filter1d(energy[:, 0].astype(float), 0.018 / DT)
    peaks, info = find_peaks(
        np.r_[0.0, z, 0.0], height=6.0, prominence=6.0, distance=0.135 / DT, width=0.025 / DT
    )
    if not len(peaks):
        return [(0, n)]
    peaks = peaks - 1
    cuts = [0]
    for i, j in zip(peaks[:-1], peaks[1:]):
        split = i + np.argmin(z[i : j + 1])
        cuts.append(
            int(np.clip(split, max(MINIMUM, i + MINIMUM // 2 + 1), min(n - MINIMUM, j - MINIMUM // 2)))
        )
    cuts.append(n)
    windows = []
    for k, p in enumerate(peaks):
        # scipy positions are sample centers on the padded array. Edges on
        # the unpadded time grid run from 0 to n.
        a = int(np.floor(info["left_ips"][k] - 0.5 - 0.016 / DT))
        b = int(np.ceil(info["right_ips"][k] - 0.5 + 0.016 / DT))
        lo, hi = cuts[k : k + 2]
        a = max(lo, min(a, p - MINIMUM // 2, hi - MINIMUM))
        b = min(hi, max(b, p + MINIMUM // 2, a + MINIMUM))
        assert 0 <= a <= p < b <= n and b - a >= MINIMUM
        windows.append((int(a), int(b)))
    return windows


def variants(energy):
    n = len(energy)
    windows = active(energy)
    mirror = [(n - b, n - a) for a, b in windows[::-1]]
    edges = np.rint(np.linspace(0, n, len(windows) + 1)).astype(int)
    uniform = list(zip(edges[:-1], edges[1:]))
    assert all(b <= c for (_, b), (c, _) in zip(windows, windows[1:]))
    spans = [windows, mirror, uniform]
    return dict(zip(MODES, spans + (spans if len(windows) > 1 else [[(0, n)]] * 3)))


def paths(a):
    g = load(LAB / "tracks" / f"{a.pool}.npz", ["eligible", "frame", "freq", "member", "offset"])
    offset = g["offset"]
    ids = np.flatnonzero(g["member"] == 0)[g["eligible"]]
    for i in ids:
        cols = slice(offset[i], offset[i + 1])
        frame = g["frame"][cols]
        yield np.interp(np.arange(frame[0], frame[-1] + 1), frame, g["freq"][cols])


def geom(a, j, f, left, right):
    if left == 0 and right == len(f):
        return a.boxes[j].copy()
    z = f[left:right]
    pad = max(150.0, np.median(z) * 0.08)
    return [
        a.boxes[j, 0] + left * DT,
        a.boxes[j, 0] + right * DT,
        max(0.0, z.min() - pad),
        min(24000.0, z.max() + pad),
    ]


def prepare(a, modes=MODES, windows=lambda j, z: variants(z)):
    energy = projections(a.pool, a)
    groups = {k: [] for k in modes}
    for j, (f, z) in enumerate(zip(paths(a), energy, strict=True)):
        assert len(f) == len(z)
        cache = {}
        for name, spans in windows(j, z).items():
            for left, right in spans:
                if (left, right) not in cache:
                    cache[left, right] = geom(a, j, f, left, right)
                groups[name].append((j, left, right, *cache[left, right]))
    result = {}
    for name, rows in groups.items():
        z = np.asarray(rows)
        result[name] = (z[:, 0].astype(int), z[:, 1:3].astype(int), z[:, 3:])
    return result


def archived(a, name):
    z = load(LAB / "partition" / a.pool / f"{name}.npz", ["parent_ids", "owner", "ab", "boxes"])
    assert np.array_equal(z["parent_ids"], a.uid)
    return z["owner"], z["ab"], z["boxes"]


def geometry(a, name):
    if name in OLD:
        return archived(a, name)
    path = OUT / a.pool / ("highlights.npz" if name in MODES else "visibility.npz")
    z = load(path, [name + "_" + k for k in ("owner", "ab", "boxes")])
    return tuple(z.values())


if __name__ == "__main__":
    log = dict(design=sha(OUT.parent / "HIGHLIGHTS.md"))
    for p in POOLS:
        a = Signals(p)
        path = OUT / p / "highlights.npz"
        groups = prepare(a)
        np.savez_compressed(
            path,
            **{
                name + "_" + k: v for name, g in groups.items() for k, v in zip(("owner", "ab", "boxes"), g)
            },
        )
        log[p] = dict(digest=sha(path), rows={name: len(g[0]) for name, g in groups.items()})
        print(p, log[p]["rows"])
    save("highlights.json", log)
