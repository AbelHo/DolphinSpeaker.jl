"""Absolute support on an already detected contour. See VISIBILITY.md."""

import sys

import numpy as np
from scipy.ndimage import gaussian_filter1d

from capacity import DT
from highlights import MINIMUM, prepare
from screen import Signals
from shared import BASE, LAB, OUT, POOLS, inventory, load, read, save, sha, table, write

LABELS = ("noise", "ten")
MODES = tuple(k + suffix for k in LABELS for suffix in ("", "_mirror", "_uniform"))


def probes():
    sys.path.insert(0, str(BASE))
    import injections as I

    rows = []
    for r in read(LAB / "injections/stimuli.json"):
        z = load(I.BASE / "stimuli" / f"{r['pair']:03}.npz")
        assert I.sha(z["x"].tobytes()) == r["bed_sha256"]
        grid = np.arange((r["begin"] + 255) // 256, (r["end"] - 1) // 256 + 1)
        dummy = dict(frame=grid, freq=z["f"][grid * 256 - r["begin"]])
        energy = I.envelope.track(I.Wave(z["x"]), dummy)
        snr = gaussian_filter1d(energy[:, 0].astype(float), 0.018 / DT)
        rows.append(dict(pair=r["pair"], group=r["group"], bed=r["bed"], max_snr=snr.max()))
    write("probes.tsv", rows)


def thresholds():
    rows = table(OUT / "probes.tsv")
    assert sorted(int(v["pair"]) for v in rows) == list(range(400))
    roles = read(BASE / "spec.json")["held_fit_cal"]
    q = {}
    for h, (fit, cal) in roles.items():
        assert set(fit).isdisjoint({h, cal})
        samples = [float(r["max_snr"]) for r in rows if r["group"] in fit]
        assert len(samples) == 200
        q[h] = np.quantile(samples, 0.95)
    return q


def visible(x, cut):
    n = len(x)
    if n * DT < 0.4:
        return [(0, n)]
    mask = x >= cut
    edges = np.flatnonzero(np.diff(np.r_[False, mask, False])).reshape(-1, 2)
    spans = []
    for a, b in edges:
        if spans and a - spans[-1][1] <= MINIMUM:
            spans[-1][1] = int(b)
        else:
            spans.append([int(a), int(b)])
    pad = round(0.016 / DT)
    return [(max(0, i - pad), min(n, j + pad)) for i, j in spans if j - i >= MINIMUM] or [(0, n)]


def variants(energy, cut):
    n = len(energy)
    out = {}
    x = gaussian_filter1d(energy[:, 0].astype(float), 0.018 / DT)
    for k, c in zip(LABELS, (cut, 10.0)):
        primary = visible(x, c)
        out[k] = primary
        out[k + "_mirror"] = [(n - b, n - a) for a, b in primary[::-1]]
        edges = np.rint(np.linspace(0, n, len(primary) + 1)).astype(int)
        out[k + "_uniform"] = list(zip(edges[:-1], edges[1:]))
    return out


def generate(a, cuts):
    inv = inventory()
    return prepare(a, MODES, lambda j, e: variants(e, cuts[inv[a.rec[j]]["group"]]))


if __name__ == "__main__":
    if "--probes" in sys.argv:
        probes()
    cuts = thresholds()
    record = dict(cuts=cuts, design=sha(OUT.parent / "VISIBILITY.md"), probes=sha(OUT / "probes.tsv"))
    print("Fit-group 95th percentiles", cuts)
    for p in POOLS:
        a = Signals(p)
        groups = generate(a, cuts)
        dst = OUT / p / "visibility.npz"
        np.savez_compressed(
            dst,
            **{
                name + "_" + k: v for name, g in groups.items() for k, v in zip(("owner", "ab", "boxes"), g)
            },
        )
        record[p] = dict(digest=sha(dst), rows={name: len(g[0]) for name, g in groups.items()})
    save("visibility.json", record)
