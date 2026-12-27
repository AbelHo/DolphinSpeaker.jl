# ruff: noqa: E402, F401
"""Read-only April detector products. Keep this module independent of marks and ratings."""

from pathlib import Path
import os
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
MULTI = HERE.parent / "20261226_multiresolution"
sys.path.insert(0, str(MULTI))
from lab import OLD, OUT, POOLS, SR, arrays, load, read, save, sha
from tracks import Tracks, FIRST, LENS, FILES, HOURS, GROUPS, tsv
from select_rows import ROLES, exposure, tail, rank2

ART = Path(os.environ.get("EVIDENCE_STORE", HERE / "artifacts")).resolve()
SUM = Path(os.environ.get("EVIDENCE_TABLES", HERE / "summary")).resolve()
BUDGET = int(28 * HOURS)


def physical(t):
    """Original lead descriptions and additional line measurements on the original clock."""
    source = load(OLD / "tracks" / f"{t.pool}.npz", ["pid", "x", "eligible"])
    x = np.full((len(t), 32), np.nan, np.float32)
    x[t.lead] = source["x"][source["eligible"]]
    for i, rows in enumerate(t.rows):
        mask = rows[~t.old[rows]]
        data = load(OUT / "physical" / f"{i:03}.npz", ["ids", "features", "scan"])
        assert data["scan"].item() == sha(OUT / "scan" / f"{i:03}.npz")
        use = data["ids"][:, 0] == POOLS.index(t.pool)
        assert np.array_equal(
            data["ids"][use, 1:],
            np.column_stack((t.file[mask], t.view[mask], t.null[mask], t.source[mask])),
        )
        x[mask] = data["features"][use]
    assert np.array_equal(np.isfinite(x).all(1), t.member <= 0)
    return x


def distance(f, mid, mask, *, avoid_self=False):
    """Distance to an anchor in the same recording (seconds)."""
    out = np.full(len(mid), np.inf)
    for i in np.unique(f):
        ix = np.flatnonzero(f == i)
        a = ix[mask[ix]]
        if not len(a):
            continue
        a = a[np.argsort(mid[a], kind="stable")]
        point = np.searchsorted(mid[a], mid[ix])
        for delta in (-2, -1, 0, 1) if avoid_self else (-1, 0):
            other = a[np.clip(point + delta, 0, len(a) - 1)]
            d = np.abs(mid[other] - mid[ix])
            if avoid_self:
                d[ix == other] = np.inf
            out[ix] = np.minimum(out[ix], d)
    return out


def original_masks(c):
    """Rebuild historical baselines from score arrays alone, with no review-study dependency."""
    t = c.t
    cuts = read(OLD / "routing" / c.pool / "cuts.json")["cuts"]
    z = load(OLD / "tracks" / (c.pool + ".npz"), ["x", "eligible", "pid"])
    assert np.array_equal(c.old["uid"], z["pid"][z["eligible"]])
    power = -z["x"][z["eligible"], 11]
    masks = {k: np.zeros(len(t), bool) for k in ("R28", "R28_cal", "peak", "peak_cal")}
    for h, (_, g) in ROLES.items():
        u = c.cal[h + "_index"]
        assert np.array_equal(t.lead[u], t.lead[t.group[t.lead] == g])
        v = np.flatnonzero(t.group[t.lead] == h)
        s, ctx = c.cal[h + "_S"], c.cal[h + "_C"]
        both = np.r_[u, v]
        local = np.r_[s, c.old["score_S"][v]]
        context = np.r_[ctx, c.old["score_C"][v]]
        kind = np.r_[c.routes[h + "_cal"], c.old["type_p"][v] > 0.5]
        raw = np.where(kind, local, context)
        score = np.where(kind, tail(s, local), tail(ctx, context))

        def keep(k):
            q = cuts[h][k]
            return np.where(kind, local >= q["local"], context >= q["context"])

        head, broad = keep("R_10"), keep("R_28")
        ids = np.flatnonzero((broad & ~head)[: len(u)])
        peak = power[both]
        order = rank2(score[ids], score) + rank2(peak[ids], peak)
        seq = ids[np.lexsort((-raw[ids], score[ids], order[ids]))]
        i = seq[4 * len(ids) // 5]
        extra = (order < order[i]) | (
            (order == order[i]) & ((score < score[i]) | ((score == score[i]) & (raw > raw[i])))
        )
        for name, flag in (("R28", broad), ("peak", head | (broad & extra))):
            masks[name + "_cal"][t.lead[u]] = flag[: len(u)]
            masks[name][t.lead[v]] = flag[len(u) :]
    return masks, t.lead[c.routes["R_order"]]


class Corpus:
    def __init__(self, pool, *, with_physical=True):
        t = self.t = Tracks(pool)
        self.pool = pool
        self.mid = (t.start.astype(float) + t.end) / (2 * SR)
        self.duration = (t.end - t.start) / SR
        self.old = load(
            OLD / "rank" / pool / "predictions.npz",
            ["uid", "score_S", "score_C", "type_p", "rate_S", "rate_C", "boxes"],
        )
        self.routes = load(OLD / "routing" / pool / "predictions.npz")
        assert np.array_equal(self.routes["uid"], self.old["uid"])
        self.cal = load(
            OLD / "rank" / pool / "calibration.npz", [h + "_" + k for h in ROLES for k in ("S", "C", "index")]
        )
        self.pulse = load(OUT / pool / "frozen_scores.npz")
        self.owners = load(OUT / pool / "families.npz")
        self.old_mask, self.order = original_masks(self)
        self.first = np.zeros(len(t), bool)
        self.first[t.lead] = self.routes["R_10"]
        self.r28 = self.old_mask["R28"]
        if with_physical:
            self.x = physical(t)
        assert np.array_equal(self.r28[t.lead], self.routes["R_28"])
        assert np.array_equal(self.order, t.lead[self.routes["R_order"]])
        assert BUDGET == 3450
