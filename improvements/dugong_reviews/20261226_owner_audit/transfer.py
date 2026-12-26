"""Frozen calibration distributions and cutoffs for corroborated switch alerts."""

import numpy as np

from screen import Signals, displace, iou
from shared import BASE, LAB, OUT, POOLS, inventory, load, read, save, sha

ROLES = read(BASE / "spec.json")["held_fit_cal"]
METHODS = ("score", "peak", "score_peak", "score_other", "score_other_shift")


def rank(cal, query):
    return len(cal) - np.searchsorted(np.sort(cal), query, side="left")


def midpoint(cal, query):
    a = np.sort(cal)
    return np.searchsorted(a, query, side="left") + np.searchsorted(a, query, side="right")


class Fold:
    """A single fit with predictions on its own calibration and test groups only."""

    def __init__(self, d, h):
        self.d, self.h = d, h
        inv = inventory()
        group = np.array([inv[k]["group"] for k in d.rec])
        test = group == h
        a = load(LAB / "rank" / d.pool / "calibration.npz", [h + "_index", h + "_S", h + "_C"])
        idx = a[h + "_index"]
        self.cal = group == ROLES[h][1]
        self.test = test
        assert np.array_equal(idx, np.flatnonzero(self.cal))
        p = load(LAB / "rank" / d.pool / "predictions.npz", ["score_S", "score_C"])
        z = load(LAB / "routing" / d.pool / "predictions.npz", [h + "_cal", "R_10", "R_28", "R"])
        kind = d.trill.copy()
        kind[idx] = z[h + "_cal"]
        for k in ("S", "C"):
            p["score_" + k][idx] = a[h + "_" + k]
        local, context = p["score_S"], p["score_C"]
        self.raw = np.where(kind, local, context)
        self.score = np.where(kind, rank(local[idx], local), rank(context[idx], context))
        # No rows from either fit group may enter a calibration or test competition.
        active = self.test | self.cal
        self.score = np.where(active, self.score, np.inf)
        hours = (
            sum(v["seconds"] - v["trim_seconds"] for v in inv.values() if v["group"] == ROLES[h][1]) / 3600
        )
        np.testing.assert_allclose(self.score[test] / hours, z["R"][test, 0])
        np.testing.assert_array_equal(self.raw[test], z["R"][test, 1])
        cuts = read(LAB / "routing" / d.pool / "cuts.json")["cuts"][h]

        def selected(key):
            cut = cuts[key]
            mask = np.where(kind, local >= cut["local"], context >= cut["context"]) & active
            assert np.array_equal(mask[test], z[key][test]) and mask[idx].sum() == cut["cal_count"]
            return mask

        self.base = selected("R_28")
        self.head = selected("R_10")
        self.tail = self.base & ~self.head
        self.ids = np.flatnonzero(self.tail & self.cal)
        self.budget = 4 * len(self.ids) // 5

    def best(self, other, shift):
        assert self.h == other.h
        result = np.full(len(self.d.uid), np.inf)
        inv = inventory()
        for f, left in self.d.files.items():
            if f not in other.d.files:
                continue
            i = left[self.tail[left]]
            if not len(i):
                continue
            j = other.d.files[f]
            assert np.all(other.cal[j] == self.cal[i[0]]) and np.all(other.test[j] == self.test[i[0]])
            a = self.d.boxes[i]
            b = displace(other.d.boxes[j], inv[f], shift)
            match = (iou(a, b) >= 0.30) & (iou(a[:, 2:], b[:, 2:]) >= 0.10)
            result[i] = np.where(match, other.score[j], np.inf).min(1)
        return result

    def cues(self, other):
        vals = dict(
            score=self.score,
            peak=-self.d.x[:, 11],
            other=self.best(other, 0.0),
            other_shift=self.best(other, 0.37),
        )
        q = {k: midpoint(v[self.ids], v) for k, v in vals.items()}
        return {k: q[k] if k in ("score", "peak") else q["score"] + q[k[6:]] for k in METHODS}

    def threshold(self, x):
        ids = self.ids
        # The first excluded tuple determines a strict cut. No ID tie-breaking at transfer.
        order = ids[np.lexsort((-self.raw[ids], self.score[ids], x[ids]))]
        u = order[self.budget]
        cut = [int(x[u]), int(self.score[u]), float(self.raw[u])]
        take = (x < cut[0]) | (
            (x == cut[0]) & ((self.score < cut[1]) | ((self.score == cut[1]) & (self.raw > cut[2])))
        )
        mask = self.head | (self.tail & take)
        assert mask[ids].sum() <= self.budget
        return mask, dict(
            first_excluded=cut,
            cal_tail=len(ids),
            cal_budget=self.budget,
            cal_tail_selected=mask[ids].sum(),
            cal_rows=mask[self.cal].sum(),
            test_rows=mask[self.test].sum(),
            test_head=self.head[self.test].sum(),
        )


def select(a, b):
    output = {k: np.zeros(len(a.uid), bool) for k in METHODS}
    controls = {k: np.zeros(len(a.uid), bool) for k in METHODS}
    cuts = {}
    for h in ROLES:
        first, second = Fold(a, h), Fold(b, h)
        rows = first.test
        ix = np.flatnonzero(rows & a.broad)
        order = ix[np.argsort(a.rank[ix])]
        cuts[h] = {}
        for method, values in first.cues(second).items():
            m, log = first.threshold(values)
            cuts[h][method] = log
            output[method][rows] = m[rows]
            controls[method][order[: log["test_rows"]]] = True
    for k in METHODS:
        assert np.all(output[k] <= a.broad) and output[k].sum() == controls[k].sum()
    output.update({"matched_" + k: v for k, v in controls.items()})
    return output, cuts


if __name__ == "__main__":
    models = [Signals(p) for p in POOLS]
    sources = [LAB / "rank" / p / "calibration.npz" for p in POOLS] + [
        LAB / "routing" / p / "cuts.json" for p in POOLS
    ]
    for p in POOLS:
        assert (
            sha(LAB / "rank" / p / "calibration.npz")
            == read(LAB / "rank" / p / "fits.json")["calibration_sha256"]
        )
    receipt = dict(
        design=sha(OUT.parent / "TRANSFER.md"),
        pools={},
        inputs={str(v.relative_to(LAB)): sha(v) for v in sources},
    )
    for a, b in (models, models[::-1]):
        masks, cuts = select(a, b)
        path = OUT / a.pool / "transfer.npz"
        np.savez_compressed(path, **masks)
        receipt["pools"][a.pool] = dict(digest=sha(path), cuts=cuts)
        print(a.pool, {k: int(masks[k].sum()) for k in METHODS})
    save("transfer.json", receipt)
