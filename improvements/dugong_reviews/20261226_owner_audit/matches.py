"""Fresh one-to-one April assignments from frozen candidate-reference edges, with no model code."""

import numpy as np
from scipy.optimize import linear_sum_assignment

from shared import LAB, inventory, load, table


class References:
    def __init__(self, detector, edges=None):
        self.a = detector
        self.refs = table(LAB / "references.tsv")
        self.trill = np.array([v["type"] == "trill" for v in self.refs])
        self.solo = np.array([int(v["iso10"]) == 1 for v in self.refs])
        self.faint = np.array([int(v["faint"]) == 1 for v in self.refs])
        self.date = np.array([int(v["day"]) for v in self.refs])
        self.rec = np.array([v["recording"] for v in self.refs])
        self.boxes = np.array(
            [
                [
                    int(v["start_sample"]) / 48000,
                    int(v["stop_sample"]) / 48000,
                    float(v["low"]),
                    float(v["high"]),
                ]
                for v in self.refs
            ]
        )
        self.inv = inventory()
        self.edges = load(LAB / "rank" / detector.pool / "edges.npz") if edges is None else edges
        self.i, self.j, self.t, self.b, self.v, self.obs = [
            self.edges[k] for k in ("reference", "row", "time", "band", "traversed", "observed")
        ]
        assert np.array_equal(self.rec[self.i], detector.rec[self.j])
        assert len(set(zip(self.i, self.j))) == len(self.i)
        self.by_file = [np.flatnonzero(self.rec[self.i] == r) for r in np.unique(self.rec[self.i])]
        assert len(self.refs) == 1074 and self.trill.sum() == 240

    def counts(self, mask):
        return [int((mask & ~self.trill).sum()), int((mask & self.trill).sum())]

    def assign(self, good):
        # Solve on each complete recording using a rectangular matrix. The
        # bonus dominates every possible difference in the sum of overlaps.
        out = np.full(len(self.refs), -1, dtype=int)
        for rows in self.by_file:
            rows = rows[good[rows]]
            if not len(rows):
                continue
            refs, a = np.unique(self.i[rows], return_inverse=True)
            candidates = np.unique(self.j[rows])
            candidates = candidates[np.argsort(self.a.boxes[candidates, 0], kind="stable")]
            cols = dict(zip(candidates, range(len(candidates))))
            cost = np.zeros((len(refs), len(candidates)))
            cost[a, [cols[j] for j in self.j[rows]]] = -(len(refs) + 1 + self.t[rows])
            rr, cc = linear_sum_assignment(cost)
            ok = cost[rr, cc] < 0
            out[refs[rr[ok]]] = candidates[cc[ok]]
        return out

    def hit(self, good):
        z = np.zeros(len(self.refs), bool)
        z[self.i[good]] = True
        return z

    def compute(self, mask):
        use = mask[self.j]
        valid = use & (self.t >= 0.3)
        matched = self.assign(valid)
        matches = matched >= 0
        through = self.hit(use & (self.v >= 20))
        return dict(
            matched=matches,
            time50=self.assign(use & (self.t >= 0.50)) >= 0,
            joint=self.assign(valid & (self.b >= 0.10)) >= 0,
            typed=self.assign(valid & (self.a.trill[self.j] == self.trill[self.i])) >= 0,
            through=through,
            found=matches | through,
            found_observed=matches | self.hit(use & (self.obs >= 20)),
        )

    def workload(self, mask):
        sec = 0.0
        for name, ix in self.a.files.items():
            v = self.inv[name]
            ids = ix[mask[ix]]
            last = v["trim_seconds"]
            for start, end in sorted(self.a.boxes[ids, :2].tolist()):
                stop = min(end + 1, v["seconds"])
                sec += max(0.0, stop - max(start - 1, last))
                last = max(last, stop)
        return sec

    def summary(self, mask, hits):
        out = {k: self.counts(v) for k, v in hits.items()}
        out.update(
            n=int(mask.sum()),
            predicted_trills=int(self.a.trill[mask].sum()),
            isolated=int((hits["found"] & self.solo).sum()),
            faint=int((hits["found"] & self.faint).sum()),
            seconds=self.workload(mask),
            hours=sum(v["seconds"] - v["trim_seconds"] for v in self.inv.values()) / 3600,
        )
        return out
