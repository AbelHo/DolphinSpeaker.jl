"""Design estimates on fixed switch subsets. See ESTIMATION.md."""

from collections import defaultdict
import numpy as np

from shared import AUD, counts, owner, read, table


class Survey:
    def __init__(self, detector):
        self.a = detector
        h, _ = owner()
        keys = {
            r["uid"]: r
            for r in read(AUD / "private/key.json")
            if r["source"] == "sample"
            and r["name"].startswith(detector.pool + "_")
            and detector.head[r["j"]] == r["name"].endswith("short")
        }
        cells = defaultdict(list)
        meta = {}
        ids, y, w, panels, proximity = [], [], [], [], []
        n = len(detector.uid)
        # Work over the complete frame. Disjoint membership by head status.
        seen = np.zeros(n, int)
        for r in table(AUD / "private/frame.tsv.gz"):
            if not r["name"].startswith(detector.pool + "_"):
                continue
            j = int(r["j"])
            assert detector.uid[j] == r["uid"]
            cell = (r["name"], r["stratum"])
            meta[cell] = int(r["N"]), int(r["n"])
            use = r["side"] != "lost" and detector.head[j] == r["name"].endswith("short")
            sampled = int(r["selected"])
            cells[cell].append((j if use else n, sampled))
            if use:
                seen[j] += 1
                if sampled:
                    key = keys[r["uid"]]
                    assert key["name"] == r["name"]
                    ids.append(j)
                    panels.append(key["number"])
                    y.append(h[key["number"]])
                    w.append(1 / float(r["pi"]))
                    proximity.append(bool(int(r["proximity"])))
        self.j, self.w, self.codes = np.array(ids), np.array(w), np.array(y)
        self.panels, self.proximity = np.array(panels), np.array(proximity)
        self.y = self.codes == "C"
        assert np.array_equal(seen, detector.broad) and len(set(ids)) == len(ids) == len(set(panels))
        self.z = np.zeros(n + 1)
        self.z[self.j] = self.y.astype(float) - 0.5
        self.cells = []
        for key, records in cells.items():
            N, m = meta[key]
            r = np.array(records)
            assert N == len(r) and m == r[:, 1].sum()
            if N != m:
                self.cells.append((N, m, r[:, 0], r[r[:, 1] == 1, 0]))

    def result(self, new, old=None, totals=None):
        """Difference estimator, includes the known N/2 offset. Zero weight off the frame."""
        a = self.a
        assert np.all(new <= a.broad)
        n, m = totals or (new.sum(), old.sum() if old is not None else None)
        coeff = new / n
        point = 0.5 * new.sum() / n
        if old is not None:
            assert np.all(old <= a.broad)
            coeff = coeff - old / m
            point -= 0.5 * old.sum() / m
        coeff = np.r_[coeff, 0.0]
        point += self.w @ (coeff[self.j] * self.z[self.j])
        variance, bound = 0.0, 0.0
        for N, m, pop, sel in self.cells:
            high = np.max(np.abs(coeff[pop])) ** 2 * (N // 2) * ((N + 1) // 2) / (N * (N - 1))
            v = (coeff[sel] * self.z[sel]).var(ddof=1) if m > 1 else high
            s = N**2 * (1 - m / N) / m
            variance += s * v
            bound += s * high
        return dict(rate=point, sd=np.sqrt(variance), worst_sd=np.sqrt(bound))

    def domain(self, mask):
        m = mask[self.j]
        ps = self.w[m]
        return dict(
            population=int(mask.sum()),
            observed=int(m.sum()),
            sum_weight=ps.sum(),
            counts=counts(self.codes[m]),
            kish=ps.sum() ** 2 / (ps @ ps) if len(ps) else 0.0,
            weighted_ratio=np.average(self.y[m], weights=ps) if len(ps) else None,
            estimate=self.result(mask) if mask.any() else None,
        )

    def descriptives(self):
        a = self.a
        result = {}
        for name, group in [
            ("head", a.head),
            ("extra", a.extra),
            ("medium_extra", a.medium & ~a.head),
            ("last", a.broad & ~a.medium),
            ("broad", a.broad),
        ]:
            out = {
                k: self.domain(group & m)
                for k, m in [("all", a.broad), ("predicted_trill", a.trill), ("predicted_chirp", ~a.trill)]
            }
            for label, mask in [("near", self.proximity), ("away", ~self.proximity)]:
                take = group[self.j] & mask
                w = self.w[take]
                out[label] = dict(
                    observed=int(take.sum()),
                    counts=counts(self.codes[take]),
                    weighted_ratio=np.average(self.y[take], weights=w) if len(w) else None,
                    sum_weight=w.sum(),
                    kish=w.sum() ** 2 / (w @ w) if len(w) else 0.0,
                )
            result[name] = out
        return result
