"""Rematch once across both sets of proposals. Survey estimates use only the chosen representative."""

import numpy as np

from estimates import Survey
from matches import References
from screen import Signals, iou
from shared import LAB, OUT, POOLS, ci, inventory, load, read, save, sha, write


class Combined:
    def __init__(self, a, b):
        self.uid = np.r_[a.uid, b.uid]
        self.rec = np.r_[a.rec, b.rec]
        self.boxes = np.vstack([a.boxes, b.boxes])
        self.trill = np.r_[a.trill, b.trill]
        self.files = {f: np.flatnonzero(self.rec == f) for f in np.unique(self.rec)}
        self.split = len(a.uid)
        assert len(np.unique(self.uid)) == len(self.uid)
        left, right = [load(LAB / "rank" / d.pool / "edges.npz") for d in (a, b)]
        right["row"] += len(a.uid)
        edges = {k: np.r_[left[k], right[k]] for k in left}
        self.truth = References(self, edges)

    def residual(self, mask):
        counts = 0
        for rows in self.files.values():
            i = rows[mask[rows]]
            x = self.boxes[i[i < self.split]]
            y = self.boxes[i[i >= self.split]]
            counts += int(((iou(x, y) >= 0.3) & (iou(x[:, 2:], y[:, 2:]) >= 0.1)).sum())
        return counts


class Votes:
    def __init__(self, a, b):
        self.x, self.y = Survey(a), Survey(b)
        self.split = len(a.uid)
        self.j = np.r_[self.x.j, self.y.j + self.split]
        self.codes = np.r_[self.x.codes, self.y.codes]
        self.w = np.r_[self.x.w, self.y.w]
        self.yes = self.codes == "C"
        self.panels = np.r_[self.x.panels, self.y.panels]
        assert len(self.panels) == len(np.unique(self.panels))
        self.clips = np.r_[a.rec, b.rec][self.j]
        files = sorted(inventory())
        draws = np.random.default_rng(4261218).multinomial(
            len(files), np.full(len(files), 1 / len(files)), size=5000
        )
        self.boot = draws[:, np.searchsorted(files, self.clips)]

    def analyze(self, m, n=None):
        terms = []
        totals = (m.sum(), n.sum() if n is not None else None)
        for s, i in [(self.x, slice(0, self.split)), (self.y, slice(self.split, None))]:
            terms.append(s.result(m[i], n[i] if n is not None else None, totals))
        combined = dict(
            rate=sum(q["rate"] for q in terms),
            sd=np.hypot(*[q["sd"] for q in terms]),
            worst_sd=np.hypot(*[q["worst_sd"] for q in terms]),
        )

        def stats(v):
            weights = self.w * v[self.j]
            rep = self.boot * weights
            return np.average(self.yes, weights=weights), (rep @ self.yes) / rep.sum(1)

        ratio, reps = stats(m)
        if n is not None:
            old, b = stats(n)
            ratio -= old
            reps -= b
        else:
            i = m[self.j]
            combined.update(
                read=i.sum(),
                clear=self.yes[i].sum(),
                plus_possible=0.5 + self.w[i] @ (np.isin(self.codes[i], ["C", "P"]) - 0.5) / m.sum(),
                weight=self.w[i].sum(),
            )
        combined.update(weighted_ratio=ratio, ratio_recording90=ci(reps))
        return combined


def main():
    receipt = read(OUT / "paired.json")
    assert receipt["pairs"] == sha(OUT / "pairs.npz") and receipt["masks"] == sha(OUT / "fusion.npz")
    a, b = [Signals(p) for p in POOLS]
    combined = Combined(a, b)
    truth = combined.truth
    q = Votes(a, b)
    pairs = load(OUT / "pairs.npz")
    masks = load(OUT / "fusion.npz")
    for model, prefix in [(a, "left"), (b, "right")]:
        view = q.x if model is a else q.y
        matched = pairs[prefix] >= 0
        details = {}
        for k, mask in [
            ("pairs", matched),
            ("single", model.broad & ~matched),
            ("head_single", model.head & ~matched),
            ("extra_single", model.extra & ~matched),
        ]:
            both = (
                np.r_[mask, np.zeros(len(b.uid), bool)]
                if model is a
                else np.r_[np.zeros(len(a.uid), bool), mask]
            )
            details[k] = dict(votes=view.domain(mask), reference=truth.summary(both, truth.compute(both)))
        save(model.pool + "/paired.json", details)
        for name, suffix in [
            ("R28", model.broad),
            ("score_peak", load(OUT / model.pool / "transfer.npz")["score_peak"]),
        ]:
            masks[name + "_" + model.pool] = (
                np.r_[suffix, np.zeros(len(b.uid), bool)]
                if model is a
                else np.r_[np.zeros(len(a.uid), bool), suffix]
            )
    hits = {k: truth.compute(m) for k, m in masks.items()}
    output = {}
    rows = []
    for k, m in masks.items():
        z = truth.summary(m, hits[k])
        vote = q.analyze(m)
        output[k] = dict(summary=z, vote=vote, residual_cross_edges=combined.residual(m))
        if k.startswith("R28_"):
            p = k[4:]
            saved = read(OUT / p / "subsets.json")["R28"]
            assert saved["reference"] == z and np.isclose(
                saved["retained"]["estimate"]["rate"], vote["rate"]
            )
        if k != "fused":
            cmp = dict(vote=q.analyze(masks["fused"], m))
            for metric in ("found", "matched", "joint"):
                u, v = hits["fused"][metric], hits[k][metric]
                cmp[metric] = dict(
                    gained=truth.counts(u & ~v),
                    lost=truth.counts(v & ~u),
                    leave_date_out={
                        str(day): np.subtract(
                            truth.counts(u & (truth.date != day)), truth.counts(v & (truth.date != day))
                        )
                        for day in np.unique(truth.date)
                    },
                )
            output[k]["fused_minus_this"] = cmp
        entry = dict(
            policy=k,
            parents=z["n"],
            main=int(m[: len(a.uid)].sum()),
            repeat=int(m[len(a.uid) :].sum()),
            seconds=round(z["seconds"], 3),
            isolated=z["isolated"],
            faint=z["faint"],
            **{
                x + "_" + kind: n
                for x in ("found", "matched", "joint", "time50", "typed")
                for kind, n in zip(("chirp", "trill"), z[x])
            },
            clear=vote["rate"],
            sd=vote["sd"],
            ratio=vote["weighted_ratio"],
            CP=vote["plus_possible"],
            possible_duplicate_pairs=output[k]["residual_cross_edges"],
        )
        rows.append(entry)
        print(
            k,
            z["n"],
            z["found"],
            z["matched"],
            z["joint"],
            z["isolated"],
            round(z["seconds"]),
            round(100 * vote["rate"], 1),
            round(100 * vote["sd"], 1),
            entry["possible_duplicate_pairs"],
        )
    write("fusion.tsv", rows)
    save("fusion.json", output)
    np.savez_compressed(
        OUT / "fusion_hits.npz", **{k + "__" + x: y for k, v in hits.items() for x, y in v.items()}
    )


if __name__ == "__main__":
    main()
