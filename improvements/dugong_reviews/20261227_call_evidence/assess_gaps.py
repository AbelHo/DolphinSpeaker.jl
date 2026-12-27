"""Diagnostic ranks and paired signal controls. Only here link the independent score to the ears."""

import csv
import numpy as np
from corpus import ART, SUM, OLD, POOLS, load, read, tsv
from raw_pairs import METRICS, FOCI, NATURAL, PROBES


def auc(a, b):
    return ((a[:, None] > b).sum() + 0.5 * (a[:, None] == b).sum()) / (len(a) * len(b))


def competition(x):
    # Conservative exceedance including self.
    return np.count_nonzero(x >= x[:, :1], axis=1)


def trials():
    meta = read(OLD / "injections" / "stimuli.json")
    x = load(ART / "synthetic.npz")["raw"]
    assert x.shape == (400, 2, len(PROBES), len(METRICS))
    levels = np.array([d["energy_db_per_hann"] for d in meta])
    gap = np.array([d["gap"] for d in meta])
    masks = dict(
        all=np.ones(400, bool), weak=levels < 9.5, strong=levels >= 9.5, short=gap < 0.120, long=gap >= 0.120
    )
    rows = []
    for loc, q in zip(("full", "center"), x.swapaxes(0, 1)):
        for m, stat in enumerate(METRICS):
            for left, right in (
                ("fade", "stop"),
                ("fade", "hole"),
                ("hole", "stop"),
                ("fade", "inversion"),
                ("fade", "scramble"),
            ):
                a, b = q[:, PROBES.index(left), m], q[:, PROBES.index(right), m]
                for key, keep in (
                    masks.items() if (left, right) == ("fade", "stop") else [("all", masks["all"])]
                ):
                    v = a[keep] - b[keep]
                    rows.append(
                        dict(
                            width=loc,
                            measure=stat,
                            first=left,
                            second=right,
                            group=key,
                            n=len(v),
                            wins=int((v > 0).sum()),
                            ties=int((v == 0).sum()),
                            paired=round(float(np.mean(v > 0) + 0.5 * np.mean(v == 0)), 5),
                            auc=round(float(auc(a[keep], b[keep])), 5),
                        )
                    )
    return rows


def analyze():
    raw = load(ART / "natural.npz")
    x = raw["case"]
    file = raw["ids"][:, 0]
    condition = {"all": np.ones(len(x), bool)}
    for p in POOLS:
        with (ART / p / "gaps.tsv").open() as f:
            ids = {(int(v["left"]), int(v["right"])) for v in csv.DictReader(f, delimiter="\t")}
        paired = np.array([tuple(i) in ids for i in raw["ids"][:, 1:3]])
        condition[p] = paired
        condition["without_" + p] = ~paired
    both = condition[POOLS[0]] & condition[POOLS[1]]
    neither = ~(condition[POOLS[0]] | condition[POOLS[1]])
    condition.update(both=both, neither=neither)
    rows = []
    detail = []
    for a, width in enumerate(FOCI):
        for j, group in enumerate(NATURAL):
            if width == "full" and group in ("left", "right"):
                continue
            for m, stat in enumerate(METRICS):
                u = x[:, a, j, :, m]
                assert np.isfinite(u).all()
                rank = competition(u)
                for key, keep in (
                    condition.items() if group == "gap" and stat == "moving" else [("all", condition["all"])]
                ):
                    f = np.unique(file[keep])
                    hit = keep & (rank <= 5)
                    drop = np.array([np.mean(rank[keep & (file != v)] <= 5) for v in f])
                    rows.append(
                        dict(
                            width=width,
                            condition=group,
                            measure=stat,
                            subset=key,
                            n=int(keep.sum()),
                            files=len(f),
                            top5=int(hit.sum()),
                            files_top5=len(np.unique(file[hit])),
                            median_rank=float(np.median(rank[keep])),
                            min_drop_file=round(float(drop.min()), 4),
                            max_drop_file=round(float(drop.max()), 4),
                        )
                    )
                for k, r in enumerate(rank):
                    detail.append(
                        dict(
                            left=raw["ids"][k, 1],
                            right=raw["ids"][k, 2],
                            file=file[k],
                            width=width,
                            condition=group,
                            measure=stat,
                            score=u[k, 0],
                            rank=r,
                            main=int(condition[POOLS[0]][k]),
                            repeat=int(condition[POOLS[1]][k]),
                        )
                    )
    tsv(ART / "natural_cases.tsv", detail)
    return rows


if __name__ == "__main__":
    a, b = analyze(), trials()
    tsv(SUM / "raw_gaps.tsv", a)
    tsv(SUM / "known_gaps.tsv", b)
    for r in a:
        if r["measure"] == "moving" and (r["subset"] == "all" or r["width"] == "full"):
            print(r["width"], r["condition"], r["subset"], r["top5"], "/", r["n"], r["median_rank"])
    for r in b:
        if r["group"] == "all" and (
            r["measure"] == "moving" or r["second"] == "stop" and r["first"] == "fade"
        ):
            print(r["width"], r["measure"], r["first"], r["second"], r["paired"], r["auc"])
