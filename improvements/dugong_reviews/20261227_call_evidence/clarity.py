"""Optional design-based human review analysis. Never extrapolate to out-of-frame detections."""

from types import SimpleNamespace
import sys
import numpy as np

from corpus import ART, SUM, OLD, POOLS, Tracks, load, tsv

sys.path.append(str(OLD.parents[1] / "20261226_owner_audit"))
from estimates import Survey


def design(p):
    r = load(OLD / "routing" / p / "predictions.npz", ["uid", "R_order", "R_28"])
    a = SimpleNamespace(pool=p, uid=r["uid"], head=np.argsort(r["R_order"]) < 1233, broad=r["R_28"])
    return Survey(a)


def estimate(s, row, n):
    """Only unchanged old root proposals have a sampled foreground display."""
    take = row & s.a.broad
    out = int(n) - int(take.sum())
    assert out >= 0 and take.any()
    z = s.result(take)
    low = z["rate"] * take.sum() / n
    return dict(
        rows=n,
        covered=int(take.sum()),
        new=out,
        sampled=int(take[s.j].sum()),
        covered_rate=round(float(z["rate"]), 5),
        covered_se=round(float(z["sd"]), 5),
        all_new_nonclear=round(float(low), 5),
        all_new_clear=round(float(low + out / n), 5),
        total_se=round(float(z["sd"] * take.sum() / n), 5),
    )


def run(p):
    s = design(p)
    t = Tracks(p)
    rows = []
    for stage in ("neighbors", "allocation", "ranked"):
        a = load(ART / p / stage / ("representatives.npz" if stage == "neighbors" else "selected.npz"))
        for k, m in a.items():
            view, method, cost = k.split("__")
            if view not in ("short512", "old") or (stage == "neighbors" and method == "legacy"):
                continue
            rows.append(
                dict(
                    pool=p,
                    study=stage,
                    view=view,
                    method=method,
                    budget=cost,
                    **estimate(s, m[t.lead], int(m.sum())),
                )
            )
    return rows


if __name__ == "__main__":
    tsv(SUM / "clarity.tsv", [v for p in POOLS for v in run(p)])
