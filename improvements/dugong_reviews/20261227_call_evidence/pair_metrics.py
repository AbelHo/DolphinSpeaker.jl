"""Count all paired-view activations and solve non-overlapping assignment after the lists are fixed."""

import numpy as np
from corpus import ART, SUM, OUT, POOLS, Corpus, load, tsv, arrays, BUDGET
from pair_ears import together, translated
from accounting import oracle, active_rows, foreground
from select_rows import listen
from concrete import assess
from graph import make as link


def paired_edges(a, b, t, other, delta):
    old = load(OUT / a.t.pool / "edges_real.npz")
    piece_offset = len(load(OUT / a.t.pool / "pieces.npz", ["row"])["row"])
    if not np.any(delta):
        new = load(OUT / b.t.pool / "edges_real.npz")
    else:
        # A misplaced second view is usable only when directly paired with a selected primary.
        z = load(OUT / b.t.pool / "pieces.npz")
        idx = np.flatnonzero(other[z["row"]])
        if not len(idx):
            return old
        z = {k: v[idx] for k, v in z.items()}
        displacement = delta[t.split :]
        for key in ("start", "end"):
            z[key] = z[key].astype(np.int64) + displacement[z["row"]]
        new = link(translated(b.t, displacement), z, "real")
        if not new:
            return old
        new["piece"] = idx[new["piece"]]
    new["line"] += t.split
    new["piece"] += piece_offset
    return {k: np.r_[v, new[k]] for k, v in old.items()}


def check(a, b):
    p = a.pool
    t, root = together(a, b)
    dest = ART / p / "paired"
    family = load(dest / "owners.npz")
    chosen = load(dest / "selected.npz")
    reps = load(dest / "representatives.npz")
    metadata = load(dest / "pairs.npz")
    rows = []
    data = {}
    live = np.logical_or.reduce(list(reps.values()))
    first, per = foreground(t, live, np.zeros(len(t), np.int64))
    for view, own in family.items():
        delta = metadata[view + "_delta"]
        tc = translated(t, delta) if np.any(delta) else t
        extra = (own[t.split :] >= 0) & (own[t.split :] < t.split)
        e = paired_edges(a, b, t, extra, delta)
        arrays(dest / ("edges_" + view + ".npz"), **e)
        for key, mask in chosen.items():
            label, method, budget = key.split("__")
            if view != label:
                continue
            active = active_rows(own, mask)
            out, hit = oracle(e, own, active)
            cost = listen(tc, active, own, "old")
            lead = np.flatnonzero(reps[key])
            assert not delta[lead].any()
            assert np.array_equal(np.sort(own[lead]), np.flatnonzero(mask))
            assert cost["parents"] == len(lead)
            stats, calc = assess(first, lead, per)
            row = dict(
                pool=p,
                view=view,
                method=method,
                budget=budget,
                parents=len(lead),
                first_ear=int(mask[: t.split].sum()),
                shared=int((mask & (metadata[view + "_pair"] >= 0)).sum()),
                other_leads=int((lead >= t.split).sum()),
                lines=int(active.sum()),
                seconds=round(cost["seconds"], 2),
                limit=int(mask.sum() <= BUDGET),
                **{"max_" + k: v for k, v in out.items()},
            )
            data.update({key + "__ceiling_" + k: v for k, v in hit.items()})
            data.update({key + "__" + k: v for k, v in calc.items()})
            for k, v in stats.items():
                if isinstance(v, list):
                    row[k + "_c"], row[k + "_t"] = v
                else:
                    row[k] = v
            rows.append(row)
            if budget.endswith("28"):
                print(
                    p,
                    view,
                    method,
                    budget,
                    len(lead),
                    "ceiling",
                    out["joint_c"],
                    out["joint_t"],
                    "strict",
                    out["strict_total"],
                    "actual",
                    stats["joint"],
                    "duplicates",
                    stats["joint_duplicates"],
                )
    arrays(dest / "matches.npz", **data)
    tsv(dest / "table.tsv", rows)
    return rows


if __name__ == "__main__":
    a, b = (Corpus(p, with_physical=False) for p in POOLS)
    tsv(SUM / "paired.tsv", check(a, b) + check(b, a))
