"""Deploy the family scores on each held group using only its own fit's calibration predictions."""

import numpy as np

from corpus import POOLS, ART, ROLES, HOURS, Corpus, load, arrays, save, exposure
from acoustics import TARGETS
from allocate import protections, plus_repeats
from select_rows import tail

BROAD = 28
RATES = (10, 20, 24, BROAD)


def scores(c, case, arm):
    roots = load(ART / c.pool / "acoustic" / (case + ".npz"), ["root"])["root"]
    g = c.t.group[roots]
    test, cal = np.full((2, len(c.t)), -np.inf)
    parent = "full" if arm == "knockout" else arm
    for h, (_, b) in ROLES.items():
        d = load(ART / c.pool / "fit" / case / h / parent / "score.npz")
        i = d["index"]
        assert np.array_equal(i, np.flatnonzero((g == h) | (g == b)))
        for out, which in [(test, h), (cal, b)]:
            m = g[i] == which
            out[roots[i[m]]] = d[arm][m]
    assert np.isfinite(test).sum() == np.isfinite(cal).sum() == len(roots)
    return test, cal


def distribute(group, scores, protect, rates):
    test, cal = scores
    base, cal_base = protect
    rank = np.full(len(group), np.inf)
    cuts = {}
    selected = {f"cut{q}": base.copy() for q in rates}
    for h, (_, g) in ROLES.items():
        fit = (group == g) & ~cal_base & np.isfinite(cal)
        candidate = (group == h) & ~base & np.isfinite(test)
        reference = np.sort(cal[fit])[::-1]
        used = int((cal_base & (group == g)).sum())
        hours = exposure(g)
        rank[candidate] = tail(reference, test[candidate]) / hours
        cuts[h] = {}
        for q in rates:
            limit = int(hours * q) - used
            assert limit >= 0
            cut = reference[limit] if limit < len(reference) else -1e30
            new = candidate & (test > cut)
            selected[f"cut{q}"] |= new
            count = int((reference > cut).sum())
            assert count <= limit
            cuts[h][q] = dict(
                threshold=float(cut),
                slots=limit,
                added=count,
                protected=used,
                held_old=int(((group == h) & base).sum()),
                held_added=int(new.sum()),
            )
    ids = np.flatnonzero(np.isfinite(rank))
    order = ids[np.lexsort((ids, -test[ids], rank[ids]))]
    for q in rates:
        v = base.copy()
        budget = int(HOURS * q)
        assert v.sum() <= budget
        v[order[: budget - int(v.sum())]] = True
        assert v.sum() == budget
        selected[f"size{q}"] = v
    return selected, cuts, rank


def run(pool):
    c = Corpus(pool, with_physical=False)
    t = c.t
    dest = ART / pool / "ranked"
    owners, masks, book, data = {}, {}, {}, {}
    r10 = protections(c, "R10")
    none = [np.zeros(len(t), bool)] * 2
    for case in TARGETS:
        owners[case] = load(ART / pool / "acoustic" / (case + ".npz"), ["owner"])["owner"]
        arms = ("lead", "family", "full", "knockout", "displaced") if case == "short512" else ("full",)
        for arm in arms:
            test, cal = scores(c, case, arm)
            key = case + "__" + arm
            data[key + "__held"] = test
            data[key + "__cal"] = cal
            for label, base in [("R10", r10), ("free", none)]:
                if label == "free" and arm != "full":
                    continue
                rates = RATES if arm == "full" and case in ("short512", "old") else (BROAD,)
                if label == "R10":
                    rates = tuple(v for v in rates if v > 10)
                selected, cuts, rate = distribute(t.group, (test, cal), base, rates)
                name = key + "_" + label
                masks.update({name + "__" + k: v for k, v in selected.items()})
                book[name] = cuts
                data[name + "__rank"] = rate
    owners["plus"] = plus_repeats(c)
    for tag in ("cut28", "size28"):
        masks["plus__full_R10__" + tag] = masks["short512__full_R10__" + tag]
    for q in RATES:
        masks[f"old__switch__size{q}"] = np.isin(np.arange(len(t)), c.order[: int(q * HOURS)])
        if q != 20:
            masks[f"old__switch__cut{q}"] = c.old_mask["R28"] if q == 28 else protections(c, "R" + str(q))[0]
    arrays(dest / "scores.npz", **data)
    arrays(dest / "owners.npz", **owners)
    arrays(dest / "selected.npz", **masks)
    save(dest / "cuts.json", book)


if __name__ == "__main__":
    for p in POOLS:
        run(p)
