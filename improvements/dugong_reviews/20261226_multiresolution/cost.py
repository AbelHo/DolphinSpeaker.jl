"""Re-use the fixed acoustic scores. Trace support against actual parent count."""

import numpy as np

from lab import OUT, POOLS, load, arrays
from tracks import Tracks, tsv
from graph import scope
from assign import optimize
from select_rows import anchors, addition, listen, reachable, QUOTA

BUDGETS = [3450, 4000, 5000, 6000, 8000, 12000, 20000, 40000]
METHODS = ("short", "short512", "short256", "long", "shift", "null")


def proposal_order(t, owner, case, protected, local, scores):
    active = owner >= 0
    anchor = protected["R28"]
    only = t.old & active & anchor[owner]
    if local:
        applicable = reachable(t, only, active, case)
    else:
        applicable = active
    q = np.flatnonzero(applicable & ~t.old)
    stats = []
    for k in ("held", "cal"):
        values = np.full(len(t), -np.inf)
        np.maximum.at(values, owner[q], scores[k][q])
        stats.append(values)
    # Local candidates use full-pass calibration. As the ranking is by best
    # visible line, no outside-window held measurements set a local score.
    if local:
        all_rows = np.flatnonzero(active & ~t.old)
        np.maximum.at(stats[1], owner[all_rows], scores["cal"][all_rows])
    _, pool, _, rate = addition(t, *stats, anchor, protected["R28_cal"])
    roots = np.flatnonzero(np.isfinite(rate))
    order = roots[np.lexsort((roots, -stats[0][roots], rate[roots]))]
    ax = np.flatnonzero(anchor)
    assert not np.intersect1d(ax, order).size
    return applicable, np.r_[ax, order], len(ax)


def measure(t, owner, case, protected, local, scores, graph, masks):
    allowed, order, base = proposal_order(t, owner, case, protected, local, scores)
    rank = np.full(len(t), np.iinfo(np.int32).max, np.int32)
    rank[order] = np.arange(1, len(order) + 1)
    line_rank = np.where(allowed, rank[owner], np.iinfo(np.int32).max)
    channel = "local" if local else "full"
    if not local:
        assert np.array_equal(line_rank <= QUOTA, masks[case + "__R28_size"])
    if local and case in ("short", "long", "shift", "null"):
        assert np.array_equal(allowed, masks[case + "__R28_neighborhood"])
    # All unselected old lines remain excluded unless they are reactivated by a new line.
    cache = {}

    def value(n):
        if n not in cache:
            cache[n] = optimize(graph, owner, line_rank <= n)[0]
        return cache[n]

    crossing = None
    if value(len(order))["gate"]:
        lbound = base - 1
        ubound = len(order)
        while lbound + 1 < ubound:
            k = (lbound + ubound) // 2
            if value(k)["gate"]:
                ubound = k
            else:
                lbound = k
        crossing = ubound
        assert value(crossing)["gate"] == 1 and (crossing == base or value(crossing - 1)["gate"] == 0)
    rows = []
    budgets = sorted(
        {
            base,
            len(order),
            *[n for n in BUDGETS if base <= n <= len(order)],
            *([crossing] if crossing else []),
        }
    )
    for n in budgets:
        use = line_rank <= n
        result = listen(t, use, owner, case)
        assert result["parents"] == n
        point = value(n)
        strict = optimize(graph, owner, use, 0.50)[0]
        rows.append(
            dict(
                pool=t.pool,
                case=case,
                scope=channel,
                **result,
                chirps=point["chirp_max"],
                trills=point["trill_max"],
                trill_if_793=point["trill_if_793"],
                strict_chirps=strict["chirp_max"],
                strict_trills=strict["trill_max"],
                first_feasible=int(n == crossing),
                all_available=int(n == len(order)),
            )
        )
    return rows, order, allowed


def main():
    out = []
    for p in POOLS:
        root = OUT / p
        t = Tracks(p)
        families = load(root / "families.npz")
        scores = load(root / "frozen_scores.npz")
        masks = load(root / "masks.npz")
        protected, _ = anchors(t)
        data = {}
        for case in METHODS:
            edges = load(root / f"edges_{scope(case)}.npz")
            for local in [False, True]:
                rows, order, allowed = measure(
                    t, families[case], case, protected, local, scores, edges, masks
                )
                out.extend(rows)
                k = case + ("_local" if local else "_full")
                data[k + "_order"] = order.astype(np.int32)
                data[k + "_allowed"] = allowed
                print(
                    p,
                    k,
                    "budget",
                    [
                        (r["parents"], r["chirps"], r["trills"])
                        for r in rows
                        if r["first_feasible"] or r["parents"] == 3450 or r["all_available"]
                    ],
                    flush=True,
                )
        arrays(root / "cost_order.npz", **data)
    tsv(OUT / "cost.tsv", out)


if __name__ == "__main__":
    main()
