"""Optimistic representation limits. Uses April truth deliberately. Never an inference step."""

from collections import defaultdict

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

from highlights import archived, geometry
from matches import References
from screen import Signals, iou
from shared import OUT, POOLS, load, save, write

# No reflected or equal-count nulls. An actual parent can use only a single rule.
OPTIONS = ("grown", "core", "padded", "valley", "conservative", "peaks", "multi", "noise", "ten")
METRICS = ("time30", "joint", "time50", "typed_joint")


def views(a, t, method):
    parents, _, boxes = (
        archived(a, method) if method in ("core", "padded", "valley") else geometry(a, method)
    )
    rec = a.rec[parents]
    for f in np.unique(t.rec):
        i = np.flatnonzero(t.rec == f)
        js = np.flatnonzero(rec == f)
        if not len(js):
            continue
        v = iou(boxes[js], t.boxes[i])
        good = v >= 0.30
        rows = np.flatnonzero(good.any(1))
        b = iou(boxes[js[rows], 2:], t.boxes[i, 2:])
        for m, x in enumerate(rows):
            parent = int(parents[js[x]])
            typed = a.trill[parent] == t.trill[i]
            joint = good[x] & (b[m] >= 0.10)
            yield parent, [tuple(i[ok].tolist()) for ok in (good[x], joint, v[x] >= 0.50, joint & typed)]


def combinations(options):
    """Enumerate all references that a single disjoint partition could match."""
    states = {frozenset()}
    for choices in options:
        states |= {s | {v} for s in states for v in choices if v not in s}
    states.discard(frozenset())
    return states


def possible(a, t):
    sets = {k: defaultdict(set) for k in METRICS}
    for method in OPTIONS:
        per = defaultdict(list)
        for j, choices in views(a, t, method):
            per[j].append(choices)
        for j, rows in per.items():
            for k, opts in zip(METRICS, zip(*rows)):
                sets[k][j].update(combinations(opts))
    return sets


def solve(sets, mask, t):
    options = [(j, tuple(sorted(s))) for j in sorted(sets) if mask[j] for s in sorted(sets[j], key=sorted)]
    rows = []
    cols = []
    for k, (j, refs) in enumerate(options):
        rows.extend([len(t.refs) + j, *refs])
        cols.extend([k] * (1 + len(refs)))
    m = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(mask) + len(t.refs), len(options)))
    # Select at most one attainable subset per parent and use each mark at most once.
    cf = np.array([np.count_nonzero(~t.trill[list(r)]) for _, r in options])
    tf = np.array([len(r) for _, r in options]) - cf

    def best(obj, req=False):
        constraints = [LinearConstraint(m, 0.0, 1.0)]
        if req:
            constraints.append(LinearConstraint(cf[None, :], 751.0, np.inf))
        solved = milp(
            -obj.astype(float),
            integrality=np.ones(len(options)),
            bounds=Bounds(0, 1),
            constraints=constraints,
            options={"mip_rel_gap": 0.0},
        )
        assert solved.success and solved.mip_gap == 0
        sel = np.rint(solved.x).astype(int)
        assert (m @ sel <= 1).all() and abs(obj @ sel + solved.fun) < 1e-5
        if req:
            assert cf @ sel >= 751
        return int(obj @ sel)

    c = best(cf)
    r = best(tf)
    conditional = best(tf, True) if c >= 751 else None
    return dict(
        chirp_max=c,
        trill_max=r,
        trill_if_751=conditional,
        possible=bool(conditional is not None and conditional >= 217),
    )


def compare(p, support):
    a = Signals(p)
    t = References(a)
    sets = possible(a, t)
    masks = load(OUT / p / "transfer.npz", ["score_peak", "score_other"])
    masks.update(R28=a.broad, all=np.ones(len(a.uid), bool))
    rows = []
    for label, mask in masks.items():
        for metric in METRICS:
            z = solve(sets[metric], mask, t)
            possible_refs = {
                r for j, options in sets[metric].items() if mask[j] for opt in options for r in opt
            }
            support[f"{p}__{label}__{metric}"] = np.isin(np.arange(len(t.refs)), list(possible_refs))
            rows.append(dict(pool=p, queue=label, metric=metric, parents=mask.sum(), **z))
            print(p, label, metric, z["chirp_max"], z["trill_max"], z["trill_if_751"])
    save(p + "/oracle.json", dict(options=OPTIONS, results=rows))
    return rows


if __name__ == "__main__":
    support = {}
    write("oracle.tsv", [r for p in POOLS for r in compare(p, support)])
    np.savez_compressed(OUT / "compatible.npz", **support)
    rows = []
    t = References(Signals(POOLS[0]))
    for label in ["R28", "all", "score_peak", "score_other"]:
        for metric in METRICS:
            a, b = [support[f"{p}__{label}__{metric}"] for p in POOLS]
            for subset, m in [
                ("main", a),
                ("repeat", b),
                ("main_only", a & ~b),
                ("repeat_only", b & ~a),
                ("either", a | b),
                ("neither", ~a & ~b),
            ]:
                c, r = t.counts(m)
                rows.append(dict(queue=label, metric=metric, subset=subset, chirps=c, trills=r))
    write("compatible.tsv", rows)
