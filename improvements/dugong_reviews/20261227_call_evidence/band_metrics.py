"""Audit purchased regions and the proposal-specific simultaneous assignment ceilings."""

import numpy as np

from corpus import ART, POOLS, SUM, LENS, Tracks, load, tsv, arrays
from band_options import paired
from graph import make, KIND
from assign import optimize
from count_regions import assessment, burden


def input_data(pool):
    return Tracks(pool), load(ART / pool / "bands" / "options.npz")["regions"]


def hypotheses(t, z, padded):
    rows = z[:, 0].astype(int)
    step = t.hop[rows]
    starts = t.start[rows] + z[:, 5].astype(int) * step
    ends = np.minimum(LENS[t.file[rows]], t.start[rows] + z[:, 6].astype(int) * step)
    first = np.empty(len(rows), int)
    last = np.empty(len(rows), int)
    for j, u in enumerate(rows):
        a, b = t.offset[u : u + 2]
        x = t.clock[a:b]
        first[j], last[j] = np.searchsorted(x, [x[0] + step[j] * z[j, 5], x[0] + step[j] * z[j, 6]]) + a
    assert np.all(last > first)
    if padded:
        starts = z[:, 1].astype(int)
        ends = z[:, 2].astype(int)
    return dict(row=rows, start=starts, end=ends, low=z[:, 3], high=z[:, 4], first=first, last=last)


def remaining(t, d, mask, rep, owner, boxes, miss):
    e = load(d / "paired" / "edges_aligned.npz")
    parent = owner[e["line"]]
    base = (parent >= 0) & mask[parent]
    extra = base.copy()
    for r in np.flatnonzero(miss):
        ix = np.flatnonzero(base & (e["ref"] == r))
        for u in np.unique(parent[ix]):
            rows = boxes[owner[boxes[:, 0].astype(int)] == u]
            ii = ix[parent[ix] == u]
            free = ~((e["start"][ii, None] < rows[:, 2]) & (e["end"][ii, None] > rows[:, 1])).any(1)
            extra[ii] = free
    choices = {
        "family": base,
        "lead": base & rep[e["line"]],
        "free": extra,
        "free3": extra & (e["observed"] >= 3),
    }
    return {k: int(miss[np.unique(e["ref"][v])].sum()) for k, v in choices.items()}


def run(a, b):
    p = a[0].pool
    t, z = paired(a, b)
    root = ART / p
    owner = load(root / "paired" / "owners.npz", ["aligned"])["aligned"]
    selected = load(root / "bands" / "selected.npz")
    bought = load(root / "paired" / "selected.npz")
    person = load(root / "paired" / "representatives.npz")
    actual = []
    reach = []
    avoid = []
    matches = {}
    lines = z[:, 0].astype(int)
    parents = owner[lines]
    for tag, ids in selected.items():
        budget, method = tag.split("__")
        mask = bought["aligned__sum__" + budget]
        rep = person["aligned__sum__" + budget]
        v = z[ids, :7]
        stats, match = assessment(t, v)
        cost = burden(t, v)
        assert np.array_equal(np.unique(parents[ids]), np.flatnonzero(mask))
        assert len(v) == cost["intervals"]
        cost["lines"] = cost.pop("parents")
        actual.append(
            dict(
                pool=p,
                budget=budget,
                rule=method,
                parents=int(mask.sum()),
                **cost,
                other_line=int((~rep[lines[ids]]).sum()),
                **stats,
            )
        )
        matches.update({tag + "__" + k: v for k, v in match.items()})
        if budget == "cut28" and method == "lead":
            ref = load(root / "regions" / "matches.npz")
            for k in ("joint", "strict"):
                assert np.array_equal(match[k] >= 0, ref["pair28__islands__" + k] >= 0)
            miss = (match["joint"] < 0) & KIND
            avoid.append(dict(pool=p, misses=miss.sum(), **remaining(t, root, mask, rep, owner, v, miss)))
    for padded in (False, True):
        piece = hypotheses(t, z, padded)
        e = make(t, piece, "real")
        arrays(root / "bands" / ("edges_pad.npz" if padded else "edges.npz"), **e)
        for budget in ("cut24", "cut28", "size28"):
            key = "aligned__sum__" + budget
            mask = bought[key]
            live = (parents >= 0) & mask[parents]
            lead = person[key][lines]
            groups = {
                "lead": lead & (z[:, 7] == 0),
                "members": z[:, 7] == 0,
                "lead_all": lead,
                "members_all": np.ones(len(z), bool),
            }
            for mode, uses in groups.items():
                use = live & uses
                edges = {k: v[use[e["piece"]]] for k, v in e.items()}
                r = dict(
                    pool=p,
                    budget=budget,
                    padded=int(padded),
                    options=mode,
                    parents=int(mask.sum()),
                    hypotheses=use.sum(),
                )
                for name, cut in (("joint", 0.3), ("strict", 0.5)):
                    s, chosen, *_ = optimize(edges, owner, np.ones(len(t), bool), threshold=cut)
                    r.update(
                        {
                            name + "_c": s["selected_chirp"],
                            name + "_t": s["selected_trill"],
                            name + "_total": s["total_max"],
                            name + "_t_given751": s["trill_if_751"],
                        }
                    )
                reach.append(r)
    # After every decision, diagnose remaining trills against every padded
    # option, counting an append only if it conflicts with no interval of its family.
    miss = KIND & (matches["cut28__combine__joint"] < 0)
    schedule = selected["cut28__combine"]
    eligible = bought["aligned__sum__cut28"]
    parent = owner[e["line"]]
    use = (parent >= 0) & eligible[parent] & miss[e["ref"]]
    free = np.zeros(len(parent), bool)
    for j in np.flatnonzero(use):
        existing = schedule[parents[schedule] == parent[j]]
        free[j] = not np.any((z[existing, 1] < e["end"][j]) & (z[existing, 2] > e["start"][j]))
    avoid[0]["schedule_misses"] = int(miss.sum())
    for k, name in enumerate(("islands", "trough", "whole")):
        method = z[e["piece"], 7] == k
        for suffix, allowed in (("", use), ("_free", free)):
            tag = "schedule_" + name + suffix
            witness = np.zeros(len(miss), bool)
            witness[e["ref"][method & allowed]] = True
            matches[tag] = witness
            avoid[0][tag] = int(witness.sum())
    arrays(root / "bands" / "matches.npz", **matches)
    return actual, reach, avoid


if __name__ == "__main__":
    a, b = map(input_data, POOLS)
    for key, x, y in zip(("bands", "band_limits", "remaining"), run(a, b), run(b, a)):
        tsv(SUM / (key + ".tsv"), x + y)
