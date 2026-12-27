"""Evaluation only. Reuse the original time, band, exposure and simultaneous assignment contract."""

import copy
import numpy as np

from corpus import Corpus, ART, SUM, OUT, POOLS, BUDGET, Tracks, load, tsv, arrays
from corroborate import clock_delta
from select_rows import listen
from concrete import edges, assess
from assign import optimize


def active_rows(owner, chosen):
    assert chosen.dtype == bool and np.array_equal(owner[chosen], np.flatnonzero(chosen))
    return (owner >= 0) & chosen[owner]


def foreground(t, use, delta):
    """Compute genuine trajectories for the concrete lists, even under displaced timing."""
    tc = copy.copy(t)
    tc.start, tc.end = t.start + delta, t.end + delta
    if np.any(delta):
        tc.clock = t.clock + np.repeat(delta, np.diff(t.offset))
    tc.__dict__["rows"] = [idx[use[idx]] for idx in t.rows]
    box = np.full((len(t), 4), np.nan)
    for j in np.flatnonzero(use):
        pad = max(150.0, 0.08 * float(np.median(t.freq[t.slice(j)])))
        box[j] = tc.start[j], tc.end[j], max(0, t.lower[j] - pad), t.upper[j] + pad
    return tc, edges(tc, box)


def oracle(e, owner, active, *, half=True):
    record = {}
    result = {}
    configs = [("joint", {}), ("strict", {"threshold": 0.5})]
    if half:
        configs += [("three", {"min_centers": 3}), ("half", {"min_fraction": 0.5})]
    for name, kw in configs:
        s, chosen, avail, _ = optimize(e, owner, active, **kw)
        result[name] = chosen
        result[name + "_avail"] = avail
        record.update(
            {
                name + "_c": s["selected_chirp"],
                name + "_t": s["selected_trill"],
                name + "_total": s["total_max"],
            }
        )
        if name == "joint":
            record.update(at793=s["trill_if_793"], gate=s["gate"], active_edges=s["edges"])
    return record, result


def evaluate(pool, dest, family, selected, *, representatives=None, primary=(), half=True):
    """Each key is 'case__policy__setting'. Masks are on the root track index."""
    t = Tracks(pool)
    real = load(OUT / pool / "edges_real.npz")
    by = {}
    data = {}
    rows = []
    for key, chosen in selected.items():
        view, method, size = key.split("__")
        own = family[view]
        active = active_rows(own, chosen)
        shifted = view == "displaced512"
        if shifted and "move" not in by:
            by["move"] = load(OUT / pool / "edges_shift.npz")
        e = by["move"] if shifted else real
        out, hit = oracle(e, own, active, half=half)
        case = "shift" if shifted else "old"
        cost = listen(t, active, own, case)
        if case not in by:
            use = np.zeros(len(t), bool)
            for name, q in selected.items():
                if name.startswith("displaced512__") == shifted:
                    use |= q if representatives is None else representatives[name]
            by[case] = foreground(t, use, clock_delta(t, view))
        tc, per = by[case]
        lead = np.flatnonzero(chosen if representatives is None else representatives[key])
        assert np.array_equal(np.sort(own[lead]), np.flatnonzero(chosen))
        stats, calc = assess(tc, lead, per)
        data.update({key + "__ceiling_" + k: v for k, v in hit.items()})
        data.update({key + "__" + k: v for k, v in calc.items()})
        row = dict(
            pool=pool,
            view=view,
            method=method,
            budget=size,
            parents=int(chosen.sum()),
            old=int((chosen & t.old).sum()),
            lines=int(active.sum()),
            seconds=round(cost["seconds"], 2),
            limit=int(chosen.sum() <= BUDGET),
            **{"max_" + k: v for k, v in out.items()},
        )
        for k, v in stats.items():
            if isinstance(v, list):
                row[k + "_c"], row[k + "_t"] = v
            else:
                row[k] = v
        rows.append(row)
        if method in primary:
            print(
                pool,
                key,
                row["parents"],
                "possible",
                out["joint_c"],
                out["joint_t"],
                "actual",
                stats["joint"],
                "found",
                stats["found"],
                flush=True,
            )
    arrays(dest / "matches.npz", **data)
    tsv(dest / "table.tsv", rows)
    return rows


def neighbors(pool):
    dest = ART / pool / "neighbors"
    c = Corpus(pool, with_physical=False)
    families = load(dest / "owners.npz")
    families["old"] = c.owners["old"]
    chosen = load(dest / "selected.npz")
    chosen["old__switch__cut"] = c.r28
    chosen["old__switch__size"] = np.isin(np.arange(len(c.t)), c.order[:BUDGET])
    for v in ["short512", "long"]:
        mask_key = v + "__R28_size"
        mask = load(OUT / pool / "masks.npz", [mask_key])[mask_key]
        owner = families[v]
        active = mask & (owner == np.arange(len(c.t)))
        chosen[v + "__legacy__size"] = active
    # Legacy comparator retained original lead on a protected root, promoting line elsewhere.
    legacy = load(
        OUT / pool / "concrete.npz", [v + "__R28_size__representative" for v in ("short512", "long")]
    )
    reps = dict(chosen)
    for v in ["short512", "long"]:
        reps[v + "__legacy__size"] = np.isin(np.arange(len(c.t)), legacy[v + "__R28_size__representative"])
    arrays(dest / "compared.npz", **chosen)
    arrays(dest / "representatives.npz", **reps)
    rows = evaluate(pool, dest, families, chosen, representatives=reps, primary=("company", "legacy"))
    previous = load(OUT / pool / "concrete.npz")
    now = load(dest / "matches.npz")
    for name, prior in [
        ("old__switch__cut", "old__R28"),
        ("old__switch__size", "old__size"),
        ("long__legacy__size", "long__R28_size"),
        ("short512__legacy__size", "short512__R28_size"),
    ]:
        for m in ("joint", "strict", "time30", "found"):
            assert np.array_equal(now[name + "__" + m], previous[prior + "__" + m]), (pool, name, m)
    return rows


if __name__ == "__main__":
    tsv(SUM / "neighbors.tsv", [r for p in POOLS for r in neighbors(p)])
