"""Timing hypotheses on actual lines and a label-free selection by accumulated audible evidence."""

from collections import defaultdict
import numpy as np
from corpus import ART, POOLS, SR, BUDGET, Tracks, load, arrays, save
from pair_ears import Together
from persistent import evidence, proposals, spans, TRANSITION
from regions import basic, box


def proposals_for_line(t, j, z):
    time, f, odds, seen = basic(t, j)
    n = len(time)
    assert n == len(z)
    dt = t.hop[j] / SR
    active, cuts, trough = proposals(z[:, 0].astype(float), z[:, 1].astype(float), odds, dt)
    visibility = evidence(z[:, 0], dt)
    d = []
    for v, k in enumerate(("islands", "trough", "whole")):
        choices = [i for i, _ in trough] if k == "trough" else []
        intervals = spans(n, dt, k, active, choices)
        for a, b in intervals:
            row = box(t, j, a, b, k, len(intervals) > 1)
            if row is None:
                continue
            h = seen[a:b]
            power = max(0.0, visibility[a:b].sum() - TRANSITION)
            target = float(np.median(f[a:b][h]))
            d.append([*row, v, power, target])
    return d


def all_regions(p):
    t = Tracks(p)
    dest = ART / p / "bands"
    data = load(dest / "energy.npz")
    rows = []
    for j, a, b in zip(data["track"], data["offset"][:-1], data["offset"][1:]):
        rows.extend(proposals_for_line(t, j, data["energy"][a:b]))
    z = np.asarray(rows)
    arrays(dest / "options.npz", regions=z)
    return t, z


def paired(a, b):
    t = Together(a[0], b[0])
    other = b[1].copy()
    other[:, 0] += t.split
    z = np.vstack([a[1], other])
    return t, z


def plan(value, start, end, price):
    """Weighted interval scheduling, with at least one reported interval per selected family."""
    v = value - price
    # entries ordered by ending time
    prev = np.searchsorted(end, start, side="right")
    best = np.zeros(len(v) + 1)
    take = np.zeros(len(v), bool)
    for i, j in enumerate(prev):
        now = best[j] + v[i]
        take[i] = now > best[i]
        best[i + 1] = max(best[i], now)
    if best[-1] <= 0:
        return [int(v.argmax())]
    out = []
    k = len(v) - 1
    while k >= 0:
        if take[k]:
            out.append(k)
            k = prev[k] - 1
        else:
            k -= 1
    return out[::-1]


def case(t, z, idlist, idx, representative):
    r = idlist
    lines = z[r, 0].astype(int)
    basic_ids = r[lines == representative]
    assert len(basic_ids) > 0
    # Preserve the previous decision exactly in wholly short families.
    if np.max(t.end[lines] - t.start[lines]) < 0.23 * SR:
        return basic_ids, basic_ids, None, None
    q = z[r, 8]
    uniq, inv = np.unique(lines, return_inverse=True)
    power = np.bincount(inv, weights=q)
    chosen = r[lines == uniq[np.argmax(power)]]
    if power.max() <= 0:
        return basic_ids, basic_ids, None, None
    a, b, f = z[r, 1], z[r, 2], z[r, 9]
    overlap = np.minimum(b[:, None], b) - np.maximum(a[:, None], a)
    extent = np.maximum(b[:, None], b) - np.minimum(a[:, None], a)
    same = np.abs(np.log(f[:, None] / f)) <= np.log(1.08)
    witness = (2 * overlap >= extent) & same
    views = 2 * (lines >= t.split) + (t.view[lines] != 0).astype(int)
    bonus = np.zeros(len(r))
    for view in np.unique(views):
        bonus += witness[:, views == view].any(1) & (views != view)
    gain = q + np.log1p(bonus)
    if len(basic_ids):
        f0 = float(np.median(t.freq[t.slice(representative)]))

    def package(ok):
        if not ok.any():
            return None
        order = np.flatnonzero(ok)[np.argsort(b[ok], kind="stable")]
        return (r[order], gain[order], a[order], b[order])

    return basic_ids, chosen, package(q > 0), package((q > 0) & (np.abs(np.log(f / f0)) <= np.log(1.08)))


def solutions(t, z, membership, mask, person):
    rows = defaultdict(list)
    roots = membership[z[:, 0].astype(int)]
    for i in np.flatnonzero((z[:, 7] == 0) & (roots >= 0) & mask[roots]):
        rows[roots[i]].append(i)
    rep = np.full(len(t), -1, int)
    rep[membership[person]] = np.flatnonzero(person)
    assert len(rows) == mask.sum() == person.sum()
    groups = [case(t, z, np.array(v), k, rep[k]) for k, v in sorted(rows.items())]
    out = {"lead": np.concatenate([v[0] for v in groups]), "strong": np.concatenate([v[1] for v in groups])}
    info = {}
    for method, index in (("combine", 2), ("same", 3)):
        fallback = []
        minimal = []
        tests = []
        for item in groups:
            if item[index] is None:
                fallback.extend(item[0])
                # At a binding cost, unsupported alternatives can retain only
                # one region. The longest retained region wins an evidence tie.
                ids = item[0]
                minimal.append(ids[np.lexsort((z[ids, 1] - z[ids, 2], -z[ids, 8]))[0]])
            else:
                tests.append(item[index])

        def choose(price):
            r = (minimal if price > 0 else fallback).copy()
            for ids, value, start, end in tests:
                r.extend(ids[plan(value, start, end, price)])
            return np.array(r)

        selected = choose(0.0)
        out[method] = selected
        price = 0.0
        if len(selected) > BUDGET:
            lo, price = 0.0, 1.0
            while len(choose(price)) > BUDGET:
                price *= 2
                assert price < 1e6
            for _ in range(35):
                m = (lo + price) * 0.5
                if len(choose(m)) > BUDGET:
                    lo = m
                else:
                    price = m
        out[method + "_cap"] = choose(price)
        info[method] = dict(price=price, free=len(selected), paid=len(out[method + "_cap"]))
    for label, ids in out.items():
        assert np.array_equal(np.unique(roots[ids]), np.flatnonzero(mask))
        ordered = ids[np.lexsort((z[ids, 1], roots[ids]))]
        same = np.diff(roots[ordered]) == 0
        assert np.all((z[ordered[:-1], 2] <= z[ordered[1:], 1]) | ~same), label
    return out, info


def build(a, b):
    p = a[0].pool
    t, z = paired(a, b)
    root = ART / p
    dest = root / "bands"
    owner = load(root / "paired" / "owners.npz", ["aligned"])["aligned"]
    decisions = load(root / "paired" / "selected.npz")
    reps = load(root / "paired" / "representatives.npz")
    results, prices = {}, {}
    for key in ("cut24", "cut28", "size28"):
        name = "aligned__sum__" + key
        out, prices[key] = solutions(t, z, owner, decisions[name], reps[name])
        results.update({key + "__" + k: v for k, v in out.items()})
        print(p, key, prices[key], flush=True)
    arrays(dest / "selected.npz", **results)
    save(dest / "prices.json", prices)


if __name__ == "__main__":
    a, b = map(all_regions, POOLS)
    build(a, b)
    build(b, a)
