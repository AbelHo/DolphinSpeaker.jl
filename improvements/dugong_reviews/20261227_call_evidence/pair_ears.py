"""Pair by simultaneous observed pitch, charge every unmatched activation. No labels."""

from collections import defaultdict
from copy import copy
import numpy as np
from scipy.optimize import linear_sum_assignment

from corpus import ART, POOLS, FIRST, LENS, SR, Tracks, ROLES, Corpus, load, arrays, save, tsv, SUM, exposure
from choices import distribute
from allocate import protections
from select_rows import tail

MODE = "short512"
RECIP = 10.0


class Together(Tracks):
    """Two aligned archives on the same physical clock. No cross-recording searches."""

    def __init__(self, a, b):
        self.pool = a.pool
        self.split = len(a)
        for k in (
            "clock",
            "freq",
            "odds",
            "view",
            "hop",
            "file",
            "null",
            "score",
            "conf",
            "old",
            "start",
            "end",
            "member",
            "lower",
            "upper",
            "group",
            "source",
        ):
            setattr(self, k, np.concatenate([getattr(a, k), getattr(b, k)]))
        self.offset = np.r_[a.offset, b.offset[1:] + a.offset[-1]]
        self.lead = np.r_[a.lead, b.lead + len(a)]

    def key(self, j):
        root = self.pool if j < self.split else POOLS[1 - POOLS.index(self.pool)]
        return root + "/" + super().key(j)


def shifts(t, other, moving):
    """Common translation per family. Keep all its members on the same recording."""
    delta = np.zeros(len(t), np.int64)
    if moving:
        idx = np.flatnonzero(other >= 0)
        root = other[idx]
        left = np.full(len(t), 2**62, np.int64)
        right = np.zeros(len(t), np.int64)
        np.minimum.at(left, root, t.start[idx])
        np.maximum.at(right, root, t.end[idx])
        f = t.file[idx]
        room = LENS[f] - FIRST[f] - (right[root] - left[root]) + 1
        move = np.rint((LENS[f] - FIRST[f]) * 0.37).astype(np.int64)
        delta[idx] = (left[root] - FIRST[f] + move) % room + FIRST[f] - left[root]
        assert (t.start[idx] + delta[idx] >= FIRST[f]).all() and (t.end[idx] + delta[idx] <= LENS[f]).all()
    return delta


def translated(t, delta):
    u = copy(t)
    u.start = t.start + delta
    u.end = t.end + delta
    u.clock = t.clock.astype(np.int64) + np.repeat(delta, np.diff(t.offset))
    return u


def concordance(t, i, j):
    if t.hop[j] > t.hop[i]:
        i, j = j, i
    u, v = t.slice(i), t.slice(j)
    x, y = t.clock[u], t.clock[v]
    p = np.searchsorted(y, x)
    a, b = (p - 1).clip(0, len(y) - 1), p.clip(0, len(y) - 1)
    k = np.where(abs(y[a] - x) <= abs(y[b] - x), a, b)
    # 512 and original have aligned centers. Opposite tie half a coarse step away.
    fi, fj = t.freq[u], t.freq[v][k]
    agree = (abs(y[k] - x) <= t.hop[j] // 2) & (
        abs(fi - fj) <= np.maximum(SR / (4 * t.hop[j]), 0.03 * (fi + fj) * 0.5)
    )
    n = int(agree.sum())
    share = min(1.0, n * t.hop[i] / min(len(x) * t.hop[i], len(y) * t.hop[j]))
    return share if n >= 3 and share >= 0.50 else 0.0


def candidates(t, root):
    members = defaultdict(list)
    rows = np.flatnonzero(root >= 0)
    for j in rows:
        members[root[j]].append(j)
    for f, idx in enumerate(t.rows):
        lead = idx[root[idx] == idx]
        a, b = lead[lead < t.split], lead[lead >= t.split]
        if not len(a) or not len(b):
            continue
        b = b[np.argsort(t.start[b], kind="stable")]
        first = t.start[b]
        for i in a:
            r = b[: np.searchsorted(first, t.end[i])]
            r = r[t.end[r] > t.start[i]]
            overlap = np.minimum(t.end[i], t.end[r]) - np.maximum(t.start[i], t.start[r])
            span = np.maximum(t.end[i], t.end[r]) - np.minimum(t.start[i], t.start[r])
            for j, h in zip(r[10 * overlap >= 3 * span], (overlap / span)[10 * overlap >= 3 * span]):
                pairs = [(i, w) for w in members[j]] + [(w, j) for w in members[i] if w != i]
                best = max((concordance(t, x, y), int(x == i and y == j), x, y) for x, y in pairs)
                if best[0] > 0:
                    yield f, i, j, h * best[0], best[2], best[3]


def partner(t, root):
    result = np.full(len(t), -1, np.int32)
    offers = list(candidates(t, root))
    byfile = defaultdict(list)
    for f, i, j, w, x, y in offers:
        byfile[f].append((i, j, w))
    for f, entries in byfile.items():
        a = np.array(sorted({i for i, j, w in entries}))
        b = np.array(sorted({j for i, j, w in entries}))
        matrix = np.zeros((len(a), len(b)))
        for i, j, w in entries:
            matrix[np.searchsorted(a, i), np.searchsorted(b, j)] = w
        left, right = linear_sum_assignment(matrix, maximize=True)
        live = matrix[left, right] > 0
        u, v = a[left[live]], b[right[live]]
        result[u] = v
        result[v] = u
    use = np.flatnonzero(result >= 0)
    assert np.array_equal(result[result[use]], use)
    assert np.all(t.file[use] == t.file[result[use]])
    return result, np.asarray(offers, dtype=float).reshape(-1, 6)


def together(a, b):
    t = Together(a.t, b.t)
    v = b.owners[MODE]
    roots = np.r_[a.owners[MODE], np.where(v >= 0, v + t.split, -1)]
    return t, roots


def attach(t, roots, opposite):
    primary_first = roots.copy()
    b = (np.arange(len(t)) >= t.split) & (roots >= 0) & (opposite[roots] >= 0)
    primary_first[b] = opposite[roots[b]]
    return primary_first


def strength(c):
    t = c.t
    d = load(ART / c.pool / "ranked" / "scores.npz", [MODE + "__full__held", MODE + "__full__cal"])
    test, cal = d.values()
    a, b = np.zeros((2, len(t)))
    for h, (_, g) in ROLES.items():
        ix = (t.group == g) & np.isfinite(cal)
        iy = (t.group == h) & np.isfinite(test)
        b[ix] = 1.0 / (RECIP + tail(cal[ix], cal[ix]) / exposure(g))
        a[iy] = 1.0 / (RECIP + tail(cal[ix], test[iy]) / exposure(g))
    return np.stack([a, b])


def build(a, b):
    dest = ART / a.pool / "paired"
    t, root = together(a, b)
    other = root.copy()
    other[: t.split] = -1
    records = []
    families = {}
    methods = {}
    choices = {}
    pairs = {}
    selected = load(ART / a.pool / "ranked" / "selected.npz")
    selected.update(load(ART / a.pool / "neighbors" / "selected.npz"))
    for name, moving in (("aligned", False), ("moved", True)):
        delta = shifts(t, other, moving)
        u = translated(t, delta) if moving else t
        partner_idx, offers = partner(u, root)
        own = attach(t, root, partner_idx)
        families[name] = own
        pairs[name + "_pair"] = partner_idx
        pairs[name + "_proposals"] = offers
        pairs[name + "_delta"] = delta
        n = (partner_idx >= 0).sum() // 2
        records.append(
            dict(pool=t.pool, view=name, offers=len(offers), pairs=n, families=len(np.unique(own[own >= 0])))
        )
        for key, label in [
            ("short512__full_R10__cut28", "attach__cut28"),
            ("short512__full_R10__size28", "attach__size28"),
            ("short512__company__size", "neighbor__size28"),
        ]:
            primary = np.r_[selected[key], np.zeros(len(b.t), bool)]
            methods[name + "__" + label] = primary
            choices[name + "__" + label] = primary
    companion = pairs["aligned_pair"]
    roots = families["aligned"] == np.arange(len(t))
    weight = np.concatenate([strength(a), strength(b)], axis=1)
    second = np.where(companion[None, :] >= 0, weight[:, companion], 0.0)
    protect = [np.r_[mask, np.zeros(len(b.t), bool)] for mask in protections(a, "R10")]
    receipt = {}
    for formula, raw in (("sum", weight + second), ("either", np.maximum(weight, second))):
        score = np.where(roots, raw, -np.inf)
        accepted, cuts, rates = distribute(t.group, score, protect, (20, 24, 28))
        receipt[formula] = cuts
        pairs[formula + "_score"] = score
        pairs[formula + "_rate"] = rates
        for point, mask in accepted.items():
            key = "aligned__" + formula + "__" + point
            methods[key] = mask
            choice = mask.copy()
            change = mask & ~protect[0] & (second[0] > weight[0])
            choice[change] = False
            choice[companion[change]] = True
            assert np.array_equal(np.sort(families["aligned"][choice]), np.flatnonzero(mask))
            choices[key] = choice
    arrays(dest / "owners.npz", **families)
    arrays(dest / "pairs.npz", **pairs)
    arrays(dest / "selected.npz", **methods)
    arrays(dest / "representatives.npz", **choices)
    save(dest / "cuts.json", receipt)
    print(records, flush=True)
    return records


if __name__ == "__main__":
    a, b = (Corpus(p, with_physical=False) for p in POOLS)
    tsv(SUM / "pairing_counts.tsv", build(a, b) + build(b, a))
