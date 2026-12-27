"""Label-free reranking of unprotected families. No reference inputs or interval selection."""

import copy
import numpy as np
from corpus import Corpus, ROLES, SR, LENS, FIRST, POOLS, ART, BUDGET, arrays, save
from families import associate, displacement
from select_rows import addition

VIEWS = ("short512", "long", "displaced512")
PRIMARY = "company"
ARMS = ("sound", "nearest", "density", "company", "shift", "permute")


def displaced_owners(t):
    """Repeat the archived displacement on 512 alone, before associating families."""
    clone = copy.copy(t)
    clone.view = t.view.copy()
    clone.view[t.view == 1] = 3  # exclude 256 entirely, including from anchor formation
    owner = associate(clone, "shift")[0]
    assert np.array_equal(owner >= 0, t.old | ((t.view == 2) & ~t.null))
    return owner


def clock_delta(t, view):
    return displacement(t, "shift") if view == "displaced512" else np.zeros(len(t), np.int64)


def anchors_and_scores(c, tag):
    t = c.t
    score = c.pulse[tag].copy()
    if tag == "held":
        score[t.lead] = c.old["score_S"]
        return c.r28, score
    assert tag == "cal"
    for h in ROLES:
        score[t.lead[c.cal[h + "_index"]]] = c.cal[h + "_S"]
    return c.old_mask["R28_cal"], score


def pairs(c, targets, anchor, mid, shift=False):
    """Distinct neighbors in the same file, no overlapping active intervals."""
    t = c.t
    left, right, dt = [], [], []
    for f, row in enumerate(t.rows):
        a, b = row[targets[row]], row[anchor[row]]
        if not len(b) or not len(a):
            continue
        t0 = mid[b]
        if shift:
            length = (LENS[f] - FIRST[f]) / SR
            lo = FIRST[f] / SR
            t0 = lo + (t0 - lo + 0.37 * length) % length
        gap = abs(mid[a, None] - t0)
        overlap = gap < (c.duration[a, None] + c.duration[b]) * 0.5
        i, j = np.nonzero((gap < 90) & (gap >= 0.06) & ~overlap & (a[:, None] != b))
        left.append(a[i])
        right.append(b[j])
        dt.append(gap[i, j])
    if not dt:
        return np.empty(0, int), np.empty(0, int), np.empty(0)
    return tuple(np.concatenate(x) for x in (left, right, dt))


def similarity(x, i, j):
    # Physical coordinates: octaves, log2 seconds and shape in octaves.
    f = abs(x[i, 1] - x[j, 1])
    pitch = np.maximum(np.exp(-0.5 * (f / 0.32) ** 2), 0.25 * np.exp(-0.5 * ((f - 1) / 0.24) ** 2))
    d = (x[i, 0] - x[j, 0]) / 1.15
    a = (x[i, 4] - x[j, 4]) / 0.22
    b = (x[i, 5] - x[j, 5]) / 0.14
    return pitch * np.exp(-0.5 * (d * d + a * a + b * b))


def signals(c, owner, view, tag, *, include_anchors=False):
    t = c.t
    anchor, score = anchors_and_scores(c, tag)
    assert np.all(owner[anchor] == np.flatnonzero(anchor))
    target = owner == np.arange(len(t))
    if not include_anchors:
        target &= ~anchor
    assert np.all(np.isfinite(score[target]))
    local = np.full(len(t), -np.inf)
    local[target] = 0.65 * score[target].clip(-6, 4)
    results = {"sound": np.where(target, score, -np.inf)}
    mid = c.mid + clock_delta(t, view) / SR
    rate = 28 / 3600
    rng = np.random.default_rng(20261227)
    perm = np.arange(len(t))
    for row in t.rows:
        k = row[anchor[row]]
        perm[k] = rng.permutation(k)
    for shifted in (False, True):
        i, j, d = pairs(c, target, anchor, mid, shift=shifted)
        kernel = 0.5 * (np.exp(-d) / 2 + np.exp(-d / 10) / 20)

        def boost(w):
            return np.log1p(np.bincount(i, weights=w * kernel, minlength=len(t)) / rate)

        if shifted:
            results["shift"] = local + boost(similarity(c.x, i, j))
        else:
            near = np.full(len(t), 100.0)
            np.minimum.at(near, i, d)
            results["nearest"] = np.where(target, -near, -np.inf)
            results["density"] = local + boost(1.0)
            results["company"] = local + boost(similarity(c.x, i, j))
            results["permute"] = local + boost(similarity(c.x, i, perm[j]))
    return results


def run(pool):
    c = Corpus(pool)
    t = c.t
    dest = ART / pool / "neighbors"
    selected, receipts, owners = {}, {}, {}
    for view in VIEWS:
        own = c.owners[view] if view in c.owners else displaced_owners(t)
        owners[view] = own
        held = signals(c, own, view, "held")
        cal = signals(c, own, view, "cal")
        arrays(
            dest / (view + ".npz"),
            **{
                f"{k}_{m}": np.where(np.isfinite(z[m]), z[m], -np.inf)
                for k, z in [("test", held), ("cal", cal)]
                for m in ARMS
            },
        )
        for method in ARMS if view == VIEWS[0] else ("sound", PRIMARY):
            key = view + "__" + method
            transfer, pooled, cuts, rate = addition(
                t, held[method], cal[method], c.r28, c.old_mask["R28_cal"]
            )
            assert pooled.sum() == BUDGET and (transfer >= c.r28).all() and (pooled >= c.r28).all()
            assert np.array_equal(own[pooled | transfer], np.flatnonzero(pooled | transfer))
            selected[key + "__cut"] = transfer
            selected[key + "__size"] = pooled
            receipts[key] = cuts
    arrays(dest / "owners.npz", **owners)
    arrays(dest / "selected.npz", **selected)
    save(dest / "cuts.json", receipts)


if __name__ == "__main__":
    for p in POOLS:
        run(p)
