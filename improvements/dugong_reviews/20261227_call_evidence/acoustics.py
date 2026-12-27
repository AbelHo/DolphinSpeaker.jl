"""Measurements computed without Raven, detector naming scores, or any review inputs."""

import copy
import numpy as np
from numba import njit

from corpus import Corpus, ART, POOLS, arrays
from corroborate import pairs, similarity
from families import associate

TARGETS = ("short512", "old", "long", "phase64")


def view(c, case):
    if case == "phase64":
        # Exclude the second phase before associating, including as an anchor.
        t = copy.copy(c.t)
        t.view = c.t.view.copy()
        t.view[t.view == 4] = 2
        own, how = associate(t, "long")
        assert np.array_equal(own >= 0, t.old | ((c.t.view == 3) & ~t.null))
        return own, how
    return c.owners[case], c.owners[case + "_why"]


@njit(cache=True)
def motion(ids, clock, freq, offset, hop):
    """Measure the signed slopes and the persistence of actual motion, excluding gaps."""
    result = np.zeros((len(ids), 12))
    for z, k in enumerate(ids):
        a, b = offset[k], offset[k + 1]
        y = np.log2(freq[a:b].astype(np.float64))
        x = clock[a:b]
        result[z, 0] = (b - a) * hop[k] / (x[-1] - x[0] + hop[k])
        result[z, 1] = y.max() - y.min()
        result[z, 2] = (y[-1] - y[0]) / max(0.01, result[z, 1])
        result[z, 3] = np.std(y)
        for j, dt in enumerate((768, 1536)):  # 16/32 ms
            # For these grids both lags are exact multiples of the hop.
            i, moves, turns, last, total, absolute, power = 0, 0, 0, 0.0, 0.0, 0.0, 0.0
            for v in range(1, len(x)):
                while x[i] < x[v] - dt:
                    i += 1
                if x[i] != x[v] - dt:
                    continue
                d = y[v] - y[i]
                if last * d < 0:
                    turns += 1
                if d != 0:
                    last = d
                moves += 1
                total += d
                absolute += abs(d)
                power += d * d
            denom = max(moves, 1)
            result[z, 4 + 4 * j] = absolute / denom
            result[z, 5 + 4 * j] = abs(total) / (absolute + 1.0e-4)
            result[z, 6 + 4 * j] = turns / denom
            result[z, 7 + 4 * j] = np.sqrt(power / denom)
    return result


def companions(c, root, owner, how):
    t = c.t
    i = np.flatnonzero((owner >= 0) & (owner != np.arange(len(t))))
    parent = owner[i]
    lo = np.maximum(t.start[i], t.start[parent])
    hi = np.minimum(t.end[i], t.end[parent])
    ratio = np.maximum(hi - lo, 0) / np.maximum(t.end[i] - t.start[i], t.end[parent] - t.start[parent])
    data = []
    for mask in (t.old[i], (~t.old[i]) & (how[i] == 1), (~t.old[i]) & (how[i] == 2)):
        v, j = i[mask], parent[mask]
        data.append(np.bincount(j, minlength=len(t))[root])
        for x in (t.conf[v], ratio[mask], np.log1p(t.score[v]), np.minimum(c.duration[v] / c.duration[j], 2)):
            value = np.zeros(len(t))
            np.maximum.at(value, j, x)
            data.append(value[root])
    return np.stack(data, 1)


def context(c, root, shifted=False):
    """A point process of independently detected neighbors. Presence is measured, never read from a label."""
    t = c.t
    use = np.zeros(len(t), bool)
    use[root] = True
    i, j, gap = pairs(c, use, t.member == 0, c.mid, shift=shifted)
    ix = np.full(len(t), -1, int)
    ix[root] = np.arange(len(root))
    strength = np.minimum(1, (np.maximum(t.conf[j], 0) / 2) ** 2)
    alike = similarity(c.x, i, j)
    cols = []
    for scale in (1, 10):
        kernel = np.exp(-gap / scale)
        for terms in (kernel, kernel * strength, kernel * alike, kernel * alike * strength):
            cols.append(np.log1p(np.bincount(ix[i], weights=terms, minlength=len(root))))
    return np.stack(cols, 1)


def measure(c, case):
    t = c.t
    own, how = view(c, case)
    roots = np.flatnonzero(own == np.arange(len(t)))
    y = dict(
        owner=own,
        root=roots,
        lead=np.c_[c.x[roots], t.view[roots] != 0, t.conf[roots]].astype(np.float32),
        family=np.c_[motion(roots, t.clock, t.freq, t.offset, t.hop), companions(c, roots, own, how)].astype(
            np.float32
        ),
        context=context(c, roots).astype(np.float32),
        shifted=context(c, roots, True).astype(np.float32),
    )
    assert all(np.isfinite(v).all() for v in y.values())
    return y


if __name__ == "__main__":
    for p in POOLS:
        c = Corpus(p)
        for case in TARGETS:
            d = measure(c, case)
            print(p, case, len(d["root"]), flush=True)
            arrays(ART / p / "acoustic" / (case + ".npz"), **d)
