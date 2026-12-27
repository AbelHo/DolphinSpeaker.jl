"""Transfer protected-queue and addition cutoffs without assuming any held quota."""

import numpy as np

from corpus import ART, OLD, BUDGET, POOLS, ROLES, Corpus, read, arrays, save
from select_rows import addition
from corroborate import signals

CASES = ("short512", "long")
METHODS = ("company", "sound", "density")


def protections(c, label):
    if label in ("peak", "R28"):
        return c.old_mask[label], c.old_mask[label + "_cal"]
    assert label in ("R24", "R10")
    t = c.t
    k = "R_" + label[1:]
    cut = read(OLD / "routing" / c.pool / "cuts.json")["cuts"]
    held, cal = np.zeros((2, len(t)), bool)
    held[t.lead] = c.routes[k]
    for h in ROLES:
        a, b = c.cal[h + "_S"], c.cal[h + "_C"]
        i = t.lead[c.cal[h + "_index"]]
        q = cut[h][k]
        cal[i] = np.where(c.routes[h + "_cal"], a >= q["local"], b >= q["context"])
        assert cal[i].sum() == q["cal_count"]
    assert np.all(held <= c.r28) and np.all(cal <= c.old_mask["R28_cal"])
    return held, cal


def plus_repeats(c):
    t = c.t
    root = c.owners["short512"].copy()
    long = c.owners["long"]
    attach = (~t.old) & (long >= 0) & t.old[long]
    assert np.all(root[attach] == -1)
    root[attach] = long[attach]
    return root


def run(p):
    c = Corpus(p)
    t = c.t
    dest = ART / p / "allocation"
    selected, receipts = {}, {}
    owners = {"plus": plus_repeats(c)}
    for view in CASES:
        owners[view] = c.owners[view]
        full = {tag: signals(c, owners[view], view, tag, include_anchors=True) for tag in ("held", "cal")}
        for label in ("R24", "peak", "R10"):
            keep, keep_cal = protections(c, label)
            for arm in METHODS if label == "R24" else METHODS[:1]:
                held = full["held"][arm]
                cal = full["cal"][arm]
                accepted, size, cuts, _ = addition(t, held, cal, keep, keep_cal)
                assert size.sum() == BUDGET
                key = view + "__" + arm + "_" + label
                selected[key + "__cut"], selected[key + "__size"] = accepted, size
                receipts[key] = cuts
                if view == "short512" and arm == "company":
                    key = "plus__" + arm + "_" + label
                    selected[key + "__cut"], selected[key + "__size"] = accepted, size
    arrays(dest / "selected.npz", **selected)
    arrays(dest / "owners.npz", **owners)
    save(dest / "cuts.json", receipts)


if __name__ == "__main__":
    for pool in POOLS:
        run(pool)
