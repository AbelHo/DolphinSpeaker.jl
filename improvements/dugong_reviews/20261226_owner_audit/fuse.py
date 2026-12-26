"""One vote per paired contour, plus strong single-detector exceptions. No reviewer or reference access."""

import numpy as np
from scipy.optimize import linear_sum_assignment

from screen import Signals, displace, iou
from shared import LAB, OUT, POOLS, inventory, load, save, sha, write


def pair(a, b, shift=0.0):
    x = np.full(len(a.uid), -1, int)
    y = np.full(len(b.uid), -1, int)
    inv = inventory()
    for f, rows in a.files.items():
        if f not in b.files:
            continue
        i = rows[a.broad[rows]]
        rows = b.files[f]
        j = rows[b.broad[rows]]
        u, v = a.boxes[i], displace(b.boxes[j], inv[f], shift)
        time, band = iou(u, v), iou(u[:, 2:], v[:, 2:])
        ok = (time >= 0.3) & (band >= 0.1)
        r, c = linear_sum_assignment(np.where(ok, len(i) + 1 + np.sqrt(time * band), 0), maximize=True)
        use = ok[r, c]
        left, right = i[r[use]], j[c[use]]
        x[left] = right
        y[right] = left
    assert np.array_equal(y[x[x >= 0]], np.where(x >= 0)[0])
    return x, y


def prepare(a, b):
    sides = (a, b)
    data = [load(LAB / "routing" / s.pool / "predictions.npz", ["R", "R_10"]) for s in sides]
    strong = [q["R_10"] for q in data]
    masks = {}
    detail = {}
    for tag, offset in [("real", 0.0), ("shift", 0.37)]:
        x, y = pair(a, b, offset)
        ix = np.flatnonzero(x >= 0)
        j = x[ix]
        lower = data[0]["R"][ix, 0] <= data[1]["R"][j, 0]
        paired = [x >= 0, y >= 0]
        reps = [m.copy() for m in paired]
        reps[0][ix[~lower]] = False
        reps[1][j[lower]] = False

        def add(name, matched, slots):
            parts = [z | (~m & u) for z, m, u in zip(matched, paired, slots)]
            assert all((v <= s.broad).all() for v, s in zip(parts, sides))
            assert np.all(parts[0][ix] ^ parts[1][j])
            masks[name] = np.r_[tuple(parts)]

        if tag == "real":
            add("fused", reps, strong)
            add("prefer_main", [paired[0], np.zeros_like(paired[1])], strong)
            add("prefer_repeat", [np.zeros_like(paired[0]), paired[1]], strong)
            add("pairs_only", reps, [np.zeros_like(v) for v in paired])
            add("all_singles", reps, [s.broad for s in sides])
            add("pooled_head", reps, [s.head for s in sides])
            detail.update(left=x, right=y)
        else:
            add("shifted", reps, strong)
            detail.update(shift_left=x, shift_right=y)
    n = masks["fused"].sum()
    for side, s in enumerate(sides):
        choices = np.flatnonzero(s.broad)
        chosen = choices[np.argsort(s.rank[choices])[:n]]
        keep = np.zeros(len(s.uid), bool)
        keep[chosen] = True
        masks["cost_" + s.pool] = (
            np.r_[keep, np.zeros(len(b.uid), bool)]
            if side == 0
            else np.r_[np.zeros(len(a.uid), bool), keep]
        )
    return masks, detail


if __name__ == "__main__":
    a, b = [Signals(p) for p in POOLS]
    masks, pairs = prepare(a, b)
    np.savez_compressed(OUT / "pairs.npz", **pairs)
    np.savez_compressed(OUT / "fusion.npz", **masks)
    ids = np.r_[a.uid, b.uid]
    rows = []
    for j in np.flatnonzero(masks["fused"]):
        if j < len(a.uid):
            other = pairs["left"][j]
            uid = b.uid[other] if other >= 0 else "-"
        else:
            other = pairs["right"][j - len(a.uid)]
            uid = a.uid[other] if other >= 0 else "-"
        rows.append(dict(uid=ids[j], counterpart=uid, reason="pair" if other >= 0 else "R10"))
    write("fused.tsv", rows)
    save(
        "paired.json",
        dict(
            design=sha(OUT.parent / "FUSION.md"),
            masks=sha(OUT / "fusion.npz"),
            pairs=sha(OUT / "pairs.npz"),
            exact_pairs=(pairs["left"] >= 0).sum(),
            displaced_pairs=(pairs["shift_left"] >= 0).sum(),
            n={k: v.sum() for k, v in masks.items()},
        ),
    )
    print({k: int(v.sum()) for k, v in masks.items()})
