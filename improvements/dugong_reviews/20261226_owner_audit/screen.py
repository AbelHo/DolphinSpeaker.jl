"""Select review queues from frozen scores and acoustics only. See DESIGN.md."""

import numpy as np
from scipy.stats import rankdata

from shared import LAB, OUT, POOLS, inventory, load, read, save, sha


class Signals:
    def __init__(self, pool):
        self.pool = pool
        s = load(LAB / "rank" / pool / "predictions.npz", ["uid", "boxes", "rec", "type_p"])
        r = load(LAB / "routing" / pool / "predictions.npz", ["uid", "R_order", "R_28", "R_24"])
        assert np.array_equal(s["uid"], r["uid"])
        self.uid, self.boxes, self.rec = s["uid"], s["boxes"], s["rec"]
        self.trill = s["type_p"] > 0.5
        self.rank = np.argsort(r["R_order"]) + 1
        self.head, self.medium, self.broad = self.rank <= 1233, r["R_24"], r["R_28"]
        assert np.all(~self.head | self.medium) and np.all(~self.medium | self.broad)
        self.extra = self.broad & ~self.head
        tracks = LAB / "tracks" / f"{pool}.npz"
        assert sha(tracks) == read(LAB / "projection" / f"{pool}.json")["tracks"]
        a = load(tracks, ["eligible", "pid", "x"])
        assert np.array_equal(a["pid"][a["eligible"]], self.uid)
        self.x = a["x"][a["eligible"]]
        self.files = {k: np.flatnonzero(self.rec == k) for k in np.unique(self.rec)}


def iou(a, b):
    overlap = np.minimum(a[:, None, 1], b[:, 1]) - np.maximum(a[:, None, 0], b[:, 0])
    return np.maximum(0.0, overlap) / (
        np.maximum(a[:, None, 1], b[:, 1]) - np.minimum(a[:, None, 0], b[:, 0])
    )


def displace(boxes, meta, shift):
    if not shift:
        return boxes
    lo = meta["trim_seconds"]
    width = meta["seconds"] - lo
    t = boxes[:, :2].mean(axis=1)
    out = boxes.copy()
    out[:, :2] += (((t - lo + shift * width) % width + lo) - t)[:, None]
    return out


def support(left, right, shift=0.0):
    """Non-overlapping anchors, and time + band replication by a second detector."""
    nearest = np.full(len(left.uid), np.inf)
    replica = np.full(len(left.uid), np.inf)
    inv = inventory()
    for name, rows in left.files.items():
        i = rows[left.extra[rows]]
        if not len(i):
            continue
        a = left.boxes[i]
        head = rows[left.head[rows]]
        if len(head):
            b = displace(left.boxes[head], inv[name], shift)
            d = np.abs(a[:, :2].mean(1)[:, None] - b[:, :2].mean(1))
            d[iou(a, b) > 0] = np.inf
            nearest[i] = d.min(1)
        if name in right.files:
            j = right.files[name]
            b = displace(right.boxes[j], inv[name], shift)
            ok = (iou(a, b) >= 0.30) & (iou(a[:, 2:], b[:, 2:]) >= 0.10)
            replica[i] = np.where(ok, right.rank[j], np.inf).min(1)
    return nearest, replica


def signals(a, b):
    near, rep = support(a, b)
    fake, off = support(a, b, 0.37)
    return dict(
        score=a.rank,
        power=-a.x[:, 12],
        peak=-a.x[:, 11],
        contrast=a.x[:, 13] - a.x[:, 12],
        near=near,
        other=rep,
        near_shift=fake,
        other_shift=off,
    )


def orderings(raw, ids):
    # Smaller is better in each input. Equal ranks get equal influence.
    q = {k: rankdata(v[ids], method="average") for k, v in raw.items()}
    keys = list(q)
    q.update({f"score_{k}": q["score"] + q[k] for k in keys if k != "score"})
    q.update(
        single=q["score"] + q["power"] + q["near"],
        joint=q["score"] + q["power"] + q["near"] + q["other"],
        joint_shift=q["score"] + q["power"] + q["near_shift"] + q["other_shift"],
    )
    return {name: ids[np.lexsort((q["score"], v))] for name, v in q.items()}


def build(a, b):
    raw = signals(a, b)
    ids = np.flatnonzero(a.extra)
    order = orderings(raw, ids)
    keep = 4 * len(ids) // 5
    queues = dict(R1233=a.head, R24=a.medium, R28=a.broad)
    for method, ix in order.items():
        mask = a.head.copy()
        mask[ix[:keep]] = True
        assert (mask <= a.broad).all() and mask.sum() == 1233 + keep
        queues[method] = mask
    return queues, raw, order


def main():
    data = [Signals(p) for p in POOLS]
    record = {"sources": {}, "pools": {}, "design": sha(OUT.parent / "DESIGN.md")}
    for a, b in (data, data[::-1]):
        queues, raw, order = build(a, b)
        path = OUT / a.pool
        path.mkdir(exist_ok=True, parents=True)
        for title, arrays in dict(queues=queues, cues=raw, order=order).items():
            np.savez_compressed(path / f"{title}.npz", **arrays)
        record["pools"][a.pool] = dict(
            sha256=sha(path / "queues.npz"),
            cue_sha256=sha(path / "cues.npz"),
            order_sha256=sha(path / "order.npz"),
            sizes={k: int(v.sum()) for k, v in queues.items()},
        )
        for p in (
            LAB / "rank" / a.pool / "predictions.npz",
            LAB / "routing" / a.pool / "predictions.npz",
            LAB / "tracks" / f"{a.pool}.npz",
            LAB / "manifest.json",
        ):
            record["sources"][str(p.relative_to(LAB))] = sha(p)
        print(
            a.pool,
            len(queues),
            "queues. Broad, extra, reduced:",
            a.broad.sum(),
            a.extra.sum(),
            queues["score"].sum(),
        )
    save("selection.json", record)


if __name__ == "__main__":
    main()
