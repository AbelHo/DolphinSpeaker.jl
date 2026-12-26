"""A feasibility bound on disjoint, multi-duration fragments of observed ridges. Diagnostic only."""

from collections import defaultdict
from itertools import chain
import numpy as np

from matches import References
from oracle import solve
from screen import Signals
from shared import HERE, LAB, OUT, POOLS, load, save, sha, write

LENGTHS = (12, 24, 48, 96, 192, 384)
METRICS = ("joint", "strict_joint", "typed_joint")


def spans(frames):
    """Return unique observed half-open frame-index spans without consulting the annotation clock."""
    m = len(frames)
    n = int(frames[-1] - frames[0] + 1)
    windows = {(0, m)}
    for k in LENGTHS:
        if k >= n:
            break
        starts = np.r_[np.arange(0, n - k, k // 4), n - k] + frames[0]
        left = np.searchsorted(frames, starts)
        right = np.searchsorted(frames, starts + k)
        windows.update((int(a), int(b)) for a, b in zip(left, right) if b - a >= k // 2)
    return sorted(windows)


def generate(a):
    z = load(
        LAB / "tracks" / f"{a.pool}.npz", ["eligible", "pid", "parent", "member", "offset", "frame", "freq"]
    )
    role = np.cumsum(z["eligible"]) - 1
    assert np.array_equal(a.uid, z["pid"][z["eligible"]])
    parts = []
    for line, j in enumerate(z["parent"]):
        if not z["eligible"][j]:
            continue
        owner = role[j]
        start, stop = z["offset"][line : line + 2]
        f = z["frame"][start:stop]
        pitch = z["freq"][start:stop].astype(float)
        for lo, hi in spans(f):
            values = pitch[lo:hi]
            margin = max(150.0, 0.08 * np.median(values))
            parts.append(
                (
                    owner,
                    z["member"][line],
                    int(f[lo]),
                    int(f[hi - 1]) + 1,
                    max(0.0, values.min() - margin),
                    values.max() + margin,
                )
            )
    v = np.asarray(parts)
    data = dict(
        parent=v[:, 0].astype(np.int32),
        member=v[:, 1].astype(np.int16),
        frames=v[:, 2:4].astype(np.int32),
        bands=v[:, 4:],
    )
    np.savez_compressed(OUT / a.pool / "fragments.npz", **data)
    return data


def collect(a, t, z):
    """Identify time and band compatible pairs for an oracle evaluation only."""
    cases = []
    j = z["parent"]
    coords = (z["frames"] * 256 - 128) / 48000.0
    low, high = z["bands"].T
    groups = defaultdict(list)
    for idx, r in enumerate(a.rec):
        groups[r].append(idx)
    names = set(t.rec)
    index = {f: np.flatnonzero(np.isin(j, ids)) for f, ids in groups.items() if f in names}
    for i, (left, right, bot, top) in enumerate(t.boxes):
        ids = index.get(t.rec[i])
        if ids is None:
            continue
        ids = ids[(coords[ids, 0] < right) & (coords[ids, 1] > left)]
        v = (np.minimum(right, coords[ids, 1]) - np.maximum(left, coords[ids, 0])) / (
            np.maximum(right, coords[ids, 1]) - np.minimum(left, coords[ids, 0])
        )
        w = (np.minimum(top, high[ids]) - np.maximum(bot, low[ids])) / (
            np.maximum(top, high[ids]) - np.minimum(bot, low[ids])
        )
        for position in np.flatnonzero((v >= 0.30) & (w >= 0.10)):
            k = ids[position]
            row = j[k]
            cases.append(
                (
                    int(row),
                    int(z["member"][k]),
                    int(z["frames"][k, 0]),
                    int(z["frames"][k, 1]),
                    i,
                    bool(v[position] >= 0.5),
                    bool(t.trill[i] == a.trill[row]),
                    int(k),
                )
            )
    return cases


def reachable(entries):
    """For each attainable subset store the earliest finishing schedule. A later finish is dominated."""
    best = {frozenset(): -np.inf}
    for a, b, i in sorted(entries):
        for seen, end in list(best.items()):
            if end <= a and i not in seen:
                include = seen | {i}
                if b < best.get(include, np.inf):
                    best[include] = b
    del best[frozenset()]
    return set(best)


def options(edges, ids, allow, metric):
    per = defaultdict(list)
    for j, k, a, b, i, tight, same, _id in edges:
        if (
            (not allow and k)
            or (metric == "strict_joint" and not tight)
            or (metric == "typed_joint" and not same)
        ):
            continue
        per[int(ids[j])].append((a, b, i))
    return {j: reachable(v) for j, v in per.items()}


def report(label, sets, mask, t, kind, metric):
    answer = solve(sets, mask, t)
    hits = set(chain.from_iterable(s for j, values in sets.items() if mask[j] for s in values))
    compatible = t.counts(np.isin(np.arange(len(t.refs)), list(hits)))
    return dict(
        pool=label[0],
        queue=label[1],
        lines=kind,
        metric=metric,
        parents=int(mask.sum()),
        any_chirp=compatible[0],
        any_trill=compatible[1],
        **answer,
    )


def main():
    rows = []
    sources = {}
    pair = load(OUT / "pairs.npz")
    shared = []
    signals = []
    for p in POOLS:
        a = Signals(p)
        t = References(a)

        z = generate(a)
        edges = collect(a, t, z)
        masks = dict(
            score_peak=load(OUT / p / "transfer.npz")["score_peak"],
            R28=a.broad,
            all=np.ones(len(a.uid), bool),
        )
        sources[p] = dict(
            digest=sha(OUT / p / "fragments.npz"),
            fragments=len(z["parent"]),
            leading=int((z["member"] == 0).sum()),
            joint_edges=len(edges),
        )
        signals.append(a)
        shared.append(edges)
        for kind in ("lead", "members"):
            for metric in METRICS:
                sets = options(edges, np.arange(len(a.uid)), kind == "members", metric)
                for queue, mask in masks.items():
                    rows.append(report((p, queue), sets, mask, t, kind, metric))
        print(p, sources[p], flush=True)
    a, b = signals
    # Only the R28 parents may contribute. The right side uses the left index if paired.
    group = np.where(pair["right"] >= 0, pair["right"], len(a.uid) + np.arange(len(b.uid)))
    joint_mask = np.r_[a.broad, b.broad & (pair["right"] < 0)]
    fused = []
    for edges, model, index in [(shared[0], a, np.arange(len(a.uid))), (shared[1], b, group)]:
        fused.extend((int(index[r[0]]), *r[1:]) for r in edges if model.broad[r[0]])
    assert joint_mask.sum() == 3880
    for kind in ("lead", "members"):
        for metric in METRICS:
            sets = options(fused, np.arange(len(joint_mask)), kind == "members", metric)
            rows.append(report(("paired", "R28"), sets, joint_mask, t, kind, metric))
    write("support.tsv", rows)
    save("support.json", dict(design=sha(HERE / "SUPPORT.md"), inputs=sources, metrics=rows))
    for r in rows:
        if r["metric"] == "joint":
            print(*[r[k] for k in ["pool", "queue", "lines", "chirp_max", "trill_max", "trill_if_751"]])


if __name__ == "__main__":
    main()
