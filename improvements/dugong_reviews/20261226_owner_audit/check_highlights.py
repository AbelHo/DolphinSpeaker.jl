"""Rematch new and previous intervals at fixed listening parents. No automatic coverage credit."""

import numpy as np
from scipy.optimize import linear_sum_assignment

from highlights import OLD, MODES, geometry
from matches import References
import visibility
from screen import Signals, iou
from shared import OUT, POOLS, load, read, save, sha, write


def times(a, t, parents, boxes):
    per = []
    recording = a.rec[parents]
    for f in np.unique(t.rec):
        ids = np.flatnonzero(t.rec == f)
        q = np.flatnonzero(recording == f)
        q = q[np.argsort(boxes[q, 0], kind="stable")]
        v = iou(t.boxes[ids], boxes[q])
        b = iou(t.boxes[ids, 2:], boxes[q, 2:])
        relevant = (v >= 0.3).any(0)
        q = q[relevant]
        v, b = v[:, relevant], b[:, relevant]
        per.append((ids, q, v, b, a.trill[parents[q]]))
    return per


def evaluate(t, parts, owner, boxes, keep):
    m = keep[owner]
    matches = {k: np.full(len(t.refs), -1, dtype=int) for k in ("matched", "joint", "typed", "time50")}
    children = int(m.sum())
    duplicates = 0
    for ids, q, ov, band, types in parts:
        z = m[q]
        if not z.any():
            continue
        v = ov[:, z]
        good = v >= 0.3
        for name, test in [
            ("matched", good),
            ("joint", good & (band[:, z] >= 0.10)),
            ("typed", good & (t.trill[ids, None] == types[z])),
            ("time50", v >= 0.5),
        ]:
            utility = np.where(test, len(ids) + 1.0 + v, 0.0)
            ix, jx = linear_sum_assignment(utility, maximize=True)
            use = test[ix, jx]
            matches[name][ids[ix[use]]] = q[z][jx[use]]
            if name == "matched":
                duplicates += int(good.any(0).sum() - use.sum())
    bits = {k: s >= 0 for k, s in matches.items()}
    return dict(
        parents=int(keep.sum()),
        intervals=children,
        duplicates=duplicates,
        duration=np.diff(boxes[m, :2]).sum(),
        **{k: t.counts(v) for k, v in bits.items()},
    ), matches


def compare(pool, series, modes):
    a = Signals(pool)
    t = References(a)
    root = OUT / pool
    assert sha(root / f"{series}.npz") == read(OUT / f"{series}.json")[pool]["digest"]
    masks = load(root / "queues.npz", ["R28", "score_other", "peak", "score_peak"])
    masks["all"] = np.ones(len(a.uid), bool)
    ref = {k: t.compute(m) for k, m in masks.items()}
    scores = {k: {} for k in masks}
    hits = {}
    for method in modes:
        ids, _, boxes = geometry(a, method)
        assert np.all(np.diff(boxes[:, :2], axis=1) > 0)
        parts = times(a, t, ids, boxes)
        for name, mask in masks.items():
            q, assn = evaluate(t, parts, ids, boxes, mask)
            scores[name][method] = q
            for metric, ix in assn.items():
                hits[name + "__" + method + "__" + metric] = ix
                if method == "grown":
                    assert np.array_equal(ref[name][metric], ix >= 0)
                else:
                    gained = (ix >= 0) & ~ref[name][metric]
                    lost = (ix < 0) & ref[name][metric]
                    q["delta_" + metric] = dict(
                        gained=t.counts(gained),
                        lost=t.counts(lost),
                        already_found=t.counts(gained & ref[name]["found"]),
                    )
    save(f"{pool}/{series}.json", scores)
    dest = "highlight_matches.npz" if series == "highlights" else "visibility_matches.npz"
    np.savez_compressed(root / dest, **hits)
    rows = []
    for queue, methods in scores.items():
        for method, q in methods.items():
            entry = dict(
                pool=pool,
                queue=queue,
                rule=method,
                parents=q["parents"],
                intervals=q["intervals"],
                duplicates=q["duplicates"],
                duration_s=round(q["duration"], 3),
                **{
                    k + "_" + kind: count
                    for k in ("matched", "time50", "joint", "typed")
                    for kind, count in zip(("chirp", "trill"), q[k])
                },
            )
            if queue in ("R28", "all") and method not in ("uniform_multi", "mirror_multi"):
                print(
                    pool,
                    queue,
                    method,
                    q["intervals"],
                    q["matched"],
                    q["time50"],
                    q["joint"],
                    q["duplicates"],
                )
            rows.append(entry)
    return rows


if __name__ == "__main__":
    for series, modes in [("highlights", OLD + MODES), ("visibility", ("grown",) + visibility.MODES)]:
        write(series + ".tsv", [r for p in POOLS for r in compare(p, series, modes)])
