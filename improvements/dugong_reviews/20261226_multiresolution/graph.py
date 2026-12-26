"""Evaluation-only links from measured fragment intervals to the April reference boxes."""

from collections import defaultdict
import numpy as np

from lab import OUT, OLD, POOLS, SR, arrays, load, read, save, sha
from tracks import Tracks, FILES, NUM, read_table
from families import displacement

REF = read_table(OLD / "references.tsv")
assert len(REF) == 1074 and all(int(r["ref"]) == i for i, r in enumerate(REF))
KIND = np.array([r["type"] == "trill" for r in REF])
assert KIND.sum() == 240
FILE = np.array([NUM[r["recording"]] for r in REF])
DATE = np.array([int(r["day"]) for r in REF])
GROUP = np.array([r["group"] for r in REF])
FREQ = np.array([[float(r["low"]), float(r["high"])] for r in REF])
TIME = np.array([[int(r["start_sample"]), int(r["stop_sample"])] for r in REF], dtype=np.int64)
DURATION = np.diff(TIME)[:, 0] / SR
SOLO = np.array([bool(int(r["iso10"])) for r in REF])
FAINT = np.array([bool(int(r["faint"])) for r in REF])


def counts(use):
    return [int((use & ~KIND).sum()), int((use & KIND).sum())]


def scope(case):
    return case if case in ("old_shift", "shift") else "real"


def by_record(file):
    order = np.argsort(file, kind="stable")
    ticks = np.searchsorted(file[order], np.arange(len(FILES) + 1))
    return [order[i:j] for i, j in zip(ticks, ticks[1:])]


def make(t, z, case):
    delta = displacement(t, case)
    row = z["row"]
    eligible = np.ones(len(t), bool) if case == "real" else t.old | (delta != 0)
    # In the shifted case include all short rows, including any full-span row with no displacement.
    if case == "shift":
        eligible = t.old | ((t.view <= 2) & ~t.null)
    ix = np.flatnonzero(eligible[row])
    start = z["start"] + delta[row]
    stop = z["end"] + delta[row]
    by = by_record(t.file[row[ix]])
    references = by_record(FILE)
    parts = defaultdict(list)
    for f, rr in enumerate(references):
        if not len(rr):
            continue
        qs = ix[by[f]]
        for k in rr:
            left, right = TIME[k]
            low, high = FREQ[k]
            q = qs[(start[qs] < right) & (stop[qs] > left)]
            if not len(q):
                continue
            overlap = np.minimum(right, stop[q]) - np.maximum(left, start[q])
            span = np.maximum(right, stop[q]) - np.minimum(left, start[q])
            bwidth = np.minimum(high, z["high"][q]) - np.maximum(low, z["low"][q])
            brange = np.maximum(high, z["high"][q]) - np.minimum(low, z["low"][q])
            inside = (10 * overlap >= 3 * span) & (10 * bwidth >= brange)
            keep = q[inside]
            if not len(keep):
                continue
            measured = []
            for h in keep:
                line = row[h]
                sl = slice(z["first"][h], z["last"][h])
                x = t.clock[sl] + delta[line]
                y = t.freq[sl]
                valid = (x >= left) & (x < right) & (y >= low) & (y <= high)
                # Measure actual in-band observed frame support, not interpolation across skipped frames.
                hop = t.hop[line]
                center = x[valid]
                support = (np.minimum(center + hop // 2, right) - np.maximum(center - hop // 2, left)).sum()
                measured.append((len(center), support / (right - left)))
            obs, fraction = np.array(measured).T
            values = dict(
                ref=np.full(len(keep), k, np.int16),
                piece=keep.astype(np.int32),
                line=row[keep],
                start=start[keep].astype(np.int32),
                end=stop[keep].astype(np.int32),
                time_iou=overlap[inside] / span[inside],
                band_iou=bwidth[inside] / brange[inside],
                observed=obs.astype(np.int32),
                fraction=fraction,
            )
            for col, v in values.items():
                parts[col].append(v)
    return {k: np.concatenate(sets) for k, sets in parts.items()}


if __name__ == "__main__":
    logs = {}
    for p in POOLS:
        root = OUT / p
        t = Tracks(p)
        z = load(root / "pieces.npz")
        assert read(OUT / "pieces.json")[p]["digest"] == sha(root / "pieces.npz")
        for label in ("real", "shift", "old_shift"):
            path = root / f"edges_{label}.npz"
            d = make(t, z, label)
            arrays(path, **d)
            logs[p + "__" + label] = dict(n=len(d["ref"]), sha256=sha(path))
            print(p, label, len(d["ref"]), flush=True)
    save(OUT / "links.json", logs)
