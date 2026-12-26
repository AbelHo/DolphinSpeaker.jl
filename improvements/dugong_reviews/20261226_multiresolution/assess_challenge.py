"""Counterfactual clocks are read only after the detector proposals have been frozen."""

from collections import defaultdict
import argparse
import numpy as np
from scipy.stats import binomtest

from challenge import SAMPLES, BATCH, DEST, SOURCES
from lab import OUT, OLD, POOLS, VIEWS, SR, arrays, read, load, sha
from tracks import V, HOP, SHIFT, tsv

BUNDLES = {"short": ("short256", "short512"), "long": ("long64", "long192")}


def clocks(meta):
    """Archive the actual rendered frequency only at the union of possible grid times."""
    freqs = []
    offset = [0]
    for r in meta:
        f = load(SOURCES / f"{r['pair']:03}.npz", ["f"])["f"]
        values = f[(-r["begin"]) % 64 :: 64]
        freqs.append(values)
        offset.append(offset[-1] + len(values))
    arrays(OUT / "probe_truth.npz", freq=np.concatenate(freqs), offset=np.array(offset))


def events(z, name, view, p):
    d = {k.split("__")[1]: v for k, v in z.items() if k.startswith(f"{name}_{view}_{p}__")}
    grid = V.index(view)
    step = HOP[grid]
    result = defaultdict(list)
    for j, (a, b) in enumerate(zip(d["offset"], d["offset"][1:])):
        if b - a < 4 or np.diff(d["core"][j])[0] < 3:
            continue
        ts = d["frame"][a:b].astype(np.int64) * step + SHIFT[grid]
        freq = (d["bin"][a:b] + 12 * step / 256) * (SR / (4 * step))
        begin, end = ts[0] - step // 2, ts[-1] + step // 2
        for item in range(max(0, begin // SAMPLES), min(BATCH, (end - 1) // SAMPLES + 1)):
            shift = item * SAMPLES
            result[item].append((begin - shift, end - shift, ts - shift, freq, step))
    return result


def ratio(x, y, a, b):
    return max(0.0, min(y, b) - max(x, a)) / (max(y, b) - min(x, a))


def sweep(group, trial):
    a, b = trial["begin"], trial["end"]
    lo = trial["center"] - trial["span"] * 0.5 - 150
    hi = trial["center"] + trial["span"] * 0.5 + 150
    observations = []
    for left, right, t, f, step in group:
        if right <= a or left >= b:
            continue
        inside = (t >= a) & (t < b)
        if not inside.any():
            continue
        u = 2 * (t[inside] - a) / (b - a - 1) - 1
        y = u * 0.5 if trial["shape"] == "linear" else 0.5 - u * u
        gt = trial["center"] + trial["span"] * trial["direction"] * y
        correct = np.count_nonzero(abs(f[inside] - gt) <= 175)
        covered = min(1.0, correct * step / (b - a))
        margin = max(150.0, 0.08 * np.median(f))
        band = ratio(lo, hi, f.min() - margin, f.max() + margin)
        time = ratio(a, b, left, right)
        observations.append((covered, time if band >= 0.1 and covered >= 0.30 else 0.0))
    support = max([v[0] for v in observations], default=0.0)
    best = max([v[1] for v in observations], default=0.0)
    return (int(support >= 0.30), int(best >= 0.30), int(best >= 0.5))


def faded(group, trial, curve):
    a, b, c, d = map(trial.get, ["begin", "a", "b", "end"])
    left = []
    right = []
    whole = False
    for j, (u, v, x, f, hop) in enumerate(group):
        good = (x >= a) & (x < d)
        if not good.any():
            continue
        t = x[good]
        assert (t % 64 == 0).all()
        y = curve[t // 64 - (a + 63) // 64]
        match = abs(y - f[good]) <= 175
        before = (match & (t < b)).sum() * hop / (b - a) >= 0.30
        after = (match & (t >= c)).sum() * hop / (d - c) >= 0.30
        if before:
            left.append((j, v))
        if after:
            right.append((j, u))
        whole |= bool(before and after)
    errors = [abs((x + y - b - c) / 2) for j, x in left for k, y in right if j != k and x <= y + 0.032 * SR]
    return tuple(
        map(
            int,
            [
                bool(left or right),
                bool(left and right),
                whole,
                bool(errors),
                min(errors, default=np.inf) <= 0.06 * SR,
            ],
        )
    )


def peak_by_pass(answers, i):
    joined = {}
    for name, keys in BUNDLES.items():
        joined[name] = np.maximum(answers[keys[0]][i], answers[keys[1]][i])
    return {**{k: v[i] for k, v in answers.items()}, **joined}


def analyze(meta):
    true = load(OUT / "probe_truth.npz")
    short, parts = [], []
    freeze = read(OUT / "challenge.json")
    assert freeze["meta"] == sha(OLD / "injections/stimuli.json")
    for j in range(0, 400, BATCH):
        f = DEST / f"{j:03}.npz"
        receipt = read(f.with_suffix(".json"))
        assert sha(f) == receipt["output"] == freeze["files"][f.name]
        assert sha(f.with_suffix(".json")) == freeze["files"][f.with_suffix(".json").name]
        z = load(f)
        for p in POOLS:
            for name in ("sweeps", "bed"):
                runs = {}
                for view in VIEWS:
                    groups = events(z, name, view, p)
                    runs[view] = np.array(
                        [sweep(groups[trial["pair"] - j], trial) for trial in receipt["targets"]]
                    )
                for k, r in enumerate(receipt["targets"]):
                    for view, vals in peak_by_pass(runs, k).items():
                        short.append(
                            dict(
                                pool=p,
                                test=name,
                                view=view,
                                pair=r["pair"],
                                duration=r["duration_ms"],
                                shape=r["shape"],
                                level=r["level_db"],
                                rate=r["max_rate"],
                                hit=vals[0],
                                joint=vals[1],
                                strict=vals[2],
                            )
                        )
            for name in ("fade", "stop"):
                runs = {}
                for view in VIEWS:
                    groups = events(z, name, view, p)
                    trial = []
                    for i in range(j, j + BATCH):
                        a, b = true["offset"][i : i + 2]
                        trial.append(faded(groups[i - j], meta[i], true["freq"][a:b]))
                    runs[view] = np.asarray(trial)
                for i in range(BATCH):
                    for view, vals in peak_by_pass(runs, i).items():
                        parts.append(
                            dict(
                                pool=p,
                                test=name,
                                view=view,
                                pair=j + i,
                                bed=meta[j + i]["bed"],
                                **dict(zip(("either", "both", "bridge", "split", "located"), vals)),
                            )
                        )
    assert len(short) == 2400 * 2 * 6 * 2 and len(parts) == 400 * 2 * 6 * 2
    tsv(OUT / "sweep_trials.tsv.gz", short)
    tsv(OUT / "gap_trials.tsv.gz", parts)

    def group(rows, axes, metrics):
        chunks = defaultdict(list)
        for r in rows:
            for kind in axes:
                chunks[r["pool"], r["test"], r["view"], kind, r.get(kind, "all")].append(r)
        return [
            dict(
                pool=p,
                test=test,
                view=view,
                axis=axis,
                level=value,
                n=len(items),
                **{k: int(sum(x[k] for x in items)) for k in metrics},
            )
            for (p, test, view, axis, value), items in chunks.items()
        ]

    s = group(short, ["all", "duration", "level", "shape"], ["hit", "joint", "strict"])
    g = group(parts, ["all", "bed"], ["either", "both", "bridge", "split", "located"])
    tsv(OUT / "sweeps.tsv", s)
    tsv(OUT / "gaps.tsv", g)
    out = []
    for p in POOLS:
        for duration in (24, 48, 72, 96, 144, 192):
            for metric in ("hit", "joint", "strict"):
                vals = {
                    v: np.array(
                        [
                            d[metric]
                            for d in short
                            if d["pool"] == p
                            and d["test"] == "sweeps"
                            and d["view"] == v
                            and d["duration"] == duration
                        ]
                    )
                    for v in BUNDLES
                }
                delta = vals["short"] - vals["long"]
                assert len(delta) == 400
                plus = int((delta > 0).sum())
                minus = int((delta < 0).sum())
                out.append(
                    dict(
                        pool=p,
                        duration=duration,
                        metric=metric,
                        won=plus,
                        lost=minus,
                        mcnemar_p=binomtest(plus, plus + minus).pvalue if plus + minus else 1.0,
                    )
                )
    tsv(OUT / "paired_sweeps.tsv", out)
    print("Recounted", len(short), "sweep and", len(parts), "continuity outcomes")
    for r in s + g:
        if r["axis"] == "all" and r["view"] in BUNDLES:
            print(r)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--clocks", action="store_true")
    args = ap.parse_args()
    info = read(OLD / "injections/stimuli.json")
    if args.clocks:
        clocks(info)
    analyze(info)
