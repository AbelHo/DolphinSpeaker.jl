"""Label-free interval emission for old and paired review queues."""

from functools import lru_cache
import numpy as np
import soundfile as sf

from corpus import ART, OLD, SUM, POOLS, BUDGET, FIRST, LENS, FILES, SR, Corpus, load, arrays, read, sha, save
from lab import audio_root
from pair_ears import Together, strength
from persistent import POLICIES, measurements, proposals, spans

QUEUES = ("switch28", "pair24", "pair28", "capped24", "capped28")


def basic(t, j):
    sl = t.slice(j)
    step = t.hop[j]
    time = t.clock[sl]
    x = np.arange(time[0], time[-1] + 1, step)
    pos = (time - time[0]) // step
    y = np.interp(x, time, t.freq[sl])
    odds = np.full(len(x), -1.5)
    odds[pos] = t.odds[sl]
    seen = np.zeros(len(x), bool)
    seen[pos] = True
    return x, y, odds, seen


def slow_ones(p):
    t = Corpus(p, with_physical=False).t
    other = POOLS[1 - POOLS.index(p)]
    mask = np.zeros(len(t), bool)
    for q in (p, other):
        reps = load(
            ART / q / "paired" / "representatives.npz", ["aligned__sum__cut24", "aligned__sum__cut28"]
        )
        for row in reps.values():
            mask |= row[: len(t)] if p == q else row[-len(t) :]
    return t, mask & ((t.end - t.start) >= 0.23 * SR)


def acquire(p):
    """Only new long 512 roots require a new projection. Audit a subset of archived projections."""
    t, slow = slow_ones(p)
    waves = audio_root()
    proj = Projection(p)
    result = {}
    check = np.flatnonzero(slow & t.old)[::50]
    need = slow & ~t.old
    need[check] = True
    for f, rows in enumerate(t.rows):
        ix = rows[need[rows]]
        if not len(ix):
            continue
        with sf.SoundFile(waves / FILES[f]) as stream:
            assert stream.samplerate == SR and stream.channels == 1 and stream.frames == LENS[f]
            for j in ix:
                x, y, odds, seen = basic(t, j)
                start = int(x[0]) - 512
                stop = int(x[-1]) + 512
                lo, hi = max(start, 0), min(stop, stream.frames)
                stream.seek(lo)
                v = np.pad(stream.read(hi - lo, dtype="float32"), (lo - start, stop - hi))
                snr, level = measurements(v, y, t.hop[j] / SR, seen)
                pair = np.stack([snr, level], 1)
                if t.old[j]:
                    archived = proj.get(t, j)
                    np.testing.assert_allclose(archived, pair, atol=3.0e-5, rtol=1e-6)
                else:
                    result[str(j)] = pair
    arrays(ART / p / "short_energy.npz", **result)
    return dict(short=len(result), archival_checks=len(check))


class Projection:
    def __init__(self, p):
        path = OLD / "projection" / (p + ".npz")
        meta = read(path.with_suffix(".json"))
        assert sha(path) == meta["output"] and sha(OLD / "tracks" / (p + ".npz")) == meta["tracks"]
        self.z = load(path)
        self.uid = load(OLD / "rank" / p / "predictions.npz", ["uid"])["uid"]
        lookup = {name: int(i) for i, name in enumerate(self.z["pid"])}
        self.index = np.array([lookup[key] for key in self.uid])

    def get(self, t, j):
        k = self.index[t.incumbent[j]]
        return self.z["energy"][slice(*self.z["offset"][k : k + 2]), :2]


def source(c):
    """Return each candidate's own observation, whether or not a label exists."""
    p = c.pool
    t = c.t
    z = load(ART / p / "short_energy.npz")
    proj = Projection(p)

    @lru_cache(maxsize=None)
    def intervals(j):
        time, y, odds, seen = basic(t, j)
        dt = t.hop[j] / SR
        if len(time) * dt < 0.23:
            active, cuts, valley = [], [], []
        else:
            v = proj.get(t, j) if t.old[j] else z[str(j)]
            assert len(time) == len(v)
            active, cuts, valley = proposals(v[:, 0].astype(float), v[:, 1].astype(float), odds, dt)
        return len(time), dt, active, cuts, valley

    return intervals


def box(t, j, a, b, policy, split):
    step = t.hop[j]
    f = t.file[j]
    sl = t.slice(j)
    x = t.clock[sl]
    time0 = int(x[0])
    n = (int(x[-1]) - time0) // step + 1
    limit = t.start[j]
    u, v = np.searchsorted(x, [time0 + a * step, time0 + b * step])
    if v <= u:  # No new detections made of interpolated samples.
        return None
    pitch = t.freq[sl][u:v].astype(float)
    margin = max(150.0, 0.08 * float(np.median(pitch)))
    lo, hi = max(0.0, pitch.min() - margin), min(SR / 2, pitch.max() + margin)
    start = limit + a * step
    end = limit + b * step
    if policy != "whole":
        extra = max(round(0.016 * SR), (round(0.064 * SR) - (end - start)) // 2)
        if a == 0:
            start -= extra
        if b == n:
            end += extra
    return [j, max(FIRST[f], start), min(LENS[f], end), lo, hi, a, b]


def boxes(t, selected, proposer, policy, cap=None):
    choices = {}
    per = []
    for j in selected:
        n, dt, active, cuts, trough = proposer(j)
        edges = trough if policy.startswith("trough") else cuts
        if policy not in ("whole", "pad", "islands"):
            per.extend((float(score), int(j), int(point)) for point, score in edges)
        choices[j] = []
    per.sort(key=lambda item: (-item[0], item[1], item[2]))
    if cap is not None:
        assert len(selected) <= cap
        per = per[: cap - len(selected)]
    for _, j, at in per:
        choices[j].append(at)
    out = []
    for j in selected:
        n, dt, active, _, _ = proposer(j)
        parts = spans(n, dt, policy, active, choices[j])
        result = [box(t, j, int(a), int(b), policy, len(parts) > 1) for a, b in parts]
        result = [v for v in result if v is not None]
        assert result and all(v[1] < v[2] and v[3] < v[4] for v in result)
        assert all(left[2] <= right[1] for left, right in zip(result, result[1:]))
        out.extend(result)
    assert cap is None or len(out) <= cap
    return np.array(out, dtype=np.float64)


def pair_prefix(c, d):
    t = Together(c.t, d.t)
    data = load(ART / c.pool / "paired" / "pairs.npz", ["aligned_pair", "sum_rate", "sum_score"])
    rate = data["sum_rate"]
    mask = np.flatnonzero(np.isfinite(rate))
    idx = np.lexsort((mask, -data["sum_score"][0, mask], rate[mask]))
    primary = np.flatnonzero(c.first)
    root = np.r_[primary, mask[idx]]
    assert len(np.unique(root)) == len(root)
    rep = root.copy()
    opponent = data["aligned_pair"][root]
    weights = np.r_[strength(c)[0], strength(d)[0]]
    replace = (opponent >= 0) & (weights[opponent] > weights[root]) & (np.arange(len(rep)) >= len(primary))
    rep[replace] = opponent[replace]
    obs = load(ART / c.pool / "paired" / "representatives.npz", ["aligned__sum__size28"])[
        "aligned__sum__size28"
    ]
    assert np.array_equal(np.sort(rep[:BUDGET]), np.flatnonzero(obs))
    return t, root, rep


def generate(c, d, a, b):
    path = ART / c.pool / "regions"
    t, root, rep = pair_prefix(c, d)
    masks = load(
        ART / c.pool / "paired" / "representatives.npz", ["aligned__sum__cut24", "aligned__sum__cut28"]
    )

    def prop(j):
        return a(j) if j < t.split else b(j - t.split)

    result = {}
    for name in QUEUES:
        sel = np.flatnonzero(c.r28 if name == "switch28" else masks["aligned__sum__cut" + name[-2:]])
        budget = BUDGET if name.startswith("capped") else None
        for policy in POLICIES:
            if budget is not None and policy in ("islands", "pad", "whole"):
                continue
            result[name + "__" + policy] = boxes(t, sel, prop, policy, budget)
        for left, right in (("partition", "uniform"), ("trough", "trough_equal"), ("partition", "mirror")):
            assert np.array_equal(result[name + "__" + left][:, 0], result[name + "__" + right][:, 0])
    sizes = np.unique([len(m) for m in result.values()])
    for n in sizes:
        # The equal-row reference uses the same fused order for every event policy.
        idx = np.sort(rep[:n])
        result["equal__" + str(n)] = np.array(
            [box(t, j, 0, len(basic(t, j)[0]), "whole", False) for j in idx]
        )
    arrays(path / "outputs.npz", **result)
    arrays(path / "order.npz", roots=root, representative=rep)
    print(
        c.pool,
        "row counts",
        {k: len(v) for k, v in result.items() if k.startswith(("pair24", "pair28", "capped28"))},
        flush=True,
    )


if __name__ == "__main__":
    import sys

    if "--audio" in sys.argv:
        save(SUM / "projection_checks.json", {p: acquire(p) for p in POOLS})
    main, other = (Corpus(p, with_physical=False) for p in POOLS)
    x, y = source(main), source(other)
    generate(main, other, x, y)
    generate(other, main, y, x)
