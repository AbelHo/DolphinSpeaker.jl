"""Observed support in gaps between annotations. Diagnostic use of marks only."""

from collections import defaultdict
import numpy as np
from scipy.ndimage import gaussian_filter1d

from corpus import ART, SUM, OLD, OUT, POOLS, SR, Corpus, load, tsv, sha, read, arrays
from graph import REF, KIND, DATE, FILE, FREQ, TIME, FAINT, DURATION

STEP = 256


def carriers(c):
    """Identify the strongest lead per reference by measured time in band."""
    t = c.t
    owner = np.full(len(REF), -1, int)
    fraction = np.zeros(len(REF))
    for r in np.flatnonzero(KIND):
        a, b = TIME[r]
        f, g = FREQ[r]
        rows = t.rows[FILE[r]]
        keep = rows[c.r28[rows] & (t.start[rows] < b) & (t.end[rows] > a)]
        choices = []
        for j in keep:
            sl = t.slice(j)
            x = t.clock[sl].astype(float)
            y = t.freq[sl].astype(float)
            x = x[(x >= a) & (x < b) & (y >= f) & (y <= g)]
            w = (np.minimum(b, x + 128) - np.maximum(a, x - 128)).sum()
            if 2 * w >= b - a:
                choices.append((w / (b - a), -abs(np.log(c.duration[j] / DURATION[r])), -j))
        if choices:
            fraction[r], _, v = max(choices)
            owner[r] = -v
    return owner, fraction


class Projected:
    def __init__(self, c):
        self.c = c
        path = OLD / "projection" / (c.pool + ".npz")
        z = load(path)
        spec = read(path.with_suffix(".json"))
        assert sha(path) == spec["output"] and sha(OLD / "tracks" / (c.pool + ".npz")) == spec["tracks"]
        lookup = {name: k for k, name in enumerate(z["pid"])}
        self.lead = np.array([lookup[n] for n in c.old["uid"]])
        self.z = z
        self.members = defaultdict(list)
        root = c.owners["short512"]
        for j in np.flatnonzero((root >= 0) & c.r28[root]):
            self.members[root[j]].append(j)

    def samples(self, j):
        z = self.z
        t = self.c.t
        ix = self.lead[t.incumbent[j]]
        energy = z["energy"][slice(*z["offset"][ix : ix + 2])].astype(float)
        sl = t.slice(j)
        x = t.clock[sl].astype(np.int64)
        grid = np.arange(x[0], x[-1] + 1, STEP)
        pos = (x - grid[0]) // STEP
        assert len(grid) == len(energy)
        pitch = np.interp(grid, x, t.freq[sl])
        seen = np.zeros(len(grid), bool)
        seen[pos] = True
        odds = np.full(len(grid), -1.5)
        odds[pos] = t.odds[sl]
        alt = np.zeros((3, len(grid)), bool)
        for k in self.members[j]:
            if k == j:
                continue
            s = t.slice(k)
            at = (t.clock[s].astype(np.int64) - grid[0] + STEP // 2) // STEP
            ok = (at >= 0) & (at < len(grid))
            at = at[ok]
            err = np.abs(np.log2(t.freq[s][ok] / pitch[at]))
            if t.old[k]:
                alt[2, at] = True
            else:
                alt[0, at[err < 0.08]] = True
                alt[1, at[err >= 0.08]] = True
        return grid, pitch, seen, odds, alt, energy


def cues(j, proj):
    grid, f, seen, odds, alt, energy = proj.samples(j)
    snr, level, purity, phase = energy.T
    # Descriptors only. Avoid comparing a vector of frequency-dependent quantities across unrelated calls.
    smooth = gaussian_filter1d(np.log2(f), 0.012 * SR / STEP)
    rate = np.gradient(smooth) * SR / STEP
    curve = np.abs(np.gradient(rate) * SR / STEP)
    h = 4
    trip = np.cos(phase[2 * h :] + phase[: -2 * h] - 2 * phase[h:-h])
    assert len(trip) > 0
    return grid, dict(
        seen=seen,
        short=alt[0],
        other=alt[1] | alt[2],
        hidden=~(seen | alt[0]),
        snr=snr,
        level=level,
        purity=purity,
        odds=odds,
        phase=np.pad(trip, h, mode="edge"),
        speed=abs(rate),
        bend=curve,
        turn=(np.diff(np.sign(rate), prepend=0) != 0),
        voice=(seen & (snr > 6)),
        strong=(seen & (snr > 10)),
        both=(seen & alt[0] & (snr > 6)),
    )


def width_stat(v, n):
    a = np.r_[0.0, np.cumsum(v, dtype=float)]
    return (a[n:] - a[:-n]) / n


def analyze_gap(proj, j, i, k):
    grid, values = cues(j, proj)
    left, right = TIME[i, 1], TIME[k, 0]
    n = (right - left) / SR
    mid = (left + right) * 0.5
    a, b = np.searchsorted(grid, [left, right])
    near_pairs = np.diff(TIME[[i, k]].mean(1))[0] / SR
    stats = dict(
        gap_s=n,
        spacing_s=near_pairs,
        carrier_s=proj.c.duration[j],
        centers=max(0, b - a),
        day=DATE[i],
        file=FILE[i],
        main=j,
        left=i,
        right=k,
        left_s=DURATION[i],
        right_s=DURATION[k],
        faint=int(FAINT[i] or FAINT[k]),
    )
    between = (grid >= left) & (grid < right)
    if between.any():
        for name, y in values.items():
            stats[name + "_gap"] = np.mean(y[between])
        stats["no_centers"] = int(not np.any(values["seen"][between]))
        stats["lead_break"] = longest_silence(values["seen"][between])
        stats["combined_break"] = longest_silence((values["seen"] | values["short"])[between])
    else:
        for name in values:
            stats[name + "_gap"] = np.nan
        stats.update(no_centers=-1, lead_break=np.nan, combined_break=np.nan)
    # Equal-width center of gap vs centers of both flanking marks, using up to 64 ms.
    loc = np.array([TIME[i].mean(), mid, TIME[k].mean()])
    size = min(b - a, 12)
    for r, spot in zip((i, k), loc[[0, 2]]):
        size = min(size, int(np.sum((grid >= TIME[r, 0]) & (grid < TIME[r, 1]))))
    stats["width"] = size
    for name, y in values.items():
        win = size
        if win > 0:
            starts = np.clip(
                np.searchsorted(grid, loc - (win - 1) * STEP * 0.5 - STEP * 0.5), 0, len(grid) - win
            )
            scores = width_stat(y, win)
            left_score, gap_score, right_score = scores[starts]
            stats[name + "_middle"] = gap_score
            stats[name + "_flanks"] = 0.5 * (left_score + right_score)
            stats[name + "_rank"] = np.mean(scores < gap_score) + 0.5 * np.mean(scores == gap_score)
        else:
            for s in ("middle", "flanks", "rank"):
                stats[name + "_" + s] = np.nan
    return stats


def longest_silence(x):
    return ((np.diff(np.r_[-1, np.flatnonzero(x), len(x)]) - 1).max() * STEP) / SR


def run(p):
    c = Corpus(p, with_physical=False)
    owner, frac = carriers(c)
    pr = Projected(c)
    hit = load(OUT / p / "concrete.npz", ["old__R28__joint"])["old__R28__joint"] >= 0
    include = owner >= 0
    repeat = np.zeros(len(owner), int)
    pairs = []
    for j in np.unique(owner[include]):
        rows = np.flatnonzero(owner == j)
        repeat[rows] = len(rows)
        if len(rows) > 1:
            ordered = rows[np.argsort(TIME[rows, 0])]
            pairs.extend(analyze_gap(pr, j, i, k) for i, k in zip(ordered[:-1], ordered[1:]))
    arr = {k: np.asarray([v[k] for v in pairs]) for k in pairs[0]}
    gap = arr["gap_s"]
    above = arr["width"] >= 4
    long = gap >= 0.064
    result = dict(
        pool=p,
        trills=int(KIND.sum()),
        enough=int(include.sum()),
        parents=len(np.unique(owner[include])),
        shared_parents=len(np.unique(owner[repeat > 1])),
        shared_marks=int((repeat > 1).sum()),
        shared_unmatched=int(((repeat > 1) & ~hit).sum()),
        single_unmatched=int(((repeat == 1) & ~hit).sum()),
        no_lead_unmatched=int((KIND & ~include & ~hit).sum()),
        pairs=len(gap),
        files=len(np.unique(arr["file"])),
        days=len(np.unique(arr["day"])),
        overlap_touch=int((gap <= 0).sum()),
        usable=above.sum(),
        at_least_64=long.sum(),
        gap_ms=round(float(np.median(gap) * 1000), 1),
    )
    for name, mask in [("usable", above), ("wide", long)]:

        def count(k):
            return int(np.count_nonzero(k & mask))

        result.update(
            {
                name + "_no_centers": count(arr["no_centers"] == 1),
                name + "_seen_half": count(arr["seen_gap"] >= 0.5),
                name + "_both_half": count(arr["both_gap"] >= 0.5),
                name + "_no_32ms_hole": count(arr["combined_break"] < 0.032),
                name + "_strong_half": count(arr["strong_gap"] >= 0.5),
            }
        )
    tsv(ART / p / "gaps.tsv", pairs)
    arrays(ART / p / "trills.npz", carrier=owner, fraction=frac, n=repeat)
    table = []
    for name in [v.split("_")[0] for v in arr if v.endswith("_rank")]:
        x = arr[name + "_middle"][above]
        y = arr[name + "_flanks"][above]
        z = arr[name + "_rank"][above]
        table.append(
            dict(
                pool=p,
                measure=name,
                n=len(z),
                median_gap=round(np.median(x), 4),
                median_flanks=round(np.median(y), 4),
                median_delta=round(np.median(x - y), 4),
                gap_lower=(x < y).sum(),
                tie=(x == y).sum(),
                median_percentile=round(100 * np.median(z), 1),
                bottom_quarter=(z < 0.25).sum(),
                top_quarter=(z > 0.75).sum(),
            )
        )
    print(result, flush=True)
    return result, table


if __name__ == "__main__":
    x, y = zip(*(run(p) for p in POOLS))
    tsv(SUM / "gaps.tsv", list(x))
    tsv(SUM / "boundary_cues.tsv", [r for rows in y for r in rows])
