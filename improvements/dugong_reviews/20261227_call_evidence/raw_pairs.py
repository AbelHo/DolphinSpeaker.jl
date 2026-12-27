"""Construct local matched tests for all eligible inter-mark gaps. Raw audio never leaves memory."""

from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import soundfile as sf

from corpus import ART, OLD, FILES, SR, FIRST, LENS, load, read, arrays
from lab import audio_root
from graph import FILE, KIND, TIME, FREQ
from interior import GUARD, METRICS, signs, spectrum, evaluate, score

NATURAL = ("gap", "left", "right", "scramble", "other_band", "background")
PROBES = ("fade", "stop", "hole", "inversion", "scramble", "bed")
FOCI = ("full", "matched", "center")
SYNTHETIC = OLD.parent / "artifacts" / "injections" / "stimuli"


def pairs():
    for f in np.unique(FILE[KIND]):
        ix = np.flatnonzero(KIND & (FILE == f))
        ix = ix[np.argsort(TIME[ix, 0], kind="stable")]
        for i, j in zip(ix[:-1], ix[1:]):
            gap = TIME[j, 0] - TIME[i, 1]
            if 0.064 * SR <= gap <= 0.50 * SR and np.min(FREQ[[i, j], 1]) > np.max(FREQ[[i, j], 0]):
                yield int(i), int(j)


def starts(n, rng, lo, hi, center):
    # A grid of non-overlapping windows at 0.6 s spacing, leaving +/- 5 s around the tested pair.
    span = int(0.6 * SR)
    margin = 5 * SR
    candidates = np.arange(lo, hi - n + 1, span)
    candidates = candidates[(candidates + n <= center - margin) | (candidates >= center + margin)]
    assert len(candidates) >= 99 and span >= n
    return np.sort(rng.choice(candidates, 99, replace=False))


def natural(root, pair):
    i, j = pair
    f = int(FILE[i])
    assert f == FILE[j]
    mid = (TIME[i, 1] + TIME[j, 0]) // 2
    gap = TIME[j, 0] - TIME[i, 1]
    n = gap - 2 * GUARD
    size = min(n, np.min(np.diff(TIME[[i, j]], axis=1)) - 2 * GUARD)
    hz = 250 * round(FREQ[[i, j]].mean() / 250)
    lo = max(mid - 55 * SR, FIRST[f])
    hi = min(mid + 55 * SR, LENS[f])
    with sf.SoundFile(root / FILES[f]) as handle:
        assert handle.frames == LENS[f] and handle.samplerate == SR and handle.channels == 1
        handle.seek(int(lo))
        y = handle.read(int(hi - lo), dtype="float32")
    assert len(y) == hi - lo

    def get(a, b):
        assert lo <= a < b <= hi
        return y[a - lo : b - lo]

    output = []
    source = []
    checksum = sha256()
    for name, width in zip(FOCI, (n, size, max(512, size // 2))):
        # The full arm compares only the gap to controls. No spilling out of a shorter flanking mark.
        a = TIME[i, 1] + GUARD + (n - width) // 2
        assert a >= TIME[i, 1] + GUARD and a + width <= TIME[j, 0] - GUARD
        rng = np.random.default_rng([20261227, i, j])
        random = starts(width, rng, lo, hi, mid)
        anchors = [a, *random]
        if name != "full":
            for k in (i, j):
                start = TIME[k, 0] + (TIME[k, 1] - TIME[k, 0] - width) // 2
                assert TIME[k, 0] + GUARD <= start and start + width <= TIME[k, 1] - GUARD
                anchors.append(start)
        x = np.stack([get(k, k + width) for k in anchors])
        checksum.update(x.tobytes())
        pcm = np.vstack([x, signs(x[:100], rng)])
        power = spectrum(pcm)
        v = evaluate(power, hz)
        alt = evaluate(power[:100], hz + 2500)
        values = np.full((len(NATURAL), 100, len(METRICS)), np.nan)
        values[0] = v[:100]
        if name != "full":
            values[1, :] = values[2, :] = v[:100]
            values[1, 0] = v[100]
            values[2, 0] = v[101]
        values[3] = v[-100:]
        values[4] = alt
        values[5] = v[np.r_[1, 0, 2:100]]
        output.append(values)
        source.append(np.r_[a, width, random])
    return dict(
        ids=np.array([f, i, j, mid, gap, n, size, hz]),
        case=np.array(output),
        locations=np.array(source),
        hash=checksum.hexdigest(),
    )


def synthetic(meta):
    no = int(meta["pair"])
    z = load(SYNTHETIC / f"{no:03}.npz")
    assert sha256(z["x"].tobytes()).hexdigest() == meta["bed_sha256"]
    assert sha256(z["signal"].tobytes()).hexdigest() == meta["target_sha256"]
    i, j = meta["a"], meta["b"]
    a, b = i + GUARD, j - GUARD
    n = b - a
    bed = z["x"][a:b].astype(float)
    del z["x"]
    start = a - meta["begin"]
    fade, stop = z["signal"][:, start : start + n].astype(float) * meta["gain"]
    assert not np.any(stop)
    hole = fade.copy()
    hole[n // 4 : n - n // 4] = 0.0
    inversion = fade.copy()
    inversion[n // 2 :] *= -1
    assert np.array_equal(np.abs(fade), np.abs(inversion))
    rng = np.random.default_rng([260427, no])
    x = np.stack([bed + fade, bed + stop, bed + hole, bed + inversion, signs(bed + fade, rng), bed])
    assert np.array_equal(x[1], x[-1])
    hz = 250 * round(meta["carrier"] / 250)
    center = x[:, (n - n // 2) // 2 : (n - n // 2) // 2 + n // 2]
    assert np.array_equal(center[2], center[-1])
    result = np.array([score(v, hz) for v in [x, center]])
    assert np.array_equal(result[:, 1], result[:, -1])
    return result


def run():
    root = audio_root()
    source = list(pairs())
    assert len(source) == 43
    meta = read(OLD / "injections" / "stimuli.json")
    assert [row["pair"] for row in meta] == list(range(400))
    with ThreadPoolExecutor(max_workers=2) as pool:
        real = list(pool.map(lambda ij: natural(root, ij), source))
        arrays(ART / "natural.npz", **{k: np.stack([r[k] for r in real]) for k in real[0]})
        print("Natural pairs", len(real), flush=True)
        synth = list(pool.map(synthetic, meta))
        arrays(ART / "synthetic.npz", raw=np.stack(synth))
        print("Synthetic pairs", len(synth), flush=True)


if __name__ == "__main__":
    run()
