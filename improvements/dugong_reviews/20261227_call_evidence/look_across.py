"""Forecast audit for synthetic pairs and known natural inter-mark gaps. No estimated boundaries used."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import numpy as np
import soundfile as sf

from corpus import ART, FIRST, LENS, FILES, SR, OLD, arrays, load, read
from lab import audio_root
from graph import FILE, KIND, TIME, FREQ
from interior import GUARD
from raw_pairs import SYNTHETIC, pairs, starts
from forecast import predict, project

VIEWS = ("guard", "center", "unguarded")
PATHS = ("center", "linear", "periodic", "off", "oracle")
TREAT = ("fade", "stop", "fixed_stop", "inversion", "hole")


def windows(n):
    a = n - 2 * GUARD
    mid = (n - a // 2) // 2
    return [slice(GUARD, n - GUARD), slice(mid, mid + a // 2), slice(0, n)]


def blind(area, a, b, hz):
    p, r = predict(area, a, b, hz)
    # A strong sentinel makes accidental peeking into the interior observable.
    probe = area.copy()
    probe[a:b] = np.nan
    v, w = predict(probe, a, b, hz)
    np.testing.assert_array_equal(v, p)
    np.testing.assert_array_equal(r, w)
    assert np.isfinite(p).all()
    return p, r


def probe(m):
    no = m["pair"]
    z = load(SYNTHETIC / f"{no:03}.npz")
    assert sha256(z["x"].tobytes()).hexdigest() == m["bed_sha256"]
    assert sha256(z["signal"].tobytes()).hexdigest() == m["target_sha256"]
    a, b = m["a"], m["b"]
    sl = slice(m["begin"], m["end"])
    wave = np.repeat(z["x"][None, :].astype(float), 2, axis=0)
    wave[:, sl] += z["signal"].astype(float) * m["gain"]
    hz = round(m["carrier"] / 250) * 250
    gt = z["f"][a - m["begin"] : b - m["begin"]]
    pred = []
    info = []
    for row in wave:
        p, r = blind(row, a, b, hz)
        pred.append(np.vstack([p, gt]))
        info.append(r)
    curves = np.stack(pred)
    rmse = np.sqrt(((curves - gt[None, None, :]) ** 2).mean(-1))
    bed = z["x"][a:b].astype(float)
    assert np.array_equal(wave[1, a:b], bed)
    signed = wave[0, a:b] - bed
    inv = signed.copy()
    inv[len(signed) // 2 :] *= -1
    hole = signed.copy()
    hole[len(signed) // 4 : len(signed) - len(signed) // 4] = 0.0
    batch = np.stack([wave[0, a:b], bed, bed + inv, bed + hole])
    results = []
    for focus in windows(b - a):
        vals = project(batch[:, focus], curves[0, :, focus])
        independent = project(batch[1:2, focus], curves[1, :, focus])
        results.append(np.concatenate([vals[:1], independent, vals[1:]]))
    return dict(raw=np.stack(results), pitch_error=rmse, info=np.stack(info))


def points():
    for i, j in pairs():
        yield i, j, TIME[i, 1], TIME[j, 0], FREQ[[i, j]].mean()
    for i in np.flatnonzero(KIND & (np.diff(TIME, axis=1)[:, 0] >= round(0.60 * SR))):
        mid = TIME[i].sum() // 2
        yield i, i, mid - round(0.06 * SR), mid + round(0.06 * SR), FREQ[i].mean()


def scene(root, case):
    i, j, a, b, freq = case
    f = int(FILE[i])
    mid = (a + b) // 2
    lo = max(mid - 55 * SR, FIRST[f])
    hi = min(mid + 55 * SR, LENS[f])
    # Some long positive controls lie near a recording edge. Extend the available
    # side enough for 99 disjoint windows. Keep the same control interiors as raw_pairs.
    if i == j and hi - lo < 80 * SR:
        lo = min(lo, hi - 80 * SR)
        if lo < FIRST[f]:
            lo = FIRST[f]
            hi = lo + 80 * SR
    lo = max(lo - GUARD, int(FIRST[f]))
    hi = min(hi + GUARD, int(LENS[f]))
    with sf.SoundFile(root / FILES[f]) as source:
        assert source.samplerate == SR and source.channels == 1 and source.frames == LENS[f]
        source.seek(int(lo))
        x = source.read(int(hi - lo), dtype="float32")
    assert len(x) == hi - lo
    hz = 250 * round(freq / 250)
    p, info = blind(x, a - lo, b - lo, hz)
    seed = np.random.default_rng([20261227, i, j])
    u = starts(b - a - 2 * GUARD, seed, lo + GUARD, hi - GUARD, mid) - GUARD
    assert ((u + b - a <= mid - 4.9 * SR) | (u > mid + 4.9 * SR)).all()
    audio = np.stack([x[k - lo : k - lo + b - a] for k in np.r_[a, u]])
    assert audio.shape == (100, b - a)
    out = np.stack([project(audio[:, focus], p[:, focus]) for focus in windows(b - a)])
    return dict(
        ids=np.array([i, j, f, a, b, hz]),
        starts=u,
        info=info,
        raw=out,
        hash=sha256(audio.tobytes()).hexdigest(),
    )


def dump(key, results):
    arrays(ART / ("forecast_" + key + ".npz"), **{k: np.stack([v[k] for v in results]) for k in results[0]})
    print(key, len(results), flush=True)


def run():
    root = audio_root()
    items = list(points())
    print("gap and inside-mark cases", len(items), flush=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        dump("synthetic", list(pool.map(probe, read(OLD / "injections" / "stimuli.json"))))
        dump("natural", list(pool.map(lambda c: scene(root, c), items)))


if __name__ == "__main__":
    run()
