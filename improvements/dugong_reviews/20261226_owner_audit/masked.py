"""Blind-block spectrogram predictor. Operates only on PCM, with no candidate pitch or gap timing."""

import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter

from shared import HERE, OUT, load, read, save, sha

HOP = 512
K = 12
BAND = slice(8, 129)
SHIFT = 40
SIGMA = 1.25
CENTERS = np.arange(-3, 4) * 1536
WIDTHS = [3, 6]
CHANNELS = ["moving", "constant", "displaced", "peak", "mode_hz", "entropy", "band"]
TAPER = np.hanning(HOP + 1)[:-1]


def tf(x):
    frames = x.reshape(len(x), -1, HOP)
    fft = np.fft.rfft(frames * TAPER, axis=-1)[..., BAND]
    return np.square(np.abs(fft))


def normalize(x):
    return x / np.maximum(x.sum(axis=-1, keepdims=True), 1e-300)


def predict(left, right, n, background=None):
    # The optional spectrum is estimated at least 853 ms away from the clip center.
    outer = tf(np.concatenate([left, right], axis=1))
    if background is None:
        med = np.median(outer, axis=1) / np.log(2.0)
        floor = np.maximum(
            median_filter(med, size=(1, 11)), np.maximum(1.0e-14, med.mean(1, keepdims=True) * 1.0e-5)
        )
    else:
        level = np.median(outer / background[:, None, :], axis=(1, 2)) / np.log(2.0)
        floor = background * np.maximum(1.0e-5, level[:, None])
    # A nominal +3 linear excess over exponential noise gives a log-likelihood
    # ratio 3*power/4 up to an additive constant. Limit influence of sharp clicks.
    ll = 0.75 * np.minimum(outer / floor[:, None, :], 12.0)
    ev = np.exp(ll)
    forward = np.ones_like(floor)
    backward = forward.copy()
    for j in range(K):
        forward = normalize(gaussian_filter1d(forward, SIGMA, axis=1) * ev[:, j])
        backward = normalize(gaussian_filter1d(backward, SIGMA, axis=1) * ev[:, -1 - j])
    fwd = []
    bwd = []
    for _ in range(n):
        forward = gaussian_filter1d(forward, SIGMA, axis=1)
        backward = gaussian_filter1d(backward, SIGMA, axis=1)
        fwd.append(forward)
        bwd.append(backward)
    walk = normalize(np.stack(fwd, axis=1) * np.stack(bwd[::-1], axis=1))
    total = ll.sum(1)
    constant = normalize(np.exp(total - total.max(1, keepdims=True)))
    return walk, constant, floor


def spans(x, n):
    start = x.shape[1] // 2 + CENTERS - n * HOP // 2
    ids = start[:, None] + np.arange(-K * HOP, 0)
    jds = start[:, None] + n * HOP + np.arange(K * HOP)
    center = start[:, None] + np.arange(n * HOP)
    assert ids.min() >= 0 and jds.max() < x.shape[1]
    assert np.all(ids[:, -1] < center[:, 0]) and np.all(jds[:, 0] > center[:, -1])
    return ids, jds, center


def batch(x, n, background=None):
    a, b, mid = spans(x, n)
    # No whitening across windows. Reveal the masked samples after both predictions.
    context = None if background is None else np.repeat(background, len(CENTERS), axis=0)
    prob, constant, floor = predict(x[:, a].reshape(-1, K * HOP), x[:, b].reshape(-1, K * HOP), n, context)
    observed = tf(x[:, mid].reshape(-1, n * HOP))
    log_power = np.log1p(observed / floor[:, None, :])
    baseline = log_power.mean(axis=-1)
    normalized = log_power - baseline[:, :, None]

    def weighted(q):
        return (q * normalized).sum(axis=-1).mean(axis=1)

    entropy = (-prob * np.log(np.maximum(prob, 1e-300))).sum(axis=2).mean(axis=1)
    hz = (np.argmax(prob.mean(axis=1), axis=-1) + BAND.start) * 48000 / HOP
    features = np.stack(
        [
            weighted(prob),
            weighted(constant[:, None, :]),
            weighted(np.roll(prob, SHIFT, axis=-1)),
            normalized.max(axis=-1).mean(axis=1),
            hz,
            entropy,
            baseline.mean(axis=1),
        ],
        axis=-1,
    )
    return features.reshape(len(x), len(CENTERS), len(CHANNELS))


def poison_check(x, background=None):
    checked = 0
    for n in WIDTHS:
        a, b, mid = spans(x, n)
        for i in range(len(CENTERS)):
            y = x.copy()
            y[:, mid[i]] = np.random.default_rng(i + 234).normal(size=y[:, mid[i]].shape)
            original = predict(x[:, a[i]], x[:, b[i]], n, background)
            poison = predict(y[:, a[i]], y[:, b[i]], n, background)
            for v, w in zip(original, poison):
                np.testing.assert_array_equal(v, w)
                checked += len(x)
    return checked


def main(corrected=False):
    path = HERE / "artifacts/masked_input.npz"
    assert sha(path) == read(OUT / "masked_input.json")["sha256"]
    raw = load(path)
    x = raw["samples"]
    assert x.shape == (2085, 32768)
    tag = "masked"
    inputs = None
    design = HERE / "MASKED_TEST.md"
    if corrected:
        tag = "corrected"
        design = HERE / "BACKGROUND.md"
        d = load(OUT / "background.npz")
        assert sha(OUT / "background.npz") == read(OUT / "background.json")["output"]
        assert np.array_equal(d["keys"], raw["keys"])
        inputs = d["floor"]
    check = poison_check(x[::100], None if inputs is None else inputs[::100])
    data = np.stack(
        [
            np.concatenate(
                [
                    batch(x[i : i + 32], n, None if inputs is None else inputs[i : i + 32])
                    for i in range(0, len(x), 32)
                ]
            )
            for n in WIDTHS
        ]
    )
    assert np.isfinite(data).all()
    dst = OUT / (tag + "_scores.npz")
    np.savez_compressed(
        dst,
        keys=raw["keys"],
        measures=data.astype(np.float32),
        width_ms=np.array([32, 64]),
        center_ms=CENTERS / 48,
        channels=np.array(CHANNELS),
    )
    save(
        tag + "_receipt.json",
        dict(
            design=sha(design),
            input=sha(path),
            scores=sha(dst),
            shape=data.shape,
            hidden_block_invariance_checks=check,
        ),
    )
    print(data.shape, "masked features.", check, "hidden-data invariance checks")


if __name__ == "__main__":
    import sys

    main("--corrected" in sys.argv)
