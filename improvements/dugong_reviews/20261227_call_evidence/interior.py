"""Ridge-free assay on a supplied waveform interior. No detector inputs or access to adjacent samples."""

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.special import logsumexp

SR = 48000
N = 512
HOP = 256
WINDOW = np.hanning(N + 1)[:-1]
GUARD = round(0.012 * SR)
METRICS = ("moving", "constant", "independent", "peak", "low_quartile")


def signs(x, rng):
    # Geometrically distributed sign blocks with mean lifetime 0.7 ms.
    flip = rng.random(x.shape) < (1 / (0.0007 * SR))
    return x * (1.0 - 2.0 * (np.cumsum(flip, axis=-1) % 2))


def spectrum(x):
    x = np.asarray(x, float)
    assert x.ndim == 2 and x.shape[1] >= N
    # Remove low-frequency variability, reflecting within the window only.
    x = x - gaussian_filter1d(x, SR / (2 * np.pi * 500.0), axis=1, mode="reflect")
    # Center the usable frame grid within the supplied interior.
    start = (x.shape[1] - N) % HOP // 2
    xx = np.lib.stride_tricks.sliding_window_view(x[:, start:], N, axis=1)[:, ::HOP]
    limit = 5.0 * np.maximum(1e-12, np.median(abs(xx), axis=-1, keepdims=True) / 0.67448975)
    short = np.clip(xx, -limit, limit) * WINDOW
    return np.abs(np.fft.rfft(short, axis=-1)) ** 2


def log_evidence(power, center):
    hz = np.arange(power.shape[-1]) * SR / N
    bins = np.flatnonzero((hz >= max(750, center - 1000)) & (hz <= center + 1000))
    assert bins[0] >= 8 and bins[-1] + 7 < power.shape[-1]
    side = bins[:, None] + np.r_[-7:-2, 3:8]
    noise = np.median(power[..., side], axis=-1) / np.log(2.0)
    q = power[..., bins] / (noise + 1e-18)
    rho = np.array([1.0, 3.0, 9.0])
    # A prior mixture for complex coefficient variance. Winsorize a single spectacular frame.
    ll = logsumexp(q[..., None] * (rho / (1.0 + rho)) - np.log1p(rho), axis=-1) - np.log(len(rho))
    return np.minimum(ll, 4.0), q


def integrate(ll, q):
    n, m, k = ll.shape
    dx = np.subtract.outer(np.arange(k), np.arange(k)) * SR / N
    kernel = np.exp(-0.5 * (dx / 100.0) ** 2)
    kernel /= kernel.sum(axis=1, keepdims=True)
    weight = np.full((n, k), 1.0 / k)
    surprisal = np.zeros((n, m))
    for step in range(m):
        if step:
            weight = weight @ kernel
        weight *= np.exp(ll[:, step])
        scale = weight.sum(1)
        weight /= scale[:, None]
        surprisal[:, step] = np.log(scale)
    # Average both directions so that the direction never favors a fade over a rise.
    moving = surprisal.mean(axis=1)
    constant = (logsumexp(ll.sum(axis=1), axis=1) - np.log(k)) / m
    independent = logsumexp(ll, axis=2).mean(axis=1) - np.log(k)
    peak = np.log1p(np.max(q, axis=(1, 2)))
    return np.column_stack([moving, constant, independent, peak, np.quantile(surprisal, 0.25, axis=1)])


def evaluate(power, center):
    ll, q = log_evidence(power, center)
    return (integrate(ll, q) + integrate(ll[:, ::-1], q[:, ::-1])) * 0.5


def score(x, center):
    return evaluate(spectrum(x), center)
