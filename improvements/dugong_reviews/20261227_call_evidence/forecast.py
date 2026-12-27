"""Offline interpolation of a missing part of a trill from samples strictly outside it."""

import numpy as np
from scipy.ndimage import gaussian_filter1d

from interior import SR

FLANK = int(0.32 * SR)
OUTER = 4 * SR
GRID = np.arange(4.0, 20.001, 0.25)
HOP = 256
WIN = 512
FFT = 1024
FREQ = np.fft.rfftfreq(FFT, 1 / SR)
TAPER = np.hanning(WIN + 1)[:-1]
DEFAULT = ("center", "linear", "periodic", "off")
MEASURES = ("block", "coherent", "shoulder", "evidence")


def condition(y):
    # No adjacent samples enter a block. Cap impulses without normalizing by the candidate.
    y = np.asarray(y, dtype=float)
    high = y - gaussian_filter1d(y, SR / (2 * np.pi * 550), axis=-1, mode="reflect")
    limit = np.maximum(1e-12, 6 * np.median(abs(high), axis=-1, keepdims=True) / 0.67448975)
    return np.clip(high, -limit, limit)


def field(y, hop):
    x = np.lib.stride_tricks.sliding_window_view(condition(y), WIN)[::hop]
    return abs(np.fft.rfft(x * TAPER, n=FFT, axis=-1)) ** 2


def whitening(area, a, b):
    # Disjoint remote spectra. Per-frequency median suppresses persistent machinery.
    left = field(area[a - OUTER : a - SR], WIN)
    right = field(area[b + SR : b + OUTER], WIN)
    return np.maximum(np.median(np.r_[left, right], axis=0) / np.log(2.0), 1e-18)


def path(y, hz, noise):
    q = field(y, HOP) / noise
    q /= np.maximum(0.5, np.median(q[:, 16:340], axis=1, keepdims=True) / np.log(2.0))
    use = (FREQ >= max(750, hz - 1000)) & (FREQ <= hz + 1000)
    q = q[:, use]
    f = FREQ[use]
    # A capped single look prevents an impulsive event from dictating the path.
    s = np.clip(q * 0.7 - np.log(3.0), -1, 6)
    cost = 0.5 * (np.subtract.outer(f, f) / 135.0) ** 2
    prior = 0.5 * ((f - hz) / 600.0) ** 2
    state = s[0] - prior
    back = np.zeros(s.shape, np.int32)
    for i in range(1, len(s)):
        score = state[:, None] - cost
        back[i] = np.argmax(score, axis=0)
        state = np.max(score, axis=0) + s[i]
    idx = np.empty(len(s), np.int32)
    idx[-1] = np.argmax(state - prior)
    for i in range(len(idx) - 1, 0, -1):
        idx[i - 1] = back[i, idx[i]]
    q0 = q[np.arange(len(q)), idx]
    w = np.clip((q0 - 2) / 8, 0, 1)
    return f[idx], w


def design(t, rate):
    return np.c_[np.ones(len(t)), t, np.cos(2 * np.pi * rate * t), np.sin(2 * np.pi * rate * t)]


def fit(t, pitch, w, hz):
    # Estimate one common modulation on the flanks. No parameter fitted from gap samples.
    # Units are Hz, Hz/s, Hz, Hz. The shape penalties are expressed relative to a 100 Hz residual.
    y = pitch - hz
    sin = 2 * np.pi * np.outer(GRID, t)
    x = np.stack([np.ones_like(sin), np.broadcast_to(t, sin.shape), np.cos(sin), np.sin(sin)], axis=2)
    penalty = np.diag((100 / np.array([450.0, 500.0, 250.0, 250.0])) ** 2)
    wx = x * w[None, :, None]
    a = wx.transpose(0, 2, 1) @ x + penalty
    b = wx.transpose(0, 2, 1) @ y
    coef = np.linalg.solve(a, b[..., None])[..., 0]
    residual = y - (x @ coef[..., None])[..., 0]
    val = (np.minimum(residual**2, 400.0**2) * w).sum(1) + (coef**2 * penalty.diagonal()).sum(1)
    j = int(np.argmin(val))
    return GRID[j], coef[j]


def predict(area, a, b, hz):
    assert 0 <= a - OUTER and b + OUTER <= len(area)
    noise = whitening(area, a, b)
    left, wl = path(area[a - FLANK : a], hz, noise)
    right, wr = path(area[b : b + FLANK], hz, noise)
    left_t = -(np.arange(len(left))[::-1] * HOP + WIN // 2) / SR
    right_t = (np.arange(len(right)) * HOP + WIN // 2) / SR
    half = (b - a) / (2 * SR)
    t = np.r_[left_t - half, right_t + half]
    w = np.r_[wl, wr] * np.exp(-np.r_[abs(left_t), right_t] / 0.2)
    y = np.r_[left, right]
    rate, coef = fit(t, y, w, hz)
    left_hz = np.average(left, weights=(wl + 0.01) * np.exp(left_t / 0.03))
    right_hz = np.average(right, weights=(wr + 0.01) * np.exp(-right_t / 0.03))
    inside = (np.arange(b - a) + 0.5) / SR - half
    p = hz + design(inside, rate) @ coef
    pred = np.stack([np.full_like(p, hz), np.interp(inside, [-half, half], [left_hz, right_hz]), p, p + 650])
    return pred, np.r_[rate, coef, wl.mean(), wr.mean()]


def project(y, pred):
    """Estimate power along a predicted ridge relative to same-window displaced ridges."""
    # y [B, time], pred [P, time]. Coherent phase resets only between analysis blocks.
    assert pred.ndim == y.ndim == 2 and pred.shape[1] == y.shape[1]
    n = pred.shape[1]
    phi = np.cumsum(pred, axis=1) * (2 * np.pi / SR)
    whole = np.exp(-1j * phi)
    steps = np.arange(n) / SR
    # Median sides are far enough from the main lobe at the shortest tested duration.
    side = np.exp(
        -2j * np.pi * np.outer(np.r_[-850.0, -625.0, -420.0, -280.0, 0.0, 280.0, 420.0, 625.0, 850.0], steps)
    )
    z = whole[:, None, :] * side[None, :, :]
    weight = np.hanning(n + 1)[:-1]
    x = condition(y)

    def snr(pow):
        return 10 * np.log10(
            (pow[..., 4] + 1e-20) / (np.median(pow[..., [0, 1, 2, 3, 5, 6, 7, 8]], axis=-1) + 1e-20)
        )

    coh = snr(abs((x * weight) @ z.reshape(-1, n).T).reshape(len(x), len(pred), 9) ** 2)
    width = min(n, int(0.016 * SR))
    count = max(2, int(np.ceil(n / (width * 0.5))) - 1)
    starts = np.unique(np.rint(np.linspace(0, n - width, count)).astype(int))
    sw = np.hanning(width + 1)[:-1]
    xw = np.lib.stride_tricks.sliding_window_view(x, width, axis=-1)[:, starts, :] * sw
    zw = np.lib.stride_tricks.sliding_window_view(z, width, axis=-1)[:, :, starts, :]
    # Contract each time block independently.
    zz = np.matmul(xw.transpose(1, 0, 2), zw.reshape(-1, len(starts), width).transpose(1, 2, 0))
    blocks = snr(np.abs(zz.reshape(len(starts), len(x), len(pred), 9)) ** 2)
    avg = blocks.clip(-10, 18).mean(0)
    outer = np.minimum(starts, n - width - starts) <= 0.20 * n
    shoulder = blocks[outer].clip(-10, 18).mean(0)
    evidence = np.log1p(10 ** (blocks.clip(-15, 15) / 10)).mean(axis=0)
    return np.stack([avg, coh, shoulder, evidence], axis=-1)
