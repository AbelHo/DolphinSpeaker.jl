"""Fixed dynamic program for sustained audible stretches, with support-preserving controls."""

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

RATE = 48000
TRANSITION = float(np.log((0.250 / 0.016) * (0.100 / 0.016)))
POLICIES = ("whole", "pad", "partition", "uniform", "mirror", "islands", "trough", "trough_equal")


def evidence(snr, dt):
    ratio = 10 ** (np.clip(np.asarray(snr, float), -30, 40) / 10)
    return np.clip(np.log(0.2) + 0.4 * ratio, -1.5, 1.5) * (dt / 0.016)


def optimize(z, minimum, penalty=TRANSITION):
    """Exact maximum sum of disjoint intervals subject to one fixed price per interval.

    F[b] is the best prefix up to b exclusive. The last interval either does not end
    at b or starts at the earlier a maximizing F[a] - cumulative[a].
    """
    n = len(z)
    total = np.r_[0.0, np.cumsum(z)]
    score = np.zeros(n + 1)
    start = np.full(n + 1, -1, int)
    best = -np.inf
    idx = 0
    for b in range(minimum, n + 1):
        a = b - minimum
        if score[a] - total[a] > best:
            best = score[a] - total[a]
            idx = a
        score[b] = score[b - 1]
        if best + total[b] - penalty > score[b]:
            start[b] = idx
            score[b] = best + total[b] - penalty
    out = []
    b = n
    while b:
        if start[b] < 0:
            b -= 1
        else:
            out.append((int(start[b]), b))
            b = start[b]
    return out[::-1]


def troughs(snr, level, odds, dt):
    if len(snr) * dt < 0.23:
        return []
    combined = 0.6 * np.clip(snr, -6, 25) + 0.4 * np.clip(level - np.median(level), -20, 20)
    smooth = gaussian_filter1d(combined + 1.2 * odds, 0.018 / dt)
    candidates, props = find_peaks(
        -smooth, prominence=6.0, distance=0.135 / dt, width=0.025 / dt, wlen=0.5 / dt
    )
    good = (candidates * dt >= 0.08) & ((len(snr) - candidates) * dt >= 0.08)
    cuts = candidates[good]
    values = props["prominences"][good]
    while np.diff(np.r_[0, cuts, len(snr)]).max() < 0.4 * len(snr):
        worst = np.argmin(values)
        cuts, values = np.delete(cuts, worst), np.delete(values, worst)
    return list(zip(cuts.tolist(), values.tolist()))


def proposals(snr, level, odds, dt):
    n = len(snr)
    if n * dt < 0.23:
        return [], [], []
    z = evidence(snr, dt)
    active = optimize(z, int(np.ceil(0.064 / dt)))
    cuts = []
    for (a, b), (c, d) in zip(active, active[1:]):
        gain = min(z[a:b].sum(), -z[b:c].sum(), z[c:d].sum())
        cuts.append(((b + c) // 2, float(gain)))
    return active, cuts, troughs(snr, level, odds, dt)


def spans(n, dt, policy, active, choice):
    if policy == "islands" and len(active):
        pad = round(0.016 / dt)
        return [(max(0, i - pad), min(n, j + pad)) for i, j in active]
    if policy in ("whole", "pad", "islands"):
        return [(0, n)]
    cuts = sorted(choice)
    if policy in ("uniform", "trough_equal"):
        cuts = np.rint(np.linspace(0, n, len(cuts) + 2)[1:-1]).astype(int).tolist()
    if policy == "mirror":
        cuts = [n - e for e in reversed(cuts)]
    return list(zip([0, *cuts], [*cuts, n]))


def measurements(x, freq, dt, seen):
    """Reproduce the historical envelope on any detector grid, including the new half-hop."""
    from scipy.fft import fft

    n = 1024
    step = round(dt * RATE)
    assert len(x) == (len(freq) - 1) * step + n
    pitch = np.interp(np.arange(len(x)) - n // 2, np.flatnonzero(seen) * step, freq[seen])
    phase = (2 * np.pi / RATE) * np.cumsum(pitch)
    v = x * np.exp(-1j * phase).astype(np.complex64)
    hann = np.hanning(n + 1)[:-1].astype(np.float32)
    spec = fft(np.lib.stride_tricks.sliding_window_view(v, n)[::step] * hann, workers=1)
    power = abs(spec) ** 2
    noise = np.median(power[:, np.r_[-12:-4, 5:13]], axis=1)
    target = power[:, 0] + 0.5 * (power[:, 1] + power[:, -1])
    return 10 * np.log10((target + 1e-14) / (2 * noise + 1e-14)), 10 * np.log10(target + 1e-14)
