"""Cut sound out of the recordings, draw it, and save clips for listening. Used by examples.py and vetting.py."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import butter, resample_poly, sosfiltfilt
import soundfile as sf

SR = 48000
MARECET = next(p for p in (Path(f"/media/spin/{m}/data/marecet/Acoustics-Abel") for m in ("anas2", "anas")) if p.exists())
DUGONG = MARECET / "Hydromoth - PAM" / "DRC - dugong"
MARK, HEARD, OLD = "#ffffff", "#5fe3e0", "#ffb14a"                    # annotator's box, detector's line, old detector's box
plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.spines.top": False, "axes.spines.right": False})


def cut(path, a, b):
    """Mono sound at 48 kHz between a and b seconds, and the time it really starts at."""
    with sf.SoundFile(path) as f:
        i = max(0, round(a * f.samplerate))
        f.seek(i)
        x = f.read(round((b - a) * f.samplerate), dtype="float32", always_2d=True)[:, 0]
        if f.samplerate != SR:
            x = resample_poly(x, 1, f.samplerate // SR).astype(np.float32)
        return x, i / f.samplerate


def spectrum(x, n):
    hop = max(32, n // 8)
    k = (len(x) - n) // hop + 1
    z = np.lib.stride_tricks.sliding_window_view(x, n)[::hop][:k] * np.hanning(n + 1)[:-1]
    d = 10 * np.log10(np.abs(np.fft.rfft(z)) ** 2 + 1e-14).T
    return d - np.median(d, 1, keepdims=True), np.arange(n // 2 + 1) * SR / n / 1000, (np.arange(k) * hop + n / 2) / SR


def draw(ax, path, a, b, low=300, high=10000, n=1024, marks=(), lines=(), boxes=(), old=(), loud=24):
    """Spectrogram from a to b seconds, each pitch levelled by its own median, with what people and detectors wrote there."""
    x, at = cut(path, a - n / SR, b + n / SR)
    s, f, t = spectrum(x, n)
    q = (f >= low / 1000) & (f <= high / 1000)
    ax.imshow(s[q], origin="lower", aspect="auto", extent=(at + t[0] - a, at + t[-1] - a, f[q][0], f[q][-1]), cmap="magma", vmin=0, vmax=loud,
              interpolation="nearest")
    box = lambda r, c, **k: ax.add_patch(plt.Rectangle((r[0] - a, r[2] / 1000), r[1] - r[0], (r[3] - r[2]) / 1000, fill=False, ec=c, **k))
    for r in old:
        box(r, OLD, lw=.7, alpha=.9)
    for r in marks:
        box(r, MARK, lw=1.1, ls=(0, (4, 2)))
    for r in boxes:
        box(r, HEARD, lw=1.1)
    for u, v in lines:
        ax.plot(np.asarray(u) - a, np.asarray(v) / 1000 + .25, color=HEARD, lw=1.3)     # drawn just above the call, not over it
    ax.set_xlim(0, b - a)
    ax.set_ylim(low / 1000, high / 1000)
    ax.set_xlabel("seconds")
    ax.set_ylabel("pitch, kHz")


def clip(path, a, b, out):
    """Save for listening: rumble below 300 Hz removed, made louder, snaps softened so that faint calls can be heard."""
    x, _ = cut(path, a, b)
    x = sosfiltfilt(butter(4, 300, "high", fs=SR, output="sos"), x)
    x = np.tanh(x * 0.22 / (np.percentile(np.abs(x), 99) + 1e-9) / 0.8) * 0.8
    r = min(480, len(x) // 4)
    x[:r] *= np.linspace(0, 1, r)
    x[-r:] *= np.linspace(1, 0, r)
    sf.write(out, x.astype(np.float32), SR, subtype="PCM_16")
    return len(x) / SR
