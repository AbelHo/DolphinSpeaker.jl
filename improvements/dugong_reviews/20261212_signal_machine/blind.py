"""Blind contact sheets: shuffled spectrograms without box, score, label or source."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import stft

import data


def panel(ax, item, number, win=1024, hop=128):
    """One second or more of sound centred on the event. The tick marks show its time only."""
    mid = (item["start"] + item["end"]) / 2
    half = max(0.45, (item["end"] - item["start"]) * 0.75)
    x = data.read(item["recording"], mid - half - 0.02, 2 * half + 0.04)
    if item.get("null") is not None:
        rng = np.random.default_rng(item["null"])
        flips = np.cumsum(rng.random(len(x)) < 1 / (0.0007 * data.SR)) % 2
        x = x * (1 - 2 * flips)
    f, t, z = stft(x, data.SR, nperseg=win, noverlap=win - hop, boundary=None, padded=False)
    keep = (f >= 500) & (f <= 14000)
    p = 10 * np.log10(np.abs(z[keep]) ** 2 + 1e-14)
    p -= np.median(p, axis=1, keepdims=True)
    ax.imshow(p, origin="lower", aspect="auto", cmap="magma", vmin=-2, vmax=20, extent=[-half, half, 0.5, 14])
    a, b = item["start"] - mid, item["end"] - mid
    c = np.median(item["freq"]) / 1e3 if "freq" in item else (item["low"] + item["high"]) / 2e3
    ax.plot([a, b], [13.8, 13.8], color="cyan", lw=2)
    ax.plot([-half, -half + 0.03 * half], [c, c], color="cyan", lw=3)
    ax.set_title(str(number), fontsize=9, pad=1)
    ax.tick_params(labelsize=5, pad=1)


def sheets(items, folder, name, seed, rows=5, cols=8):
    """Shuffle, draw and write the key next to the sheets. Read the key only after judging."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    order = np.random.default_rng(seed).permutation(len(items))
    key = []
    for s in range(0, len(items), rows * cols):
        fig, axes = plt.subplots(rows, cols, figsize=(cols * 2.5, rows * 2.3), squeeze=False)
        for ax in axes.flat:
            ax.axis("off")
        for ax, n in zip(axes.flat, range(s, min(len(items), s + rows * cols))):
            item = items[order[n]]
            ax.axis("on")
            panel(ax, item, n)
            key.append({k: v for k, v in dict(item, number=n).items() if isinstance(v, (int, float, str, bool, type(None)))})
        fig.tight_layout(pad=0.25)
        fig.savefig(folder / f"{name}_{s // (rows * cols)}.png", dpi=85)
        plt.close(fig)
    (folder / f"{name}_key.json").write_text(json.dumps(key, indent=1))
