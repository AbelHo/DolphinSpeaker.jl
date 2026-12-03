"""Paired April-only intervention at a fixed, already scored detector candidate."""

import csv
import math
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import maximum_filter1d, median_filter
from scipy.signal import get_window
import soundfile as sf
import torch

from audit import april_rows, OUT, RUN, read_json

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from corpus import ALIGN, CONTEXT, HOP, SR
from detector import Spectrogram, decode, support
from pilot_run import configure
from training import get_model


def pulse_envelope(wave):
    """Flag 1 ms frames rising above their local median in >=5 of 8 broad bands."""
    hop, win = 48, 256
    frames = np.lib.stride_tricks.sliding_window_view(np.pad(wave, win // 2), win)[::hop]
    power = abs(np.fft.rfft(frames * get_window("hann", win), axis=1)) ** 2
    hz = np.fft.rfftfreq(win, 1 / SR)
    edges = (1000, 2500, 4000, 5500, 7000, 9000, 11500, 15000, 20000)
    energies = np.stack(
        [power[:, (hz >= lo) & (hz < hi)].mean(1) for lo, hi in zip(edges, edges[1:])], axis=1
    )
    logp = 10 * np.log10(np.maximum(energies, 1e-15))
    background = median_filter(logp, size=(81, 1), mode="nearest")
    flags = (logp - background > 6).sum(axis=1) >= 5
    flagged = maximum_filter1d(flags.astype(float), 5)
    flagged = np.convolve(flagged, np.array([1, 2, 3, 2, 1]) / 9, mode="same")
    # Move the same gain envelope by 73 ms for the within-case sham.
    x = np.arange(len(wave))
    points = np.arange(len(flagged)) * hop
    actual = np.interp(x, points, flagged)
    sham = np.interp(x, points, np.roll(flagged, 73))
    # Both edits crossfade at the analysis interval boundary.
    fade = np.minimum(1, np.minimum(x, len(wave) - 1 - x) / (4 * hop))
    return (1 - 0.9 * actual * fade).astype("f4"), (1 - 0.9 * sham * fade).astype("f4")


def compatible_score(options, r):
    if len(options) == 0:
        return 0.0

    def iou(a, b):
        inter = np.maximum(0, np.minimum(options[:, b], r[b]) - np.maximum(options[:, a], r[a]))
        union = np.maximum(options[:, b], r[b]) - np.minimum(options[:, a], r[a])
        return inter / np.maximum(union, 1e-12)

    usable = (iou(0, 1) >= 0.50) & (iou(2, 3) >= 0.30)
    return float(np.max(options[usable, 4], initial=0))


@torch.inference_mode()
def probe_case(model, spec, path, row, device):
    a, b, _, _, _, _, center, _ = row
    with sf.SoundFile(path) as f:
        eof = f.frames
        lo = int(math.floor((center - max(0.32, 0.55 * (b - a))) * SR / ALIGN)) * ALIGN
        hi = int(math.ceil((center + max(0.32, 0.55 * (b - a))) * SR / ALIGN)) * ALIGN
        start = lo - CONTEXT
        frames = ((hi + CONTEXT - start + ALIGN - 1) // ALIGN) * (ALIGN // HOP)
        first, last = support(start, frames)
        raw = np.zeros(last - first, dtype="f4")
        valid_a, valid_b = max(0, first), min(eof, last)
        f.seek(valid_a)
        raw[valid_a - first : valid_b - first] = f.read(valid_b - valid_a, dtype="f4")
    edit_start = max(0, round(min(center - 0.40, a - 0.20) * SR) - first)
    edit_stop = min(len(raw), round(max(center + 0.40, b + 0.20) * SR) - first)
    part = raw[edit_start:edit_stop]
    actual, sham = pulse_envelope(part)
    cases = np.tile(raw, (3, 1))
    cases[1, edit_start:edit_stop] *= actual
    cases[2, edit_start:edit_stop] *= sham
    features = spec(torch.from_numpy(cases).to(device), frames)
    with torch.autocast(device.type, dtype=torch.bfloat16, enabled=device.type == "cuda"):
        outputs = model(features)
    results = []
    for i in range(3):
        options = decode(
            tuple(z[i : i + 1] for z in outputs), start, max(0, lo), min(eof, hi), eof, minimum=0.03
        )
        results.append(compatible_score(options, row))
    i = max(0, round(a * SR) - first - edit_start)
    j = min(len(actual), round(b * SR) - first - edit_start)
    return (*results, float(np.mean(actual[i:j] < 0.5)), float(np.mean(sham[i:j] < 0.5)))


def main():
    device = configure()
    spec = Spectrogram().to(device)
    files, ids, rows, kinds = april_rows()
    rng = np.random.default_rng(3051206)
    selected = np.concatenate(
        [
            rng.choice(np.flatnonzero(kinds == name), n, replace=False)
            for name, n in (("", 128), ("chirp", 64), ("trill", 64))
        ]
    )
    root = RUN / "artifacts/april/mining"
    by_audio = {
        p.parent.name: int(p.parents[2].name[-1]) for p in root.glob("fold*/mined_held/*/*.npz")
    }
    model_cache = {}
    OUT.mkdir(parents=True, exist_ok=True)
    csv_path = OUT / "pulse_probe.csv"
    pending = csv_path.with_suffix(".csv.partial")
    with pending.open("w", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(
            (
                "kind",
                "file",
                "center_s",
                "head",
                "archived_score",
                "original",
                "attenuated",
                "sham",
                "fraction_box_attenuated",
                "fraction_box_sham",
            )
        )
        for count, i in enumerate(sorted(selected, key=lambda i: ids[i])):
            path, key = files[ids[i]]
            fold = by_audio[key.replace("/", "_")]
            if fold not in model_cache:
                model_cache[fold] = get_model(root / f"fold{fold}/mined.pt", device).eval()
            row = rows[i]
            scores = probe_case(model_cache[fold], spec, path, row, device)
            w.writerow((kinds[i] or "unmatched", key, row[6], int(row[7]), row[4], *scores))
            if (count + 1) % 32 == 0:
                stream.flush()
                print(f"completed {count + 1}/{len(selected)}", flush=True)
    pending.replace(csv_path)
    cut = read_json(RUN / "frozen_april.json")["cutoff"]
    with csv_path.open() as f:
        records = list(csv.DictReader(f))
    for kind in ("unmatched", "chirp", "trill"):
        rr = [r for r in records if r["kind"] == kind]
        print(
            kind,
            "counts at frozen cut",
            {k: sum(float(r[k]) >= cut for r in rr) for k in ("original", "attenuated", "sham")},
        )


if __name__ == "__main__":
    main()
