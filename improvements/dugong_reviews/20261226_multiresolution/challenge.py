"""Rescan controlled, recorded-bed interventions. Save every scan independently of the assessment."""

import argparse
import hashlib
import time
import numpy as np
from scipy.signal import stft

from lab import OLD, OUT, STUDY, SR, POOLS, VIEWS, arrays, read, load, save, sha, source_id
from runlog import incident

LABELS = ("bed", "sweeps", "fade", "stop")
DURATIONS = np.array([24, 48, 72, 96, 144, 192])
DEST = OUT / "challenge"
SOURCES = STUDY / "artifacts/injections/stimuli"
SAMPLES = 479232
BATCH = 10


def raw_digest(x):
    return hashlib.sha256(memoryview(np.ascontiguousarray(x))).hexdigest()


def sweep(row, x):
    i = row["pair"]
    rng = np.random.default_rng(601334 + i)
    center = rng.uniform(2450.0, 9800.0)
    span = rng.uniform(450.0, 1800.0)
    direction = rng.choice([-1, 1])
    shape = "arch" if i % 2 else "linear"
    db = [2.0, 6.0, 10.0, 14.0, 18.0][(i // 2 + i // 10) % 5]
    # The same local normalization for every duration in the intervention.
    f, _, z = stft(x, SR, nperseg=1024, noverlap=512, padded=False, boundary=None)
    floor = np.sqrt(max(1.0e-14, np.median(abs(z[abs(f - center) < 650]) ** 2) * 1024 / 1.5 / np.log(2)))
    amp = floor * np.sqrt(2 * 10 ** (db / 10) / (1024 / 1.5))
    harmonic = float(0.25 if (i // 2) % 2 == 0 else 0.0)
    added = x.copy()
    truth = []
    for j, dur in enumerate(rng.permutation(DURATIONS)):
        n = int(dur) * 48
        mid = round(SR * (0.95 + 1.55 * j + rng.uniform(-0.12, 0.12)))
        a = mid - n // 2
        u = np.linspace(-1.0, 1.0, n)
        f = center + direction * span * (u * 0.5 if shape == "linear" else 0.5 - u * u)
        phi = rng.uniform(0.0, 2 * np.pi) + np.cumsum(f) * (2 * np.pi / SR)
        y = np.sin(phi) + harmonic * np.sin(2 * phi + 0.3)
        y *= np.hanning(n) ** 0.35
        y /= np.sqrt(np.mean(y * y))
        added[a : a + n] += y * amp
        truth.append(
            dict(
                pair=i,
                duration_ms=int(dur),
                begin=a,
                end=a + n,
                center=center,
                span=span,
                direction=int(direction),
                shape=shape,
                harmonic=harmonic,
                level_db=db,
                noise_sd=floor,
                max_rate=float(max(abs(np.diff(f))) * SR),
            )
        )
    return added, truth


def create(row):
    d = load(SOURCES / f"{row['pair']:03}.npz", ["x", "signal"])
    x = d["x"]
    assert len(x) == SAMPLES and raw_digest(x) == row["bed_sha256"]
    assert raw_digest(d["signal"]) == row["target_sha256"]
    test, schedule = sweep(row, x)
    mixes = dict(bed=x, sweeps=test)
    for idx, k in enumerate(("fade", "stop")):
        v = x.copy()
        v[row["begin"] : row["end"]] += d["signal"][idx] * row["gain"]
        mixes[k] = v
    return mixes, schedule


def scan(limit):
    from ridge import networks, Grid, waveform
    from links import link, pack
    import torch

    inputs = read(OLD / "injections/stimuli.json")
    assert len(inputs) == 400
    nets = networks()
    grids = {v: Grid(v) for v in VIEWS}
    src = source_id(["challenge.py", "CHALLENGE.md", "lab.py", "links.py", "ridge.py"])
    schedules = []
    for j in range(0, limit, BATCH):
        chunk = inputs[j : j + BATCH]
        path = DEST / f"{j:03}.npz"
        receipt = path.with_suffix(".json")
        if receipt.exists():
            r = read(receipt)
            assert r["source"] == src and r["output"] == sha(path)
            schedules.extend(r["targets"])
            continue
        start = time.monotonic()
        batch = [create(r) for r in chunk]
        targets = [v for _, sch in batch for v in sch]
        schedules.extend(targets)
        data = {}
        hashes = {}
        for name in LABELS:
            x = np.concatenate([m[name] for m, s in batch])
            hashes[name] = raw_digest(x)
            w, g = waveform(x)
            for v in VIEWS:
                grid = grids[v]
                compressed, _ = grid.listen(w, g, nets)
                for p in POOLS:
                    events = link(compressed[p], grid.frames(len(x)), grid.keep)
                    data.update({f"{name}_{v}_{p}__{k}": arr for k, arr in pack(events).items()})
            del w, g
        arrays(path, **data)
        save(receipt, dict(source=src, targets=targets, mixtures=hashes, output=sha(path)))
        print(
            f"{j + BATCH}/400 duration {time.monotonic() - start:.1f}s peak {torch.cuda.max_memory_allocated() / 1e9:.2f}GB",
            flush=True,
        )
    if limit == 400:
        save(
            OUT / "challenge.json",
            dict(
                source=src,
                pairs=400,
                sweeps=len(schedules),
                meta=sha(OLD / "injections/stimuli.json"),
                files={v.name: sha(v) for v in sorted(DEST.glob("*"))},
            ),
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=400)
    try:
        scan(ap.parse_args().limit)
    except BaseException as exc:
        incident("controlled intervention scan", exc)
        raise
