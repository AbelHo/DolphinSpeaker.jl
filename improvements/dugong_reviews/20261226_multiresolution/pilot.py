"""Numerical compatibility, synthetic clock and throughput probes before scanning."""

import time
import numpy as np
import soundfile as sf
import torch

from lab import OUT, SR, POOLS, audio_root, inventory, save
from ridge import Grid, SPECS, ear, networks, waveform, voice, SPAN
from links import link, parity


def chirps():
    n = SR * 15
    x = np.random.default_rng(623).normal(0, 0.005, n).astype(np.float32)
    for t, f, s in [
        (1.0, 3000.0, 22000.0),
        (4.25, 5700.0, -38000.0),
        (8.2, 8400.0, 48000.0),
        (12.0, 10100.0, -35000.0),
    ]:
        idx = np.arange(3840)
        u = (idx - 1920) / SR
        x[idx + int(SR * t) - 1920] += (
            0.009 * np.sin(2 * np.pi * (f * u + 0.5 * s * u**2)) * np.hanning(len(idx)) ** 0.35
        )
    return x


@torch.inference_mode()
def check():
    nets = networks()
    x = chirps()
    w, g = waveform(x)
    sample = torch.randn(
        2, SPAN * 256, device="cuda", generator=torch.Generator(device="cuda").manual_seed(385)
    )
    level = torch.stack([voice.instantaneous_level(r, SR) for r in sample])
    reference = ear.Front()(sample)[..., :SPAN]
    tested = Grid("long64").front(sample, level)[:, :, :288, :]
    torch.testing.assert_close(reference, tested, atol=5.0e-5, rtol=1.0e-5)
    results = {"log_power_max_error": float((reference - tested).abs().max().item())}
    print("Front parity", results, flush=True)
    for name in SPECS:
        grid = Grid(name)
        sparse, dense = grid.listen(w, g, nets, parity=True)
        count = []
        for p in POOLS:
            count.append(parity(sparse[p], dense[p]))
        results[name] = {"parity": count}
        print(name, count, flush=True)
    key = sorted(k for k, v in inventory().items() if v["frames"] > SR * 120)[3]
    audio, _ = sf.read(audio_root() / key, frames=SR * 120, dtype="float32")
    w, g = waveform(audio)
    torch.cuda.synchronize()
    for name in SPECS:
        grid = Grid(name)
        torch.cuda.reset_peak_memory_stats()
        start = time.monotonic()
        sparse, _ = grid.listen(w, g, nets)
        gpu = time.monotonic() - start
        count = [len(link(sparse[p], grid.frames(len(audio)), grid.keep)) for p in POOLS]
        results[name].update(
            seconds=gpu,
            cpu=time.monotonic() - start - gpu,
            key=key,
            seconds_audio=120,
            cuda_peak=int(torch.cuda.max_memory_allocated()),
            counts=count,
            retained=[len(sparse[p]) for p in POOLS],
        )
        print(name, results[name], flush=True)
    save(OUT / "pilot.json", results)


if __name__ == "__main__":
    check()
