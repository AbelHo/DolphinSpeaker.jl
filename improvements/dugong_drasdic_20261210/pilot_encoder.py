"""Verify official frontend parity and time a full 48 kHz recording."""
import argparse
from pathlib import Path
from time import monotonic

import h5py
import numpy as np
import torch

from qualification import OUT, PILOT, SR, prepare
from openl3_front import FFT, STFT_HOP, WEIGHTS, WEIGHTS_SHA, Prefix, chunks_for, source_stream, patches, tensors
from common import dump
from run_job import log_error

BATCH = 16


def reference(spectrum):
    def normalization(x, layer, feed):
        n = tensors(layer, f"batch_normalization_{feed}")
        return (x - n["moving_mean"]) * (n["gamma"] / np.sqrt(n["moving_variance"] + 1e-3)) + n["beta"]

    with h5py.File(WEIGHTS) as weights:
        x = normalization(spectrum[:, :, None], weights, 64)
        for stage in range(50, 54):
            w = tensors(weights, f"conv2d_{stage}")
            padded = np.pad(x, ((1, 1), (1, 1), (0, 0)))
            inputs = np.lib.stride_tricks.sliding_window_view(padded, (3, 3), axis=(0, 1))
            x = np.einsum("ftcij,ijco->fto", inputs, w["kernel"], optimize=True) + w["bias"]
            x = np.maximum(normalization(x, weights, stage + 15), 0.)
            if stage == 51:
                x = x.reshape(x.shape[0]//2, 2, x.shape[1]//2, 2, x.shape[2]).max(axis=(1, 3))
    return x.transpose(2, 0, 1)


def parity(model, clip, device):
    import librosa

    audio = torch.from_numpy(clip).to(device)
    expected = np.abs(librosa.stft(clip[0], n_fft=FFT, hop_length=STFT_HOP, center=False))
    expected = librosa.power_to_db(expected)
    expected -= expected.max()
    spec = model.spectrum(audio[:1])
    spec_error = float(np.max(abs(spec[0].cpu().numpy() - expected)))
    crop = spec[:, 16:32, 90:108]
    native_error = float(np.max(abs(model.encode(crop)[0].cpu().numpy() - reference(crop[0].cpu().numpy()))))
    if spec_error > .01 or native_error > .001:
        raise ValueError(f"OpenL3 pretrained frontend parity failed: spectrum {spec_error}, prefix {native_error}")
    fp32 = model(audio, "fp32")["openl3"]
    fast = model(audio, "bf16")["openl3"] if device == "cuda" else fp32
    error = (fast - fp32).abs().cpu().numpy()
    p99 = float(np.quantile(error, .99))
    if not np.isfinite(p99):
        raise ValueError("Nonfinite encoder representation")
    selected = "bf16" if device == "cuda" and p99 <= .10 else "fp32"
    return dict(frontend_max_abs=spec_error, independent_prefix_max_abs=native_error,
                bf16_p99_abs=p99, precision=selected)


@torch.inference_mode()
def run(data, output, device):
    records, _, inventory, _ = prepare(data)
    record = records[PILOT]
    model = Prefix().eval().to(device)
    total = chunks_for(record.frames)
    if device == "cuda":
        torch.backends.cudnn.allow_tf32 = False
    with source_stream(record) as stream:
        measured = parity(model, patches(stream, [10, 80, total-5]), device)
        precision = measured["precision"]
        print(f"OpenL3 parity {measured}", flush=True)
        if device == "cuda":
            torch.cuda.reset_peak_memory_stats()
        start = monotonic()
        for begin in range(0, total, BATCH):
            end = min(begin + BATCH, total)
            wave = torch.from_numpy(patches(stream, range(begin, end))).to(device)
            feats = model(wave, precision)
            if not all(bool(torch.isfinite(x).all()) for x in feats.values()):
                raise ValueError(f"Nonfinite OpenL3 features at chunks {begin}:{end}")
            if end in (BATCH, 128, total) or end % 512 == 0:
                elapsed = monotonic() - start
                print(f"OpenL3 pilot {end}/{total}, {elapsed:.1f}s, ETA {elapsed/end*(total-end):.0f}s", flush=True)
    elapsed = monotonic() - start
    receipt = dict(parity=measured, device=device, batch=BATCH, weights_sha256=WEIGHTS_SHA,
                   source_seconds=record.frames / SR, scan_seconds=elapsed,
                   peak_gpu_bytes=torch.cuda.max_memory_allocated() if device == "cuda" else None,
                   recording=record.key, identity=inventory["recordings"][record.key],
                   followup_projection_minutes=elapsed / (record.frames / SR) * 50.833333 * 60)
    dump(output / "PILOT.json", receipt)
    print(f"OpenL3 pilot complete: {receipt}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifacts", type=Path, default=OUT)
    parser.add_argument("--device", default="cuda", choices=("cuda", "cpu"))
    args = parser.parse_args()
    try:
        run(args.artifacts, args.artifacts / "encoder", args.device)
    except Exception as error:
        log_error("OpenL3 full recording pilot", error, artifacts=str(args.artifacts))
        raise


if __name__ == "__main__":
    main()
