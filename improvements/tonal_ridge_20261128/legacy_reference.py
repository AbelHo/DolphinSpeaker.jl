"""Run the two HydroMoth legacy presets on continuous mono FLACs without materializing a sample-rate spectrogram."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path

import numpy as np
import soundfile as sf
from numba import njit
from scipy.fft import rfft

from run_job import log_error


@njit(cache=True)
def segment(hits, nsamples, kernel, truncate, block_size=480000):
    # This is the same centered convolution as adding one translated Gaussian per
    # accepted sample. Work in bounded blocks; carry hysteresis across boundaries.
    length = len(kernel)
    stop = max(0, nsamples - length) if truncate else nsamples
    shift = length - length // 2
    starts = []
    ends = []
    buffer = np.empty(block_size, dtype=np.float64)
    active = False
    for left in range(0, stop, block_size):
        right = min(left + block_size, stop)
        first = np.searchsorted(hits, left + shift - length + 1)
        last = np.searchsorted(hits, right + shift)
        if first == last and not active:
            continue
        buf = buffer[:right-left]
        buf.fill(0.0)
        for i in range(first, last):
            origin = hits[i] - shift
            lo = max(left, origin)
            hi = min(right, origin + length)
            for sample in range(lo, hi):
                buf[sample-left] += kernel[sample-origin]
        for index in range(len(buf)):
            if not active and buf[index] > 0.01:
                starts.append(left + index + 1)
                active = True
            elif active and buf[index] < 0.00001:
                ends.append(left + index + 1)
                active = False
    if active:
        ends.append(nsamples)
    return starts, ends


def analyze(path, out):
    with sf.SoundFile(path) as audio:
        fs, nsamples = audio.samplerate, audio.frames
        if fs != 48000 or audio.channels != 1:
            raise ValueError(f"The legacy comparator is specified for 48 kHz mono input: {path}")
        hop = 480  # Julia nextfastfft(round(Int, 0.01*48000))
        if nsamples < hop:
            with out.open("w", newline="") as stream:
                csv.writer(stream).writerow(["profile", "combiner", "start_s", "end_s"])
            return dict(filename=path.name, samples=nsamples, fs=fs, quiet_frames=0,
                        profiles={profile: dict(threshold=None, frames=0, legacy=0, corrected=0)
                                  for profile in ("balanced", "high_recall")})
        first, last = 12, 105  # zero-based, inclusive, 1200 through 10500 Hz
        powers = np.empty((nsamples // hop, last - first + 1))
        for lo in range(0, len(powers), 1024):
            count = min(1024, len(powers) - lo)
            block = audio.read(count * hop, dtype="float64").reshape(count, hop)
            spectrum = rfft(block, axis=1)[:, first:last+1]
            with np.errstate(divide="ignore"):
                powers[lo:lo+count] = 10 * np.log10(abs(spectrum)**2 * (2 / (fs * hop)))
    nquiet = max(1, round(0.05 * len(powers)))
    quiet = np.argsort(powers.sum(axis=1), kind="stable")[:nquiet]
    floor = powers[quiet].max(axis=0)
    with np.errstate(invalid="ignore"):
        widths = (powers.max(axis=1)[:, None] - powers < 6).sum(axis=1) * fs / hop
        powers -= floor
        score = powers.max(axis=1)
    del powers
    med = float(np.median(score))
    summary = {}
    with out.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["profile", "combiner", "start_s", "end_s"])
        for profile, delta, bandwidth in [("balanced", 7, 3000), ("high_recall", 4, np.inf)]:
            selected = np.flatnonzero((score > med + delta) & (widths < bandwidth))
            hits = selected * hop + hop // 2  # first center at 0.005 s in zero-based samples
            summary[profile] = dict(threshold=med+delta, frames=len(selected))
            for combiner, length, crop in [
                ("legacy", 38400, True), ("corrected", 30 * hop, False)
            ]:
                kernel = np.exp(-0.5 * (np.linspace(-0.5, 0.5, length) / 0.1)**2)
                starts, ends = segment(hits, nsamples, kernel, crop)
                writer.writerows((profile, combiner, a/fs, b/fs) for a, b in zip(starts, ends))
                summary[profile][combiner] = len(starts)
    return dict(filename=path.name, samples=nsamples, fs=fs, quiet_frames=nquiet, profiles=summary)


def save_result(task):
    path, output = task
    event_file = output / (path.stem + ".csv")
    meta_file = event_file.with_suffix(".json")
    if event_file.is_file() and meta_file.is_file():
        return None
    tmp = event_file.with_suffix(f".{os.getpid()}.csv.part")
    try:
        result = analyze(path, tmp)
        tmp.replace(event_file)
        tmp_meta = event_file.with_suffix(f".{os.getpid()}.json.part")
        tmp_meta.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        tmp_meta.replace(meta_file)
        return result
    except Exception as error:
        log_error("legacy scan audio file", error, input=str(path), output=str(output))
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("audio", type=Path, help="FLAC or deployment directory")
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--start-at", help="Resume at a named file in sorted order")
    args = parser.parse_args()
    paths = sorted(args.audio.glob("*.flac")) if args.audio.is_dir() else [args.audio]
    if args.start_at is not None:
        paths = [p for p in paths if p.name >= args.start_at]
    if not paths:
        parser.error("No FLAC inputs")
    args.output.mkdir(parents=True, exist_ok=True)
    jobs = [(path,args.output) for path in paths]
    if args.workers == 1:
        for job in jobs:
            if (result := save_result(job)) is not None:
                print(json.dumps(result), flush=True)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for result in pool.map(save_result,jobs):
                if result is not None:
                    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
