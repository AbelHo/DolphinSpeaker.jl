"""Bounded multiresolution acoustic candidate extraction. No labels are used here."""
from dataclasses import asdict, dataclass
from pathlib import Path
import argparse
import hashlib
import json
import os

import numpy as np
from numba import njit
from scipy.fft import rfft
import soundfile as sf


@dataclass(frozen=True)
class Scale:
    window_ms: float
    hop_ms: float
    low_hz: float
    high_hz: float
    seed_db: float
    side_db: float
    max_slope: float
    gap_ms: float


SCALES = (
    Scale(10.667, 5.333, 850, 9500, 4.0, 4.0, 62000, 21),
    Scale(32, 10.667, 600, 9500, 4.0, 5.0, 20000, 27),
)
CHUNK_SECONDS = 32
CONTEXT_SECONDS = 2
COLUMNS = ("start", "end", "low", "high", "mean_hz", "mean_db", "peak_db", "side_db",
           "shift_hz", "fill", "curvature", "impulse_db", "scale", "channel", "path_slope",
           "half_span_s", "second_diff", "coherence", "activity")
VERSION = 1


@njit(cache=True)
def tracks(power, background, hop, width, first_bin, lo, hi, seed, side_seed, max_slope, gap):
    frame_count, bins = power.shape
    max_tracks = min(128, bins)
    # Each active ridge keeps endpoint, extrema, and sufficient acoustic statistics.
    active = np.zeros((max_tracks, 23), np.float64)
    peaks = np.empty((bins, 5), np.float64)
    assigned = np.zeros(max_tracks, np.bool_)
    output = []
    side_distance = 2
    min_frames = max(3, int(np.ceil(0.034 / hop)))
    max_gap = max(1, int(round(gap / hop)))
    max_jump = max_slope * hop / width
    for t in range(frame_count + max_gap + 1):
        assigned[:] = False
        for j in range(max_tracks):
            a = active[j]
            if a[5] == 0 or t - a[1] <= max_gap:
                continue
            support = a[5]
            span = a[1] - a[0] + 1
            if support >= min_frames and span * hop <= 4.5 and support / span >= 0.55:
                output.append((a[0], a[1], a[2], a[3], a[4] / support, a[6] / support,
                               a[7], a[8] / support, abs(a[10] - a[9]), support / span,
                               a[11] / support, a[12] / support, a[13] / support,
                               (a[15] - a[14]) * hop, a[18] / support, a[19] / support,
                               a[22] / support))
            a[5] = 0
        if t >= frame_count:
            continue
        frame = power[t]
        noise = background[t]
        count = 0
        broad = 0.0
        for k in range(lo, hi + 1, 3):
            broad += max(-4.0, min(15.0, frame[k] - noise[k]))
            count += 1
        broad /= max(1, count)
        count = 0
        for k in range(lo, hi + 1):
            p = frame[k]
            if p < frame[k - 1] or p <= frame[k + 1]:
                continue
            excess = p - noise[k] - 0.7 * max(0.0, broad - 1)
            if excess < seed:
                continue
            left = (frame[k - side_distance] + frame[k - side_distance - 1] + frame[k - side_distance - 2]) / 3
            right = (frame[k + side_distance] + frame[k + side_distance + 1] + frame[k + side_distance + 2]) / 3
            side = p - max(left, right)
            if side < side_seed:
                continue
            denom = frame[k - 1] - 2 * p + frame[k + 1]
            bin_center = k
            if denom < -0.001:
                bin_center = k + 0.5 * (frame[k - 1] - frame[k + 1]) / denom
            peaks[count, 0] = bin_center + first_bin
            peaks[count, 1] = excess
            peaks[count, 2] = side
            peaks[count, 3] = min(excess, 24.0) + 0.30 * min(side, 25.0)
            peaks[count, 4] = frame[k] - max(frame[k-1], frame[k+1])
            count += 1
        # Strong peaks get first claim. A short direction extrapolation preserves
        # distinct tracks through crossings when both peaks are resolved.
        for step in range(count):
            best_peak = -1
            best_quality = -1.0
            for i in range(count):
                if peaks[i, 3] > best_quality:
                    best_peak = i
                    best_quality = peaks[i, 3]
            k, excess, side, _, local = peaks[best_peak]
            peaks[best_peak, 3] = -2
            best_track = -1
            empty = -1
            best_cost = 1e20
            for j in range(max_tracks):
                a = active[j]
                if a[5] == 0:
                    if empty < 0:
                        empty = j
                    continue
                if assigned[j]:
                    continue
                dt = t - a[1]
                jump = k - a[10]
                if abs(jump) > 1.0 + max_jump * dt:
                    continue
                cost = abs(jump - a[16] * dt) + 0.36 * abs(jump) + 0.42 * (dt - 1)
                cost -= 0.19 * min(a[5], 10.0)
                if cost < best_cost:
                    best_track = j
                    best_cost = cost
            if best_track < 0:
                if empty < 0:
                    continue
                a = active[empty]
                a[:] = 0
                a[0] = t
                a[1] = t
                a[2] = k
                a[3] = k
                a[9] = k
                a[10] = k
                a[14] = t
                a[15] = t
                assigned[empty] = True
            else:
                a = active[best_track]
                dt = t - a[1]
                slope = (k - a[10]) / dt
                a[11] += abs(slope - a[16])
                a[13] += abs(slope)
                a[18] += (slope - a[16]) ** 2
                a[19] += abs(slope) <= max_jump * 0.65
                a[16] += 0.52 * (slope - a[16])
                assigned[best_track] = True
            a[1] = t
            a[2] = min(a[2], k)
            a[3] = max(a[3], k)
            a[4] += k
            a[5] += 1
            a[6] += min(24.0, excess)
            a[7] = max(a[7], excess)
            a[8] += min(side, 25.0)
            a[10] = k
            a[12] += max(0.0, broad)
            if excess >= a[7] - 3:
                a[15] = t
                if a[17] < a[7] - 3:
                    a[14] = t
            a[17] = max(a[17], excess)
            a[22] += local
    return output


def spectrum_candidates(samples, fs, scale):
    nfft = max(32, 2 * round(fs * scale.window_ms / 2000))
    hop = max(1, round(fs * scale.hop_ms / 1000))
    if len(samples) < max(3, hop):
        return ()
    first_bin = max(0, int(scale.low_hz * nfft / fs) - 5)
    last_bin = min(nfft // 2, int(scale.high_hz * nfft / fs) + 5)
    lo = max(4, int(np.ceil(scale.low_hz * nfft / fs)) - first_bin)
    hi = min(last_bin - first_bin - 4, int(scale.high_hz * nfft / fs) - first_bin)
    if lo > hi:
        return ()
    win = np.asarray(0.5 - 0.5 * np.cos(np.arange(nfft) * (2 * np.pi / nfft)), np.float32)
    padded = np.pad(samples, (nfft // 2, nfft // 2))
    frames = np.lib.stride_tricks.sliding_window_view(padded, nfft)[::hop]
    fft = rfft(frames * win, axis=1)[:, first_bin:last_bin + 1]
    levels = 20 * np.log10(np.maximum(abs(fft), np.float32(1e-11)))
    # Robust background estimates at fixed times; interpolate between them.
    step = max(1, round(2 * fs / hop))
    knots = np.arange(0, len(levels), step)
    references = []
    for t in knots:
        sample = levels[max(0, t-step):min(len(levels), t+step):6]
        order = int(0.64 * (len(sample) - 1))
        references.append(np.partition(sample, order, axis=0)[order])
    references = np.asarray(references)
    fraction = (np.arange(len(levels)) % step / step).astype(np.float32)[:, None]
    left = np.arange(len(levels)) // step
    background = (1 - fraction) * references[left] + fraction * references[np.minimum(left+1, len(knots)-1)]
    return tracks(levels, background, hop / fs, fs / nfft, first_bin, lo, hi,
                  scale.seed_db, scale.side_db, scale.max_slope, scale.gap_ms / 1000)


def scan(path, scales=SCALES):
    rows = []
    with sf.SoundFile(path) as audio:
        fs = audio.samplerate
        chunk = round(fs * CHUNK_SECONDS)
        context = round(fs * CONTEXT_SECONDS)
        for first in range(0, audio.frames, chunk):
            read_start = max(0, first - context)
            owned_end = min(first + chunk, audio.frames)
            audio.seek(read_start)
            samples = audio.read(min(audio.frames, owned_end + context) - read_start,
                                 dtype="float32", always_2d=True)
            for scale_id, scale in enumerate(scales):
                nfft = max(32, 2 * round(fs * scale.window_ms / 2000))
                hop = max(1, round(fs * scale.hop_ms / 1000)) / fs
                width = fs / nfft
                for channel in range(audio.channels):
                    for a, b, lo, hi, mid, mean, peak, side, shift, fill, curvature, impulse, slope, half, second, coherence, activity in spectrum_candidates(samples[:, channel], fs, scale):
                        start = read_start / fs + a * hop
                        end = read_start / fs + b * hop
                        center = (start + end) * fs * 0.5
                        if (first and center < first) or (owned_end < audio.frames and center >= owned_end):
                            continue
                        start = max(0, start - hop)
                        end = min(audio.frames / fs, end + hop)
                        rows.append((start, end, lo * width, hi * width, mid * width, mean,
                                     peak, side, shift * width, fill, curvature, impulse,
                                     scale_id, channel, slope * width / hop, half, second, coherence, activity))
    return np.asarray(rows, dtype=np.float32).reshape(-1, len(COLUMNS))


def save(cache, rows, path, scales=SCALES):
    cache.parent.mkdir(parents=True, exist_ok=True)
    spec = json.dumps([asdict(scale) for scale in scales], sort_keys=True)
    metadata = dict(version=VERSION, columns=COLUMNS, file=Path(path).name, scales=json.loads(spec),
                    bytes=os.stat(path).st_size, digest=hashlib.sha256(spec.encode()).hexdigest())
    temporary = cache.with_suffix(f".{os.getpid()}.tmp")
    with temporary.open("wb") as output:
        np.savez_compressed(output, rows=rows, metadata=json.dumps(metadata))
    temporary.replace(cache)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("audio", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = scan(args.audio)
    save(args.output, rows, args.audio)
    print(args.audio.name, len(rows), "candidates", flush=True)
