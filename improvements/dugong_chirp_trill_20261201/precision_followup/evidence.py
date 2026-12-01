"""Measure acoustic evidence in April CNN boxes with an independent STFT."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse
import json
import multiprocessing
import time

import numpy as np
from numba import njit
from scipy.fft import rfft
from scipy.ndimage import uniform_filter1d
import soundfile as sf

from data import HERE, SR, april_files, receipt, rows
from corpus import PCMWindow
from run_job import log_error
from scoring import digest
from training import atomic_npz

FFT = 1024
HOP = 384
FRAME = HOP / SR
BIN = SR / FFT
CORE = 32 * SR
HALO = 14 * SR
FEATURES = (
    "path_contrast", "path_6db_fraction", "path_side_contrast", "frame_peak_contrast",
    "path_effective_change_hz", "path_mean_step_hz", "path_absolute_db", "path_peak_db",
    "box_broadband_mean_db", "box_broadband_peak_over_mean", "broadband_peak_over_context",
    "broadband_transient_fraction", "off_box_tone_fraction", "within_versus_off_tone_fraction",
    "inside_band_above_neighbor_db", "temporal_peak_density",
)
DEST = HERE / "artifacts" / "evidence"
HANN = np.hanning(FFT).astype(np.float32)


def feature_receipt(item):
    info = item.recording.path.stat()
    return dict(source=digest(Path(__file__)), schema=FEATURES, proposals=[receipt(item, fold) for fold in range(4)],
                bytes=info.st_size, mtime_ns=info.st_mtime_ns, frames=item.region.end)


def features_file(item, fold, destination=DEST):
    path = destination / (item.basename + ".npz")
    with np.load(path, allow_pickle=False) as data:
        matrix = data[f"fold{fold}"]
    return matrix


def spectrum(pcm):
    frames = np.lib.stride_tricks.sliding_window_view(pcm, FFT)[::HOP]
    fft = rfft(frames * HANN, axis=1)
    power = (fft.real**2 + fft.imag**2) / (FFT**2)
    broad = 10 * np.log10(np.maximum(np.mean(power[:, 7:386], axis=1), 1e-13))
    db = 10 * np.log10(np.maximum(power, 1e-13))
    # Compare each bin to local sidebands 4–8 bins to either side, excluding peak leakage.
    local = uniform_filter1d(db, size=5, axis=1, mode="nearest")
    contrast = db.copy()
    contrast[:, 6:-6] -= 0.5 * (local[:, :-12] + local[:, 12:])
    contrast[:, :6] -= local[:, 6:12]
    contrast[:, -6:] -= local[:, -12:-6]
    return db, contrast, broad


@njit(cache=True)
def measure(db, contrast, broad, boxes, frame_origin):
    out = np.zeros((len(boxes), 16), np.float32)
    previous = np.zeros((9, db.shape[1]), np.float64)
    current = np.zeros_like(previous)
    left = np.empty(db.shape[1], np.float64)
    right = np.empty_like(left)
    left_index = np.empty(db.shape[1], np.int64)
    right_index = np.empty_like(left_index)
    for n, box in enumerate(boxes):
        a, b = int(round(box[0] / FRAME))-frame_origin, int(round(box[1] / FRAME))-frame_origin+1
        a = max(0, min(a, len(db)-1))
        b = max(a+1, min(b, len(db)))
        lo = min(db.shape[1]-9, max(5, int(round(box[2] / BIN))))
        hi = min(db.shape[1]-8, max(lo+1, int(round(box[3] / BIN))+1))
        tstride = max(1, (b-a)//90)
        fstride = max(1, (hi-lo)//100)
        lanes = (hi-lo-1)//fstride+1
        d = 0
        velocity_cost = .42 * fstride / tstride
        broadband_sum, max_broadband = 0., -1000.
        frame_peak, raw_box_peak_delta = 0., 0.
        pre_a = max(0, a-100)
        post_b = min(len(db), b+100)
        context_power, context_frames, outside_tone = 0., 0, 0.
        for t in range(pre_a, post_b, 8):
            if a-2 <= t < b+2:
                continue
            context_power += broad[t]
            context_frames += 1
            best_near = -1000.
            for f in range(lo, hi, fstride):
                best_near = max(best_near, contrast[t,f])
            outside_tone += best_near >= 6
        context_mean = context_power / max(1, context_frames)
        transient, localized = 0., 0.
        for t in range(a, b, tstride):
            close_side = (db[t, max(0, lo-8):lo-2].mean() +
                          db[t, hi+2:min(db.shape[1], hi+8)].mean()) * .5
            max_local = -1000.
            absolute_peak = -1000.
            broadband_sum += broad[t]
            max_broadband = max(max_broadband, broad[t])
            transient += broad[t] >= context_mean + 5
            if d:
                for i in range(lanes):
                    direct = previous[0, i]
                    if i == 0 or direct >= left[i-1] - velocity_cost:
                        left[i], left_index[i] = direct, i
                    else:
                        left[i], left_index[i] = left[i-1]-velocity_cost, left_index[i-1]
                for i in range(lanes-1, -1, -1):
                    direct = previous[0, i]
                    if i == lanes-1 or direct >= right[i+1] - velocity_cost:
                        right[i], right_index[i] = direct, i
                    else:
                        right[i], right_index[i] = right[i+1]-velocity_cost, right_index[i+1]
            for i in range(lanes):
                f = lo + i * fstride
                z = min(40., max(-12., contrast[t,f]))
                absolute = db[t,f]
                max_local = max(max_local, z)
                absolute_peak = max(absolute_peak, absolute)
                if d:
                    if left[i] >= right[i]:
                        parent = left_index[i]
                        base_score = left[i]
                    else:
                        parent = right_index[i]
                        base_score = right[i]
                    current[0,i] = base_score + z
                    current[1,i] = previous[1,parent] + z
                    current[2,i] = previous[2,parent] + (z >= 6)
                    current[3,i] = previous[3,parent] + (absolute - close_side)
                    current[4,i] = min(previous[4,parent], f)
                    current[5,i] = max(previous[5,parent], f)
                    current[6,i] = previous[6,parent] + abs(i-parent)*fstride
                    current[7,i] = previous[7,parent] + absolute
                    current[8,i] = max(previous[8,parent], absolute)
                else:
                    current[0,i] = z
                    current[1,i] = z
                    current[2,i] = z >= 6
                    current[3,i] = absolute - close_side
                    current[4,i] = f
                    current[5,i] = f
                    current[6,i] = 0
                    current[7,i] = absolute
                    current[8,i] = absolute
            frame_peak += max_local
            localized += max_local >= 6
            raw_box_peak_delta += absolute_peak - close_side
            previous, current = current, previous
            d += 1
        p = np.argmax(previous[0,:lanes])
        tone_off = outside_tone / max(1, context_frames)
        broad_db = broadband_sum / d
        out[n,0] = previous[1,p]/d
        out[n,1] = previous[2,p]/d
        out[n,2] = previous[3,p]/d
        out[n,3] = frame_peak / d
        out[n,4] = (previous[5,p]-previous[4,p])*BIN
        out[n,5] = previous[6,p]*BIN/max(1,d-1)/tstride
        out[n,6] = previous[7,p]/d
        out[n,7] = previous[8,p]
        out[n,8] = broad_db
        out[n,9] = max_broadband-broad_db
        out[n,10] = max_broadband-context_mean
        out[n,11] = transient/d
        out[n,12] = tone_off
        out[n,13] = previous[2,p]/d-tone_off
        out[n,14] = raw_box_peak_delta/d
        out[n,15] = localized/d
    return out


def compute(item, proposals):
    split = np.cumsum([0] + [len(x) for x in proposals])
    array = np.concatenate(proposals)
    output = np.empty((len(array), len(FEATURES)), dtype=np.float32)
    if len(array):
        order = np.argsort(array[:, 6], kind="stable")
        sorted_centers = array[order, 6]
        with sf.SoundFile(item.recording.path) as source:
            window = PCMWindow(item.recording, item.region, source)
            for start in range(0, item.region.end, CORE):
                end = min(item.region.end, start + CORE)
                i, j = np.searchsorted(sorted_centers, (start / SR, end / SR))
                if i == j:
                    continue
                support_start = start - HALO
                support_end = end + HALO
                frames = (support_end - support_start + HOP-1) // HOP
                first_sample = support_start - FFT//2
                last_sample = first_sample + (frames-1)*HOP + FFT
                pcm = window.read(first_sample, last_sample)
                db, contrast, broad = spectrum(pcm)
                output[order[i:j]] = measure(db, contrast, broad, array[order[i:j]], support_start // HOP)
        assert sorted_centers.min() >= 0 and sorted_centers.max() < item.region.end / SR
        assert np.isfinite(output).all()
    return {f"fold{i}":output[split[i]:split[i+1]] for i in range(4)}


def one(task):
    item, destination = task
    start = time.monotonic()
    path = destination / (item.basename + ".npz")
    try:
        manifest = json.dumps(feature_receipt(item), sort_keys=True)
        if path.exists():
            with np.load(path, allow_pickle=False) as data:
                if str(data["receipt"]) == manifest:
                    return item.key, "cached"
        selected = [rows(item, fold) for fold in range(4)]
        matrices = compute(item, selected)
        atomic_npz(path, **matrices, receipt=np.asarray(manifest))
        return item.key, f"{sum(map(len, selected)):,} rows in {time.monotonic()-start:.2f} s"
    except Exception as error:
        log_error("precision follow-up acoustic evidence", error, recording=item.key, output=str(path))
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--file", help="Optional exact April recording key for a real smoke test")
    parser.add_argument("--output", type=Path, default=DEST)
    args = parser.parse_args()
    items = april_files()
    if args.file:
        items = [x for x in items if x.key == args.file]
        if len(items) != 1:
            raise SystemExit(f"Unknown April file {args.file}")
    test = np.zeros((3, 513), np.float32)
    measure(test, test, np.zeros(3, np.float32), np.empty((0, 8)), 0)
    tasks = [(item, args.output) for item in items]
    if len(tasks) == 1:
        print(*one(tasks[0]), flush=True)
        return
    with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("spawn")) as pool:
        for i, result in enumerate(pool.map(one, tasks), 1):
            print(i, *result, flush=True)


if __name__ == "__main__":
    main()
