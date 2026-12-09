"""Audio-only postprocessing for admitted April proposals.

No function in this module receives annotations, calendar groups, or cutoffs.
Candidate identity is the index into the original admission list.
"""
from dataclasses import dataclass

import numpy as np
from numba import njit
from scipy.fft import rfft
import soundfile as sf


SR = 48_000
HOP = 256
FFT = 1024
HZ = SR / FFT
DT = HOP / SR
BANDS = np.array([250, 2500, 5500, 10000, 16000])
PER_BAND = 4
PEAKS = PER_BAND * (len(BANDS) - 1)
GAP = 3  # Last observed frame distance, permitting two missing frames.
MAX_TRACK = round(8 / DT)
WINDOW = np.hanning(FFT + 1)[:-1].astype(np.float32)
NAMES = ("coverage", "side_db", "excess_db", "broadband_db", "track_seconds", "runner_up_coverage")
METHODS = ("baseline", "geometry", "representative", "extent")


@dataclass
class Acoustic:
    tracks: np.ndarray
    features: np.ndarray
    summary: np.ndarray


@njit(cache=True)
def extract(levels, reference, first, stop):
    """Retain per-band local maxima and independent broadband excess."""
    width = stop - first
    peaks = np.full((width, PEAKS), -1, np.int16)
    contrast = np.zeros((width, PEAKS), np.float32)
    above = np.zeros_like(contrast)
    broad = np.zeros(width, np.float32)
    for i in range(width):
        t = i + first
        excess = levels[t] - reference[t]
        broad[i] = np.median(excess[12:342])
        quality = np.full(PEAKS, -100., np.float32)
        for band in range(len(BANDS) - 1):
            a = max(5, int(np.ceil(BANDS[band] / HZ)))
            b = int(np.ceil(BANDS[band + 1] / HZ))
            start = PER_BAND * band
            for k in range(a, b):
                value = levels[t, k]
                if value <= levels[t, k - 1] or value < levels[t, k + 1]:
                    continue
                left = (levels[t, k-3] + levels[t, k-4] + levels[t, k-5]) / 3
                right = (levels[t, k+3] + levels[t, k+4] + levels[t, k+5]) / 3
                side = value - max(left, right)
                adjusted = excess[k] - 0.65 * max(0., broad[i])
                if side < 6 or adjusted < 5:
                    continue
                strength = min(24., adjusted) + 0.35 * min(24., side)
                for slot in range(start, start + PER_BAND):
                    if strength > quality[slot]:
                        for j in range(start + PER_BAND - 1, slot, -1):
                            peaks[i, j] = peaks[i, j - 1]
                            quality[j] = quality[j - 1]
                            contrast[i, j] = contrast[i, j - 1]
                            above[i, j] = above[i, j - 1]
                        peaks[i, slot] = k
                        quality[slot] = strength
                        contrast[i, slot] = side
                        above[i, slot] = adjusted
                        break
    return peaks, contrast, above, broad


def spectral_peaks(path, frames):
    points = (frames + HOP - 1) // HOP
    peaks = np.full((points, PEAKS), -1, np.int16)
    contrast = np.zeros((points, PEAKS), np.float32)
    above = np.zeros_like(contrast)
    broad = np.zeros(points, np.float32)
    if not frames:
        return peaks, contrast, above, broad
    core = round(24 / DT)
    context = round(2 / DT)
    with sf.SoundFile(path) as stream:
        if (stream.frames, stream.samplerate, stream.channels) != (frames, SR, 1):
            raise ValueError(f"Audio geometry changed for {path}")
        for start in range(0, points, core):
            stop = min(points, start + core)
            first = max(0, start - context)
            last = min(points, stop + context)
            read_start = first * HOP - FFT // 2
            read_stop = (last - 1) * HOP + FFT // 2
            stream.seek(max(0, read_start))
            read_count = min(frames, read_stop) - max(0, read_start)
            audio = stream.read(read_count, dtype="float32")
            if len(audio) != read_count:
                raise IOError(f"Short PCM read at {read_start} in {path}")
            audio = np.pad(audio, (max(0, -read_start), max(0, read_stop - frames)))
            windows = np.lib.stride_tricks.sliding_window_view(audio, FFT)[::HOP]
            spectrum = rfft(windows * WINDOW, axis=1, workers=1)[:, :350]
            levels = 20 * np.log10(np.maximum(np.abs(spectrum), np.float32(1e-9)))
            # A per-frequency robust local reference with smooth time interpolation.
            knots = np.unique(np.r_[np.arange(0, last - first, context), last-first-1])
            background = []
            for knot in knots:
                values = levels[max(0, knot-context):knot+context+1:8]
                q = int(0.60 * (len(values) - 1))
                background.append(np.partition(values, q, axis=0)[q])
            ref = np.asarray(background)
            t = np.arange(last-first)
            right = np.searchsorted(knots, t, side="left").clip(0, len(knots)-1)
            left = np.maximum(0, right - 1)
            ramp = ((t - knots[left]) / np.maximum(1, knots[right] - knots[left])).astype(np.float32)
            reference = ref[left] + ramp[:, None] * (ref[right] - ref[left])
            peaks[start:stop], contrast[start:stop], above[start:stop], broad[start:stop] = extract(
                levels, reference, start-first, stop-first)
    return peaks, contrast, above, broad


@njit(cache=True)
def link(peaks):
    """Track a mutually unambiguous path. Unresolved merges/splits break tracks."""
    rows, width = peaks.shape
    labels = np.full((rows, width), -1, np.int32)
    capacity = width * (GAP + 1)
    last = np.full(capacity, -GAP-1, np.int32)
    birth = np.zeros(capacity, np.int32)
    track = np.zeros(capacity, np.int32)
    frequency = np.zeros(capacity, np.int16)
    velocity = np.zeros(capacity, np.float32)
    blocked = np.zeros(capacity, np.bool_)
    best_track = np.empty(width, np.int32)
    best_cost = np.empty(width, np.float32)
    next_cost = np.empty(width, np.float32)
    chosen = np.empty(capacity, np.int32)
    track_cost = np.empty(capacity, np.float32)
    alternative = np.empty(capacity, np.float32)
    count = 0
    for t in range(rows):
        best_track[:] = -1
        best_cost[:] = 1e3
        next_cost[:] = 1e3
        chosen[:] = -1
        track_cost[:] = 1e3
        alternative[:] = 1e3
        for j in range(capacity):
            age = t - last[j]
            if age > GAP or blocked[j] or t - birth[j] >= MAX_TRACK:
                continue
            for k in range(width):
                f = peaks[t, k]
                if f < 0:
                    continue
                delta = f - frequency[j]
                error = abs(delta - velocity[j] * age)
                if abs(delta) > 3 * age or error > 2.05 + .30 * (age - 1):
                    continue
                cost = error + .23 * abs(delta) + .65 * (age - 1)
                if cost < best_cost[k]:
                    next_cost[k] = best_cost[k]
                    best_cost[k], best_track[k] = cost, j
                elif cost < next_cost[k]:
                    next_cost[k] = cost
                if cost < track_cost[j]:
                    alternative[j] = track_cost[j]
                    track_cost[j], chosen[j] = cost, k
                elif cost < alternative[j]:
                    alternative[j] = cost
        for j in range(capacity):
            if chosen[j] >= 0:
                k = chosen[j]
                if best_track[k] != j or next_cost[k] - best_cost[k] < .55 or alternative[j] - track_cost[j] < .55:
                    blocked[j] = True
        for k in range(width):
            f = peaks[t, k]
            if f < 0:
                continue
            j = best_track[k]
            if j >= 0 and not blocked[j] and chosen[j] == k and last[j] < t:
                rate = (f - frequency[j]) / (t - last[j])
                velocity[j] = .55 * rate + .45 * velocity[j]
            else:
                j = 0
                while j < capacity and t - last[j] <= GAP and not blocked[j] and t-birth[j] < MAX_TRACK:
                    j += 1
                if j == capacity:
                    continue
                track[j] = count
                count += 1
                birth[j], velocity[j], blocked[j] = t, 0, False
            labels[t, k], last[j], frequency[j] = track[j], t, f
    return labels, count


@njit(cache=True)
def describe(peaks, labels, length):
    info = np.zeros((length, 5), np.int32)
    for t in range(len(labels)):
        for k in range(labels.shape[1]):
            j = labels[t, k]
            if j < 0:
                continue
            f = peaks[t, k]
            item = info[j]
            if item[4] == 0:
                item[0], item[2], item[3] = t, f, f
            item[1] = t
            item[2], item[3] = min(item[2], f), max(item[3], f)
            item[4] += 1
    return info


@njit(cache=True)
def associate(boxes, peaks, labels, contrast, above, broad, info):
    chosen = np.full(len(boxes), -1, np.int32)
    features = np.zeros((len(boxes), len(NAMES)), np.float32)
    hits = np.zeros(len(info), np.int32)
    sides = np.zeros(len(info), np.float32)
    excesses = np.zeros(len(info), np.float32)
    touched = np.empty(len(info), np.int32)
    for i in range(len(boxes)):
        a, b, lo, hi = boxes[i, :4]
        start, end = max(0, int(np.ceil(a/DT))), min(len(labels), int(np.ceil(b/DT)))
        first, stop = int(np.ceil(lo/HZ)), int(np.floor(hi/HZ))
        n = end - start
        if n <= 0:
            continue
        used = 0
        broad_sum = 0.
        for t in range(start, end):
            broad_sum += max(0., broad[t])
            for k in range(labels.shape[1]):
                j, f = labels[t, k], peaks[t, k]
                if j < 0 or f < first or f > stop:
                    continue
                if not hits[j]:
                    touched[used] = j
                    used += 1
                hits[j] += 1
                sides[j] += contrast[t, k]
                excesses[j] += above[t, k]
        candidate = -1
        top, second = 0, 0
        for j in touched[:used]:
            if hits[j] > top:
                second, top, candidate = top, hits[j], j
            elif hits[j] > second:
                second = hits[j]
        features[i, 3] = broad_sum / n
        if candidate >= 0:
            x = info[candidate]
            span = x[1] - x[0] + 1
            features[i, 0] = top / n
            features[i, 1] = sides[candidate] / top
            features[i, 2] = excesses[candidate] / top
            features[i, 4] = span * DT
            features[i, 5] = second / n
            if top >= 4 and top / n >= .52 and (top - second) / n >= .16 and x[4] / span >= .73:
                chosen[i] = candidate
        for j in touched[:used]:
            hits[j], sides[j], excesses[j] = 0, 0., 0.
    return chosen, features


def extract_record(path, frames, candidate_pools):
    peaks, contrast, above, broad = spectral_peaks(path, frames)
    labels, n = link(peaks)
    info = describe(peaks, labels, n)
    result = []
    for boxes in candidate_pools:
        tracks, features = associate(boxes, peaks, labels, contrast, above, broad, info)
        # Strip unreferenced tracker IDs. Candidate order is untouched.
        used = np.unique(tracks[tracks >= 0])
        tracks = np.where(tracks >= 0, np.searchsorted(used, tracks), -1).astype(np.int32)
        result.append(Acoustic(tracks=tracks, features=features, summary=info[used]))
    return result


@njit(cache=True)
def interval_iou(a, b, c, d):
    return max(0., min(b, d) - max(a, c)) / max(1e-12, max(b, d)-min(a, c))


@njit(cache=True)
def geometric_groups(boxes, ranking):
    representative = np.full(len(boxes), -1, np.int32)
    indices = np.argsort(boxes[:, 0])
    starts = boxes[indices, 0]
    longest = np.max(boxes[:, 1] - boxes[:, 0]) if len(boxes) else 0.
    for i in ranking:
        if representative[i] >= 0:
            continue
        representative[i] = i
        a, b, lo, hi = boxes[i, :4]
        p, q = np.searchsorted(starts, a-longest), np.searchsorted(starts, b)
        for j in indices[p:q]:
            if representative[j] >= 0:
                continue
            c, d, low, high = boxes[j, :4]
            if interval_iou(a,b,c,d) >= .50 and interval_iou(lo,hi,low,high) >= .35:
                representative[j] = i
    return representative


@njit(cache=True)
def acoustic_groups(boxes, ranking, paths, info):
    representative = np.arange(len(boxes), dtype=np.int32)
    anchors = np.full(len(info), -1, np.int32)
    for i in ranking:
        path = paths[i]
        if path < 0:
            continue
        j = anchors[path]
        if j < 0:
            anchors[path] = i
            continue
        a,b,lo,hi = boxes[i, :4]
        c,d,low,high = boxes[j, :4]
        # A short ridge cannot merge disjoint short detections. Peak identity
        # plus overlapping bands prevents a transitive box-geometry bridge.
        x = info[path]
        if (x[1]-x[0]+1)*DT < .26 and interval_iou(a,b,c,d) < .30:
            continue
        if interval_iou(lo,hi,low,high) < .10:
            continue
        representative[i] = j
    return representative


@njit(cache=True)
def extents(boxes, representative, paths, info, frames):
    result = boxes.copy()
    counts = np.zeros(len(boxes), np.int32)
    first = boxes[:,0].copy()
    stop = boxes[:,1].copy()
    for i,j in enumerate(representative):
        counts[j] += 1
        first[j] = min(first[j], boxes[i,0])
        stop[j] = max(stop[j], boxes[i,1])
    for i in range(len(boxes)):
        if representative[i] != i or paths[i] < 0:
            continue
        p = info[paths[i]]
        lo = (p[0] - .5) * DT
        hi = (p[1] + .5) * DT
        if counts[i] == 1:
            a,b = boxes[i, :2]
            # Single-crop repair is local. Large bounds come only from
            # multiple independently proposed pieces of the same track.
            margin = min(.055, .50 * (b-a))
            if lo < a-margin or hi > b+margin or hi-lo < .55*(b-a):
                continue
        else:
            lo, hi = max(lo, first[i] - .06), min(hi, stop[i] + .06)
            if hi-lo < .70 * (boxes[i,1]-boxes[i,0]):
                continue
        result[i, 0] = max(0, round(lo * SR)) / SR
        result[i, 1] = min(frames, round(hi * SR)) / SR
        result[i, 2] = max(0., (p[2]-1.5)*HZ)
        result[i, 3] = (p[3]+1.5)*HZ
        result[i, 6] = max(result[i, 0], min(boxes[i, 6], result[i, 1]))
    return result


def variants(boxes, scores, paths, info, frames):
    ranking = np.lexsort((np.arange(len(boxes)), -scores))
    identity = np.arange(len(boxes), dtype=np.int32)
    geometry = geometric_groups(boxes, ranking)
    acoustic = acoustic_groups(boxes, ranking, paths, info)
    return (
        (boxes, identity), (boxes, geometry), (boxes, acoustic),
        (extents(boxes, acoustic, paths, info, frames), acoustic),
    )
