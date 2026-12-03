"""Tiled 4 ms local and 16 ms context views on the recording's sample clock."""
from dataclasses import dataclass
from itertools import product

import numpy as np
from numba import njit
from scipy.fft import rfft
from scipy.ndimage import uniform_filter1d
import soundfile as sf

from common import FIT, SR
from corpus import PCMWindow

HOP = FIT["local_hop"]
CTX_STEP = FIT["context_hop"] // HOP
HZ = SR / 512
TIME = HOP / SR
LOCAL_T, LOCAL_F, LOCAL_C = 80, 48, 10
WIDE_T, WIDE_F, WIDE_C = 320, 32, 6
CORE = 24 * SR
HALO = 16 * SR
SCALE = 32.
LOCAL_MARGIN = 0.056
WIDE_MARGIN = FIT["context_seconds_each_side"]
WIDE_HZ = np.linspace(250, 16000, WIDE_F + 1)
HANN = {n: np.hanning(n + 1)[:-1].astype(np.float32) for n in FIT["local_windows"]}


@dataclass
class Packed:
    local: np.ndarray
    local_index: np.ndarray  # tile owner, absolute local frame, absolute frequency bin
    wide: np.ndarray
    wide_index: np.ndarray  # tile owner, absolute context frame in 4 ms units

    def subset(self, indices):
        index = np.asarray(indices, dtype=np.int64)
        return Packed(*take_tiles(self.local, self.local_index, index),
                      *take_tiles(self.wide, self.wide_index, index))

    def arrays(self):
        return dict(local=self.local, local_index=self.local_index,
                    wide=self.wide, wide_index=self.wide_index)


def take_tiles(tiles, descriptors, indices):
    # Full-file training data sorts tiles by candidate ID once before repeated sampling.
    owner = descriptors[:, 0]
    start = np.searchsorted(owner, indices)
    end = np.searchsorted(owner, indices, side="right")
    take = np.concatenate([np.arange(a, b) for a, b in zip(start, end)])
    desc = descriptors[take].copy()
    desc[:, 0] = np.repeat(np.arange(len(indices)), end - start)
    return tiles[take], desc


def tiles(first, last, length, overlap):
    if last - first <= length:
        return [first]
    count = int(np.ceil((last - first - length) / (length - overlap))) + 1
    return np.rint(np.linspace(first, last - length, count)).astype(int).tolist()


def descriptors(boxes):
    local, wide = [], []
    for i, (a, b, low, high, *_) in enumerate(boxes):
        t0, t1 = int(np.floor((a - LOCAL_MARGIN) / TIME)), int(np.ceil((b + LOCAL_MARGIN) / TIME)) + 1
        f0 = max(0, int(np.floor((low - FIT["local_margin_hz"]) / HZ)))
        f1 = min(257, int(np.ceil((high + FIT["local_margin_hz"]) / HZ)) + 1)
        local.extend((i, t, f) for t, f in product(tiles(t0, t1, LOCAL_T, 12),
                                                  tiles(f0, f1, LOCAL_F, 8)))
        t0 = int(np.floor((a - WIDE_MARGIN) / (TIME * CTX_STEP)))
        t1 = int(np.ceil((b + WIDE_MARGIN) / (TIME * CTX_STEP))) + 1
        wide.extend((i, t * CTX_STEP) for t in tiles(t0, t1, WIDE_T, 16))
    return (np.asarray(local, dtype=np.int32).reshape(-1, 3),
            np.asarray(wide, dtype=np.int32).reshape(-1, 2))


def spectrum(audio, n, frames):
    offset = (max(HANN) - n) // 2
    windows = np.lib.stride_tricks.sliding_window_view(audio[offset:], n)[::HOP][:frames]
    z = rfft(windows * HANN[n], axis=-1, workers=1)
    db = 10 * np.log10(np.maximum((z.real**2 + z.imag**2) / n**2, 1e-13))
    return db


def background(db, valid):
    count = uniform_filter1d(valid.astype(np.float32), size=251, mode="constant")
    total = uniform_filter1d(db * valid[:, None], size=251, axis=0, mode="constant")
    return db - total / np.maximum(count[:, None], 1 / 251)


def sidebands(db):
    averaged = uniform_filter1d(db, size=3, axis=1, mode="nearest")
    k = np.arange(db.shape[1])
    return db - 0.5 * (averaged[:, np.clip(k - 4, 0, k[-1])] + averaged[:, np.clip(k + 4, 0, k[-1])])


def bank(record, reader, start, stop):
    first = (start - HALO) // HOP
    last = (stop + HALO + HOP - 1) // HOP
    audio = reader.read(first * HOP - max(HANN)//2, (last-1)*HOP + max(HANN)//2)
    valid = (np.arange(first, last) * HOP >= 0) & (np.arange(first, last) * HOP < record.frames)
    raw_short = spectrum(audio, 512, last-first)
    raw_long = spectrum(audio, 1024, last-first)
    db_local = np.stack((raw_short, raw_long[:, ::2], background(raw_short, valid),
                         background(raw_long[:, ::2], valid), sidebands(raw_short),
                         sidebands(raw_long[:, ::2])), axis=0)
    long_grid = np.arange(513) * SR / 1024
    offsets = np.searchsorted(long_grid, WIDE_HZ)
    broad = raw_long[::CTX_STEP, offsets[0]:offsets[-1]]
    coarse = np.column_stack([broad[:, a-offsets[0]:b-offsets[0]].max(axis=1)
                              for a, b in zip(offsets, offsets[1:])])
    weights = valid[::CTX_STEP].astype(np.float32)
    levels = 10 * np.log10(np.mean(10 ** (broad / 10), axis=1))
    smooth_total = uniform_filter1d(coarse * weights[:, None], size=63, axis=0, mode="constant")
    smooth_count = uniform_filter1d(weights, size=63, mode="constant")
    bg = coarse - smooth_total / np.maximum(smooth_count[:, None], 1 / 63)
    return db_local, np.stack((coarse, bg, np.broadcast_to(levels[:, None], coarse.shape))), first


@njit(cache=True, inline="always")
def q(x):
    return np.int8(min(127., max(-127., x)))


@njit(cache=True, nogil=True)
def gather_local(bank, first, boxes, desc, sample_count):
    x = np.zeros((len(desc), LOCAL_C, LOCAL_T, LOCAL_F), np.int8)
    for i in range(len(desc)):
        idx, origin, pitch = desc[i]
        a, b, low, high = boxes[idx, :4]
        extent = max(b - a, .04)
        for t in range(LOCAL_T):
            frame = origin + t
            relative = frame - first
            second = frame * TIME
            if not 0 <= frame * HOP < sample_count or not 0 <= relative < bank.shape[1]:
                continue
            if not a - LOCAL_MARGIN - TIME <= second <= b + LOCAL_MARGIN + TIME:
                continue
            for f in range(LOCAL_F):
                k = pitch + f
                hz = k * HZ
                if k >= bank.shape[2] or not low - 400 - HZ <= hz <= high + 400 + HZ:
                    continue
                for c in range(6):
                    db = bank[c, relative, k]
                    x[i, c, t, f] = q((db + 75.) * 1.3 if c < 2 else db * 4.)
                x[i, 6, t, f] = 32 if a <= second <= b and low <= hz <= high else 0
                x[i, 7, t, f] = q(32 * (second - (a + b) / 2) / extent)
                x[i, 8, t, f] = q(32 * hz / 16000.)
                x[i, 9, t, f] = 32
    return x


@njit(cache=True, nogil=True)
def gather_wide(bank, first, boxes, desc, sample_count):
    x = np.zeros((len(desc), WIDE_C, WIDE_T, WIDE_F), np.int8)
    for i in range(len(desc)):
        idx, origin = desc[i]
        a, b, low, high = boxes[idx, :4]
        for t in range(WIDE_T):
            frame = origin + t * CTX_STEP
            relative = (frame - first) // CTX_STEP
            second = frame * TIME
            if not 0 <= frame * HOP < sample_count or not 0 <= relative < bank.shape[1]:
                continue
            if not a - WIDE_MARGIN - TIME*CTX_STEP <= second <= b + WIDE_MARGIN + TIME*CTX_STEP:
                continue
            for f in range(WIDE_F):
                x[i, 0, t, f] = q((bank[0, relative, f] + 75.) * 1.3)
                x[i, 1, t, f] = q(bank[1, relative, f] * 4.)
                x[i, 2, t, f] = q((bank[2, relative, f] + 75.) * 1.3)
                hz0 = 250. + (16000. - 250.) / WIDE_F * f
                hz1 = 250. + (16000. - 250.) / WIDE_F * (f+1)
                x[i, 3, t, f] = 32 if a <= second <= b and hz1 >= low and hz0 <= high else 0
                x[i, 4, t, f] = q(32. * (second - (a + b) / 2) / max(b - a + 4., .04))
                x[i, 5, t, f] = 32
    return x


def view_batches(record, region, boxes, batch=96, core=CORE):
    if not len(boxes):
        return
    if core % (HOP * CTX_STEP):
        raise ValueError("Context and core must share the sample grid")
    order = np.argsort(boxes[:, 6], kind="stable")
    centers = np.rint(boxes[order, 6] * SR).astype(np.int64)
    if not (0 <= centers.min() <= centers.max() <= record.frames):
        raise ValueError(f"Invalid candidate centers for {record.key}")
    centers = np.minimum(centers, record.frames - 1)
    stream_context = sf.SoundFile(record.path) if record.pcm is None else None
    try:
        reader = PCMWindow(record, region, stream_context)
        for start in range(0, region.end, core):
            stop = min(region.end, start + core)
            left, right = np.searchsorted(centers, [start, stop])
            if left == right:
                continue
            local_bank, wide_bank, first = bank(record, reader, start, stop)
            if first % CTX_STEP:
                raise ValueError("Context STFT grid shifted off whole-file origin")
            for begin in range(left, right, batch):
                indices = order[begin:min(right, begin+batch)]
                batch_boxes = boxes[indices]
                local, wide = descriptors(batch_boxes)
                yield indices, Packed(
                    gather_local(local_bank, first, batch_boxes, local, record.frames), local,
                    gather_wide(wide_bank, first, batch_boxes, wide, record.frames), wide)
    finally:
        if stream_context is not None:
            stream_context.close()


def concatenate(parts):
    def merge(kind, key):
        tiles = np.concatenate([getattr(p, kind) for p in parts])
        desc = np.concatenate([getattr(p, key) for p in parts])
        order = np.argsort(desc[:, 0], kind="stable")
        return tiles[order], desc[order]

    return Packed(*merge("local", "local_index"), *merge("wide", "wide_index"))


def training_views(record, region, boxes):
    parts = []
    for indices, view in view_batches(record, region, boxes):
        view.local_index[:, 0] = indices[view.local_index[:, 0]]
        view.wide_index[:, 0] = indices[view.wide_index[:, 0]]
        parts.append(view)
    if not parts:
        return None
    return concatenate(parts)
