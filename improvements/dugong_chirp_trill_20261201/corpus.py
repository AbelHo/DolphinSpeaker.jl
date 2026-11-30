"""Audio partitioning on the file sample grid, with Raven label provenance."""
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import math
from pathlib import Path, PureWindowsPath
import subprocess
import sys

import numpy as np
import soundfile as sf

from run_job import log_error

HERE = Path(__file__).resolve().parent
RIDGE = HERE.parent / "tonal_ridge_20261128"
sys.path.append(str(RIDGE))
from labels import Label, TABLES, TARGETS as RIDGE_TARGETS, classify, load as load_ridge
from batch import ROOT

SR = 48000
HOP = 192
ALIGN = 4 * HOP
CONTEXT = 8 * SR
PILOT = "20260411_020000.flac"
APRIL = ("D1_080426", "D1_120426")
JUNE = "D1_180626"
KINDS = ("chirp", "trill")
PILOT_FOLDS = ((1, 4), (6, 8), (2, 3, 5, 7))
APRIL_FOLDS = ((8, 15), (9, 14), (10, 13), (11, 12))
UNKNOWN_FRAMES = (1 << 63) - 1


@dataclass
class Recording:
    path: Path
    frames: int
    channels: int
    labels: list
    pcm: np.ndarray | None = None

    @property
    def key(self):
        return self.path.parent.name + "/" + self.path.name

    @property
    def targets(self):
        return [label for label in self.labels if label.kind in KINDS]


@dataclass(frozen=True)
class Region:
    key: str
    start: int
    end: int
    fold: int

    def contains(self, sample):
        return self.start <= sample < self.end


def center(label):
    return (label.start + label.end) * (SR / 2)


def pilot():
    directory = ROOT / APRIL[0]
    path = directory / PILOT
    with (directory / TABLES[APRIL[0]]).open(encoding="utf-8-sig", newline="") as stream:
        rows = [row for row in csv.DictReader(stream, delimiter="\t")
                if PureWindowsPath(row["Begin File"]).name == PILOT]
    info = sf.info(path)
    assert (info.frames, info.samplerate, info.channels) == (3000 * SR, SR, 1)
    labels = {}
    for row in rows:
        note = row["Notes"].strip()
        kind, faint = classify(note)
        start = max(0, float(row["File Offset (s)"]))
        end = start + (float(row["End Time (s)"]) - float(row["Begin Time (s)"]))
        low, high = float(row["Low Freq (Hz)"]), float(row["High Freq (Hz)"])
        if end == start and kind == "checkpoint":
            continue  # The existing loader does not treat a cursor as an interval.
        assert start < end <= info.frames / SR, row
        identity = (round(start, 4), round(end, 4), round(low, 1), round(high, 1))
        previous = labels.get(identity)
        if previous and (kind not in RIDGE_TARGETS or previous.kind in RIDGE_TARGETS):
            continue
        labels[identity] = Label(PILOT, row["Selection"], start, end, low, high, kind, faint, note)
    record = Recording(path, info.frames, info.channels, list(labels.values()))
    bouts = []
    last_end = -math.inf
    for label in sorted(record.targets, key=lambda x: x.start):
        if label.start - last_end > 30:
            bouts.append([])
        bouts[-1].append(label)
        last_end = max(last_end, label.end)
    assert len(bouts) == 8
    owners = {number: fold for fold, numbers in enumerate(PILOT_FOLDS) for number in numbers}

    def aligned(time):
        return round(time * SR / ALIGN) * ALIGN

    # Protect each annotator bout with ±24 s where spacing permits. Close
    # neighboring bouts divide the gap at its midpoint.
    regions = []
    cursor = 0
    for index, bout in enumerate(bouts):
        on = bout[0].start
        off = max(x.end for x in bout)
        prev = max(x.end for x in bouts[index - 1]) if index else 0
        after = bouts[index + 1][0].start if index + 1 < len(bouts) else 3000
        start = aligned(max(on - 24, (prev + on) / 2 if index else 0))
        stop = aligned(min(off + 24, (off + after) / 2 if index + 1 < len(bouts) else 3000))
        if start > cursor:
            n = max(1, round((start - cursor) / (144 * SR)))
            edges = [cursor + round(i * (start - cursor) / (n * ALIGN)) * ALIGN for i in range(n + 1)]
            regions.extend(Region(record.key, a, b, (index + i) % 3)
                           for i, (a, b) in enumerate(zip(edges, edges[1:])) if b > a)
        regions.append(Region(record.key, start, stop, owners[index + 1]))
        cursor = stop
    if cursor < info.frames:
        regions.append(Region(record.key, cursor, info.frames, 2))
    regions = merge(regions)
    assert regions[0].start == 0 and regions[-1].end == record.frames
    assert all(a.end == b.start for a, b in zip(regions, regions[1:]))
    for i, expected in enumerate(((104, 2), (105, 5), (104, 1))):
        counts = Counter(label.kind for label in record.targets
                         if any(r.fold == i and r.contains(center(label)) for r in regions))
        assert tuple(counts[kind] for kind in KINDS) == expected, counts
    return {record.key: record}, regions, bouts


def merge(regions):
    merged = []
    for r in regions:
        if merged and merged[-1].end == r.start and (merged[-1].key, merged[-1].fold) == (r.key, r.fold):
            previous = merged.pop()
            r = Region(r.key, previous.start, r.end, r.fold)
        merged.append(r)
    return merged


def training_regions(regions, folds):
    held = [r for r in regions if r.fold not in folds]
    all_train = merge(Region(r.key, r.start, r.end, 0) for r in regions if r.fold in folds)
    trimmed = []
    for r in all_train:
        a = r.start + (CONTEXT if any(h.key == r.key and h.end == r.start for h in held) else 0)
        b = r.end - (CONTEXT if any(h.key == r.key and h.start == r.end for h in held) else 0)
        if b > a:
            trimmed.append(Region(r.key, a, b, 0))
    for r in trimmed:
        assert all(h.key != r.key or r.end <= h.start - CONTEXT or h.end + CONTEXT <= r.start for h in held)
    return trimmed


def full(folders):
    from audio_compat import install
    install()
    records, regions, coverage = {}, [], {}
    for folder in folders:
        headers, labels, audit = load_ridge(folder)
        coverage[folder] = audit
        for name, meta in headers.items():
            if meta["sample_rate"] != SR or meta["channels"] != 1:
                raise ValueError(f"Unexpected recording format: {folder}/{name}: {meta}")
            record = Recording(ROOT / folder / name, meta["frames"], meta["channels"], labels[name])
            records[record.key] = record
            fold = -1 if folder == JUNE else next(
                i for i, days in enumerate(APRIL_FOLDS) if int(name[6:8]) in days)
            regions.append(Region(record.key, 0, record.frames, fold))
    return records, regions, coverage


def read(record, start, stop, region, source=None):
    """Read permitted raw support only, with zeros beyond its boundaries."""
    assert record.key == region.key and start < stop
    a, b = max(start, region.start), min(stop, region.end)
    out = np.zeros(stop - start, dtype=np.float32)
    if b <= a:
        return out
    if record.pcm is not None:
        out[a - start:b - start] = record.pcm[a:b]
    else:
        if source is None:
            with sf.SoundFile(record.path) as stream:
                return read(record, start, stop, region, stream)
        source.seek(a)
        got = source.read(b - a, dtype="float32")
        if len(got) != b - a:
            raise IOError(f"{record.key}: requested {a}:{b}, read {len(got)} samples")
        out[a - start:b - start] = got
    return out


class PCMWindow:
    """Reuse adjacent scan cores' raw overlap with bounded memory."""

    def __init__(self, record, region, source):
        self.record = record
        self.region = region
        self.source = source
        self.start = 0
        self.stop = 0
        self.buffer = None

    def read(self, start, stop):
        if self.buffer is not None and self.start <= start < self.stop < stop:
            tail = read(self.record, self.stop, stop, self.region, self.source)
            samples = np.concatenate((self.buffer[start - self.start:], tail))
        else:
            samples = read(self.record, start, stop, self.region, self.source)
        self.start, self.stop, self.buffer = start, stop, samples
        return samples


if __name__ == "__main__":
    records, regions, bouts = pilot()
    for index, bout in enumerate(bouts, 1):
        print(index, bout[0].start, max(x.end for x in bout), Counter(x.kind for x in bout))
    for fold in range(3):
        training = training_regions(regions, {fold})
        selected = [x for x in next(iter(records.values())).targets if any(r.contains(center(x)) for r in training)]
        print("train", fold, Counter(x.kind for x in selected), sum(r.end - r.start for r in training) / SR)
