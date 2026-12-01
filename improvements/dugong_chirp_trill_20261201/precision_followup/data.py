"""April-only inputs and recording-level ownership for the precision follow-up."""
from dataclasses import dataclass
from pathlib import Path
import sys

import numpy as np
from numba import njit

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
sys.path.insert(0, str(RESEARCH))

from corpus import APRIL, APRIL_FOLDS, SR, full
from event import intervals, match
from experiment import APRIL_ROOT, EXPECTED
from scoring import digest
from training import saved_rows

BASE = APRIL_ROOT / "mining"
FLOOR = 0.075
IOU = 0.30
NEAR_SECONDS = 0.25
KIND = ("chirp", "trill")
META = ("cnn_score", "low_hz", "high_hz", "mid_hz", "width_hz", "duration_s", "head", "subtype")
SEED = 740213


@dataclass
class AudioFile:
    recording: object
    region: object

    @property
    def key(self):
        return self.region.key

    @property
    def fold(self):
        return self.region.fold

    @property
    def truth(self):
        return self.recording.targets

    @property
    def basename(self):
        return self.key.replace("/", "_")


def april_files():
    from collections import Counter
    records, regions, _ = full(APRIL)
    assert len(regions) == 150
    assert Counter(x.kind for r in records.values() for x in r.targets) == EXPECTED
    assert {r.fold for r in regions} == set(range(len(APRIL_FOLDS)))
    return [AudioFile(records[r.key], r) for r in regions]


def source_path(item, fold, phase):
    if phase == "base":
        role = "base_held" if item.fold == fold else "mining"
    elif phase == "published" and item.fold == fold:
        role = "mined_held"
    else:
        raise ValueError(f"Invalid {fold=}, {phase=} for {item.key}")
    root = BASE / f"fold{fold+1}" / role
    return root / item.basename / f"{item.region.start}-{item.region.end}.npz"


def rows(item, fold, phase="base", floor=FLOOR):
    path = source_path(item, fold, phase)
    if not item.region.end and phase == "base" and item.fold != fold:
        assert not path.exists()  # Mining skipped the verified empty recording.
        return np.empty((0, 8), dtype=np.float64)
    with np.load(path, allow_pickle=False) as data:
        selected = data["reduced"]
    return selected[selected[:, 4] >= floor]


def receipt(item, fold):
    path = source_path(item, fold, "base")
    return digest(path) if path.exists() else "verified-empty"


def file_name(item, fold):
    return f"fold{fold+1}/{item.basename}.npz"


def metadata(boxes):
    a, b, lo, hi, confidence, subtype, _, head = boxes.T
    return np.column_stack((confidence, lo, hi, (lo + hi) / 2, hi - lo, b - a, head, subtype)).astype(np.float32)


def prediction_hits(item, boxes, iou=IOU):
    matches = match(intervals(item.truth), boxes[:, :2], threshold=iou)
    hit = np.full(len(boxes), -1, dtype=np.int32)
    for target, j, _ in matches:
        hit[j] = target
    return hit


@njit(cache=True)
def target_map(boxes, truth, margin=NEAR_SECONDS):
    """Return timing-near, eligible, and strongest joint time/frequency assignments."""
    near = np.zeros(len(boxes), np.bool_)
    eligible = np.zeros(len(boxes), np.bool_)
    target = np.full(len(boxes), -1, np.int32)
    for j, row in enumerate(boxes):
        a, b, low, high = row[:4]
        best_iou = 0.
        for i, label in enumerate(truth):
            t0, t1, f0, f1 = label[:4]
            elapsed = min(t1, b) - max(t0, a)
            if elapsed < -margin:
                continue
            near[j] = True
            tiou = elapsed / max(1e-12, max(t1, b) - min(t0, a))
            if tiou < 0.30:
                continue
            eligible[j] = True
            fiou = (min(f1, high)-max(f0, low)) / max(1e-12, max(f1, high)-min(f0, low))
            if fiou >= 0.10 and tiou > best_iou:
                best_iou = tiou
                target[j] = i
    return near, eligible, target


def boxes_of(labels):
    return np.asarray([[x.start, x.end, x.low, x.high] for x in labels], dtype=np.float64).reshape(-1, 4)


def subgroups(item):
    """Target strata for diagnostics only. Isolation uses an annotated ±10 s window."""
    truth = item.truth
    centers = np.asarray([(x.start + x.end) / 2 for x in truth])
    nearby = np.abs(centers[:, None] - centers[None, :])
    isolated = (nearby <= 10).sum(axis=1) <= 1
    return {
        "isolated_10s": isolated,
        "high_band_midpoint_ge8khz": np.array([(x.low + x.high) / 2 >= 8000 for x in truth], dtype=bool),
        "faint": np.array([x.faint for x in truth], dtype=bool),
    }
