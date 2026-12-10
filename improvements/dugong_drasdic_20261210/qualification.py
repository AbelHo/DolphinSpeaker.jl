"""April inventory, independently owned prompts, and exact source time transforms."""
from collections import Counter
from dataclasses import asdict, dataclass
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "artifacts"
CONTOUR = HERE.parent / "dugong_contour_verifier_20261203"
VENDOR = HERE / "vendor" / "drasdic_api"
REPO = HERE.parents[1]
sys.path[:0] = [str(CONTOUR), str(VENDOR)]
from common import CONFIG, GROUPS, KINDS, SR, april, digest, receipt, verify_or_write

SEED = 20261210
REVISION = "2c5a4ae51db093142f2c9b9852e9f1cb98c87c8a"
WEIGHT_SHA = "446140a40ad1893b4bc6da1f0a37b65a0418299717b3f8a195d3a53e7885f91e"
CONFIG_SHA = "8ba00f752562f84130bbf442627ef9b5be96a1e16cf4aba2b238ba458a352e98"
PILOT = "D1_080426/20260411_020000.flac"
PILOT_ROTATION = "D"
SPEEDS = (1, 2)  # Model seconds per original second.
MODEL_SR = 16000
MODEL_HOP = 320


@dataclass(frozen=True)
class Prompt:
    key: str
    group: str
    kind: str
    selection: str
    start: int
    stop: int
    low: float
    high: float
    faint: bool

    def context(self, stretch):
        # Align the model grid to the recording grid, including negative context limits.
        start = (self.start - 10 * SR // stretch) // 3 * 3
        return start, start + 30 * SR // stretch


def stable(text):
    return sha256(f"{SEED}:{text}".encode()).hexdigest()


def clean(record, target):
    lower, upper = target.start - 10, target.start + 20
    return all(other is target or other.kind != target.kind or other.end <= lower or other.start >= upper
               for other in record.targets)


def diverse(candidates, shots=5):
    """Greedy farthest-first in duration and band, with conservative source preferences."""
    remaining = set(candidates)
    chosen = []

    def distance(left, right):
        da = np.log((left.stop - left.start) / (right.stop - right.start))
        df = np.log(max(100., left.low + left.high) / max(100., right.low + right.high))
        return float(np.hypot(da, df))

    groups = Counter(item.group for item in candidates)
    while remaining and len(chosen) < shots:
        distinct = {x.key for x in chosen}
        used_groups = {x.group for x in chosen}

        def preference(item):
            return (item.key in distinct, item.faint, item.group in used_groups,
                    -min((distance(item, existing) for existing in chosen if existing.key != item.key), default=0.),
                    -groups[item.group] if not chosen else 0,
                    stable(f"{item.key}:{item.selection}"))

        winner = min(remaining, key=preference)
        remaining.remove(winner)
        chosen.append(winner)
    if not chosen:
        raise ValueError("No eligible positive prompt")
    return chosen


def prepare(out=OUT, exclude=()):
    records, groups, inventory = april(out / "corpus")
    blocked = set(exclude)
    by_rotation = {}
    for rotation, roles in CONFIG["rotations"].items():
        allowed = set(roles["fit"])
        assert not allowed & {rotation, roles["calibration"]}
        options = {kind: [] for kind in KINDS}
        for group in sorted(allowed):
            for region in groups[group]:
                record = records[region.key]
                if record.key in blocked:
                    continue
                for target in record.targets:
                    a, b = round(target.start * SR), round(target.end * SR)
                    if b > a and clean(record, target):
                        options[target.kind].append(Prompt(record.key, group, target.kind, str(target.selection),
                                                           a, b, target.low, target.high, target.faint))
        by_rotation[rotation] = {kind: diverse(candidates) for kind, candidates in options.items()}
    traces = {rotation: {kind: [{**asdict(p), "source_pcm": inventory["recordings"][p.key]["pcm_md5"],
                                "contexts": {str(speed): list(p.context(speed)) for speed in SPEEDS}} for p in prompts]
                         for kind, prompts in streams.items()} for rotation, streams in by_rotation.items()}
    verify_or_write(out / "SUPPORT_FREEZE.json", dict(seed=SEED, inventory_sha256=receipt(inventory),
                    inputs={name: digest(HERE / name) for name in ("PROTOCOL.md", "qualification.py")},
                    excluded=sorted(blocked), supports=traces))
    return records, groups, inventory, by_rotation


def screen(groups, records, exclude=()):
    """Hash-sample complete files while representing each date and collection folder."""
    cells = {}
    for group in GROUPS:
        for region in groups[group]:
            record = records[region.key]
            if record.frames and record.key not in exclude:
                cell = (group, record.path.parent.name, record.path.stem[:8])
                cells.setdefault(cell, []).append(record.key)
    picked = {key for keys in cells.values() for key in sorted(keys, key=stable)[:2]}
    return sorted(picked)
