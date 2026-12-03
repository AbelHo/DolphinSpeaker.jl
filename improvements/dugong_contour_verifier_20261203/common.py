"""Shared configuration, April inventory, and provenance receipts."""
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "dugong_chirp_trill_20261201"
ARTIFACTS = HERE / "artifacts"
sys.path.append(str(OLD))
sys.path.append(str(OLD / "precision_followup"))

from corpus import APRIL, APRIL_FOLDS, KINDS, ROOT, SR, TABLES, full
from scoring import digest, dump
from training import atomic_npz

PROTOCOL = HERE / "protocol.json"
CONFIG = json.loads(PROTOCOL.read_text())
PEAK = CONFIG["generator"]["peak_floor"]
FIT = CONFIG["verifier"]
GROUPS = tuple(CONFIG["groups"])
assert tuple(map(tuple, CONFIG["groups"].values())) == APRIL_FOLDS


def receipt(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def verify_or_write(path, expected):
    if path.exists():
        if json.loads(path.read_text()) != expected:
            raise ValueError(f"Receipt mismatch at {path}. Use a separate output for a changed input or recipe.")
    else:
        dump(path, expected)


def pcm_fingerprint(path):
    """FLAC STREAMINFO stores the MD5 of decoded PCM. Require it for real April files."""
    with path.open("rb") as stream:
        head = stream.read(42)
    if head[:4] != b"fLaC" or head[4] & 127 or int.from_bytes(head[5:8], "big") != 34:
        raise ValueError(f"Missing FLAC STREAMINFO in {path}")
    checksum = head[26:42]
    if checksum == bytes(16):
        raise ValueError(f"FLAC lacks a PCM digest: {path}")
    return checksum.hex()


def sample_round(samples, frames):
    """Round decoded boundaries and centers to the original sample grid."""
    import numpy as np
    rows = samples.copy()
    rows[:, [0, 1, 6]] = np.rint(rows[:, [0, 1, 6]] * SR).clip(0, frames) / SR
    valid = (rows[:, 1] > rows[:, 0]) & (rows[:, 3] > rows[:, 2])
    return rows[valid]


def april(output):
    records, regions, audit = full(APRIL)
    by_group = defaultdict(list)
    identities = {}
    unique_pcm = {}
    labels = []
    for region in sorted(regions, key=lambda x: x.key):
        record = records[region.key]
        group = GROUPS[region.fold]
        by_group[group].append(region)
        stat = record.path.stat()
        pcm = pcm_fingerprint(record.path) if record.frames else None
        if pcm is not None and pcm in unique_pcm:
            previous = unique_pcm[pcm]
            raise ValueError(f"Duplicate decoded PCM: {previous} and {region.key}")
        if pcm is not None:
            unique_pcm[pcm] = region.key
        identities[region.key] = dict(group=group, frames=record.frames, bytes=stat.st_size,
                                      pcm_md5=pcm, modified_ns=stat.st_mtime_ns)
        for label in record.labels:
            labels.append(dict(recording=record.key, group=group, table=TABLES[record.path.parent.name],
                               selection=label.selection, disposition=label.kind,
                               start_sample=round(label.start * SR), stop_sample=round(label.end * SR),
                               low_hz=label.low, high_hz=label.high, faint=label.faint, note=label.note))
    tally = Counter(x.kind for item in records.values() for x in item.targets)
    assert tally == {"chirp": 834, "trill": 240} and len(regions) == 150 and len(unique_pcm) == 149
    inventory = dict(recordings=identities, annotation_tables={
        folder: digest(ROOT / folder / TABLES[folder]) for folder in APRIL})
    verify_or_write(output / "inventory.json", inventory)
    verify_or_write(output / "splits.json", dict(groups=CONFIG["groups"], rotations=CONFIG["rotations"],
                    final=CONFIG["final"], inventory_sha256=receipt(inventory), duplicates=0,
                    boundary="whole recording; no FFT, context, donor, or jitter raw support outside the source file"))
    verify_or_write(output / "annotations.json", labels)
    verify_or_write(output / "coverage.json", audit)
    return records, dict(by_group), inventory


def allowed(ancestry, fit, excluded):
    if not set(ancestry) <= set(fit) or set(ancestry) & set(excluded):
        raise ValueError(f"Forbidden lineage {ancestry}; fit={fit}, excluded={excluded}")


def generator_source():
    return {name: digest(OLD / name) for name in ("corpus.py", "detector.py", "training.py")}


def proposal_source():
    return {"common.py": digest(HERE / "common.py"), **generator_source()}
