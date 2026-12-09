"""Checkpoint label-free path features for both archived April proposal roles."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
import json
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from assemble import METHODS, NAMES, extract_record
from common import (ARTIFACTS, CONFIG, GROUPS, PROTOCOL, ROOT, SR, atomic_npz,
                    april, digest, receipt, verify_or_write)
from run_job import log_error

TAGS = ("box-only", "raven-20261209-corrected")
FLOOR = .075
OUT = ARTIFACTS / HERE.name


def read(path):
    return json.loads(path.read_text())


@dataclass(frozen=True)
class Saved:
    root: Path
    rotation: str
    group: str
    key: str

    @property
    def split(self):
        return CONFIG["rotations"][self.rotation]

    @property
    def proposal(self):
        return self.root/"generators"/self.split["fit"]/"proposals"/self.group/f"{self.key}.npz"

    def analysis(self, tag):
        return self.root/"verifiers"/tag/f"floor-{FLOOR:g}"/self.rotation

    def score(self, tag):
        return self.analysis(tag)/"scores"/self.group/f"{self.key}.npz"

    def calibration(self, tag):
        return self.analysis(tag)/"calibration.json"


def cached_path(out, saved):
    return out/"acoustics"/saved.rotation/saved.key.replace("/", "__").replace(".flac", ".npz")


def pool(saved, identity):
    if read(saved.proposal.with_suffix(".input.json")) != identity:
        raise ValueError(f"Proposal input changed for {saved}")
    with np.load(saved.proposal, allow_pickle=False) as data:
        reduced = data["reduced"]
    return reduced[reduced[:, 4] >= FLOOR]


def source_hashes():
    return {p.name: digest(p) for p in (HERE/"assemble.py", HERE/"cache.py", HERE/"PROTOCOL.md")}


def assembly_freeze(artifacts, out, inventory):
    calibrated = {}
    for rotation, roles in CONFIG["rotations"].items():
        if rotation in roles["fit"] or roles["calibration"] in roles["fit"]:
            raise ValueError("Rotation roles overlap")
        s = Saved(artifacts, rotation, rotation, "")
        calibrated[rotation] = {}
        for tag in TAGS:
            path = s.calibration(tag)
            model = s.analysis(tag)/"models.json"
            c = read(path)
            if (c["target"] != roles["calibration"] or c["model_manifest_sha256"] != digest(model)):
                raise ValueError(f"Calibration lineage does not match {rotation}/{tag}")
            calibrated[rotation][tag] = dict(sha256=digest(path), model_sha256=digest(model),
                selected=c["selected"], f2=c["arms"][c["selected"]]["cutoffs"]["f2"])
    spec = dict(schema="dugong-assembly-freeze-v1", sources=source_hashes(), archive_protocol=digest(PROTOCOL),
                floor=FLOOR, methods=list(METHODS), feature_names=list(NAMES), roles=CONFIG["rotations"],
                calibration_inputs=calibrated, inventory_sha256=receipt(inventory))
    verify_or_write(out/"INFERENCE_FREEZE.json", spec)
    return digest(out/"INFERENCE_FREEZE.json")


def feature_job(artifacts, out, key, identity, freeze_hash):
    start = time.monotonic()
    group = identity["group"]
    calibrating = next(g for g in GROUPS if CONFIG["rotations"][g]["calibration"] == group)
    needs = []
    try:
        for rotation in (group, calibrating):
            saved = Saved(artifacts, rotation, group, key)
            path = cached_path(out, saved)
            expected = dict(proposal_sha256=digest(saved.proposal), inference_sha256=freeze_hash,
                            recording=identity, feature_names=list(NAMES))
            meta = path.with_suffix(".json")
            if meta.exists() and path.exists():
                actual = read(meta)
                if actual == dict(expected, arrays_sha256=digest(path)):
                    continue
                raise ValueError(f"Acoustic checkpoint inputs or outputs changed for {saved}")
            needs.append((saved, path, meta, expected))
        if not needs:
            return key, identity["frames"], 0, 0.
        pair = [pool(saved, identity) for saved, _, _, _ in needs]
        acoustics = extract_record(ROOT/key, identity["frames"], pair)
        for (_, path, meta, expected), info in zip(needs, acoustics, strict=True):
            path.parent.mkdir(parents=True, exist_ok=True)
            atomic_npz(path, tracks=info.tracks, features=info.features, summary=info.summary)
            verify_or_write(meta, dict(expected, arrays_sha256=digest(path)))
        return key, identity["frames"], len(needs), time.monotonic()-start
    except Exception as error:
        log_error("dugong assembly acoustic checkpoint", error, recording=key, group=group,
                  roles=[group, calibrating], output=str(out))
        raise


def run(artifacts, out, workers, selected=None):
    _, _, inventory = april(artifacts)
    freeze_hash = assembly_freeze(artifacts, out, inventory)
    active = {key: item for key, item in inventory["recordings"].items() if selected is None or key in selected}
    if not active or (selected is not None and set(active) != set(selected)):
        raise ValueError("Unknown or empty April recording selection")
    start = time.monotonic()
    counts, exposure = 0, 0
    with ProcessPoolExecutor(max_workers=workers) as executor:
        futures = [executor.submit(feature_job, artifacts, out, key, item, freeze_hash)
                   for key,item in active.items()]
        for i, future in enumerate(as_completed(futures), 1):
            key, frames, written, seconds = future.result()
            counts += written
            exposure += frames
            print(f"{i}/{len(active)} {key} {frames/SR:.2f}s {written} roles written in {seconds:.2f}s", flush=True)
    print(f"acoustic cache verified for {len(active)} files {exposure/SR/3600:.5f} h; "
          f"{counts} new roles in {time.monotonic()-start:.2f}s", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    p.add_argument("--output", type=Path, default=OUT)
    p.add_argument("--workers", type=int, default=5)
    p.add_argument("--recording", action="append")
    args = p.parse_args()
    try:
        run(args.artifacts, args.output, args.workers, args.recording)
    except Exception as error:
        log_error("dugong assembly cache coordinator", error, output=str(args.output), recordings=args.recording)
        raise


if __name__ == "__main__":
    main()
