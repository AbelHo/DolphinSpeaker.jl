"""Independently check DRASDIC score coverage, provenance and the calibration freeze."""
import argparse
from pathlib import Path

import numpy as np

from qualification import CONFIG, GROUPS, KINDS, OUT, SPEEDS, SR, digest, prepare
from qualify import choose_speed, input_checks, read_maps, threshold_contract
from common import dump
from decoder import CUTS
from drasdic_metrics import cutoff_snapshot, minimum_duration
from scan import inference_key, path_for, read, read_score


def verify(out, phase):
    records, groups, inventory, supports = prepare(out)
    keys = input_checks(out, phase)
    if keys != set(records):
        raise ValueError(f"{phase} verification requires the full April inventory")
    freeze_path = out / "BASE_CALIBRATION.json"
    frozen = read(freeze_path)
    freeze_sha = digest(freeze_path)
    if (frozen["schema"] != "dugong-drasdic-calibration-v1"
            or frozen["code"] != threshold_contract()
            or frozen["inference_sha256"] != digest(out / "INFERENCE_FREEZE.json")
            or frozen["inputs_sha256"] != digest(out / "calibration_manifest.json")):
        raise ValueError("Frozen threshold implementation or input data changed")
    file_count = 0
    runtime = 0.
    empty = 0
    receipt_paths = set()
    archive_paths = set()
    output = {}
    for rotation in GROUPS:
        roles = CONFIG["rotations"][rotation]
        bank_group, calibration_group = roles["fit"], roles["calibration"]
        group = calibration_group if phase == "calibration" else rotation
        live = frozen["rotations"][rotation]
        if (live["group"] != calibration_group or live["supports"] != bank_group
                or {rotation, calibration_group} & set(bank_group)
                or live["chosen"] != choose_speed(live["arms"])
                or live["minimum_seconds"] != minimum_duration(supports[rotation])):
            raise ValueError(f"Calibration role or selection changed in rotation {rotation}")
        for kind, prompts in supports[rotation].items():
            if len(prompts) != 5 or len({p.key for p in prompts}) != 5 or {p.group for p in prompts} - set(bank_group):
                raise ValueError(f"Support ownership or count changed in {rotation}/{kind}")
        output[rotation] = dict(support_groups=bank_group, calibration_group=calibration_group, held_group=rotation,
                                selected_speed=live["chosen"], speeds={})
        for speed in SPEEDS:
            arm = live["arms"][str(speed)]
            maps = read_maps(out / arm["maps"], arm["map_sha256"])
            if any(not np.isfinite(m).all() or not (m[:-1] <= m[1:]).all() for m in maps):
                raise ValueError(f"Invalid percentile distribution {rotation}/{speed}")
            if [p["cut"] for p in arm["grid"]] != [None, *CUTS]:
                raise ValueError(f"Calibrated cut grid changed at {rotation}/{speed}")
            picked = cutoff_snapshot(arm["grid"], live["comparator"]["hits"])
            if arm["target_hits"] != live["comparator"]["hits"] or any(
                    picked[p] != arm[p] for p in ("f2", "recall_first", "recall_match")):
                raise ValueError(f"Frozen calibration points cannot be regenerated at {rotation}/{speed}")
            source_seconds = 0.
            trace = inference_key(out, phase, rotation, group, speed)
            expected = [r.key for r in groups[group]]
            if phase == "calibration" and set(expected) != set(arm["score_sha256"]):
                raise ValueError(f"Frozen calibration file list changed at {rotation}/{speed}")
            for key in expected:
                path = path_for(out, phase, rotation, speed, key)
                entry = inventory["recordings"][key]
                value, saved = read_score(path, entry, trace)
                if phase == "calibration" and saved["archive_sha256"] != arm["score_sha256"][key]:
                    raise ValueError(f"Calibration scores differ from hashes in the freeze: {path}")
                x = value["logits"]
                cadence = (int(entry["frames"]) * speed + 959) // 960
                if list(value) != ["logits"] or x.shape != (len(KINDS), cadence) or x.dtype != np.float32 or not np.isfinite(x).all():
                    raise ValueError(f"Incorrect score coverage or values: {path}")
                if saved["recording"]["group"] != group:
                    raise ValueError(f"Wrong date group on score receipt: {path}")
                file_count += 1
                runtime += saved["elapsed_seconds"]
                source_seconds += entry["frames"] / SR
                empty += int(cadence == 0)
                archive_paths.add(path)
                receipt_paths.add(path.with_suffix(".json"))
            output[rotation]["speeds"][str(speed)] = dict(verified=len(expected), source_seconds=source_seconds,
                                                        cut=arm["f2"]["cut"], f2=arm["f2"]["metrics"]["0.3"]["f2"],
                                                        legacy_per_type_recall_match=arm["recall_match"] is not None,
                                                        recall_first=arm["recall_first"] is not None)
    score_root = out / "scores" / phase
    if (set(score_root.rglob("*.json")) != receipt_paths or set(score_root.rglob("*.npz")) != archive_paths
            or len(archive_paths) != file_count or file_count != 300 or empty != 2
            or digest(freeze_path) != freeze_sha):
        raise ValueError(f"Incorrect, duplicate or changing {phase} score coverage")
    return dict(phase=phase, verified_recording_speed_passes=file_count, verified_empty_passes=empty,
                source_hours_per_speed=sum(records[key].frames for key in keys) / SR / 3600,
                summed_scan_seconds=runtime, freeze_sha256=freeze_sha, rotations=output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("calibration", "held"))
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    result = verify(args.out, args.phase)
    destination = args.report or args.out / f"{args.phase.upper()}_VERIFICATION.json"
    dump(destination, result)
    print(f"Verified {result['verified_recording_speed_passes']} {args.phase} files/speeds, "
          f"freeze {result['freeze_sha256']}. Receipt {destination}", flush=True)


if __name__ == "__main__":
    main()
