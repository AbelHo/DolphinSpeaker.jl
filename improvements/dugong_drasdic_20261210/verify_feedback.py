"""Verify chronological ownership, local calibration, and unchanged per-prompt scores."""
import argparse
from pathlib import Path

import numpy as np

from qualification import KINDS, OUT, SPEEDS, SR, digest
from common import dump
from feedback import bank, setup
from qualify import choose_speed, read_maps
from drasdic_metrics import cutoff_snapshot, minimum_duration
from scan import read, read_score


def verify(out):
    work, _, records, inventory, panel, prompts, additions = setup(out)
    feedback_path = work / "FEEDBACK_FREEZE.json"
    cal_path = work / "LOCAL_CALIBRATION.json"
    results_path = work / "LOCAL_RESULTS.json"
    cal_sha = digest(cal_path)
    panel_freeze = read(feedback_path)
    freeze_sha = digest(feedback_path)
    cal = read(cal_path)
    result = read(results_path)
    selected = choose_speed(cal["arms"])
    if (cal["feedback_sha256"] != freeze_sha or result["calibration_sha256"] != cal_sha
            or cal["chosen"] != selected or result["chosen_speed"] != selected
            or cal["minimum_seconds"] != minimum_duration(prompts)):
        raise ValueError("Feedback model, cutoff, and results receipts disagree")

    source, calibration, query = (set(panel_freeze[f"{name}_keys"]) for name in ("source", "calibration", "query"))
    correction = {prompt.key for _, prompt in additions}
    chronology = [[records[key].path.stem for key in cohort] for cohort in (source, calibration, correction, query)]
    if any(max(earlier) >= min(later) for earlier, later in zip(chronology[:-1], chronology[1:], strict=True)):
        raise ValueError("A later role precedes its source, calibration or correction cohort")
    if (len(query), len(calibration), len(source), len(correction)) != (51, 11, 62, 4):
        raise ValueError("The fixed panel file counts changed")

    exposure = {}
    expected_paths = set()
    for role, keys, speeds, details, use_cal_sha in (
        ("calibration", calibration, SPEEDS, (), None), ("query", query, [selected], additions, cal_sha),
    ):
        all_shots, lineage = bank(prompts, details)
        lineage = list(map(list, lineage))
        if {p.key for p, _ in all_shots} & keys or (role == "calibration" and {p.key for p, _ in all_shots} - source):
            raise ValueError(f"Support prompt leaked into the {role} cohort")
        for speed in speeds:
            arm = cal["arms"][str(speed)]
            score_hashes = arm["score_sha256"] if role == "calibration" else result["query_sha256"]
            if set(score_hashes) != keys:
                raise ValueError(f"Wrong {role} recording list")
            point = cutoff_snapshot(arm["grid"])
            maps = read_maps(work / arm["maps"], arm["map_sha256"])
            if any(arm[k] != point[k] for k in ("f2", "recall_first")) or any(
                    not np.isfinite(m).all() or not (m[:-1] <= m[1:]).all() for m in maps):
                raise ValueError("Local source-only calibration cannot be reproduced")
            trace = dict(freeze_sha256=freeze_sha, role=role, stretch=speed, lineage=lineage, calibration_sha256=use_cal_sha)
            elapsed = 0.
            bytes_read = 0
            for key in sorted(keys):
                path = work / "scores" / role / f"speed-{speed}" / f"{key}.npz"
                arrays, receipt = read_score(path, inventory["recordings"][key], trace)
                field = "logits" if role == "calibration" else "per_prompt"
                expected_streams = len(KINDS) if role == "calibration" else len(all_shots)
                expected_frames = (records[key].frames * speed + 959) // 960
                if (list(arrays) != [field] or arrays[field].shape != (expected_streams, expected_frames)
                        or arrays[field].dtype != np.float32 or not np.isfinite(arrays[field]).all()
                        or receipt["archive_sha256"] != score_hashes[key]):
                    raise ValueError(f"Invalid coverage or cached scores in {path}")
                elapsed += receipt["elapsed_seconds"]
                bytes_read += path.stat().st_size
                expected_paths.update((path, path.with_suffix(".json")))
            exposure[f"{role}_speed_{speed}"] = dict(files=len(keys),
                frames=sum(records[key].frames for key in keys),
                empty_files=sum(records[key].frames == 0 for key in keys), elapsed_seconds=elapsed,
                scoring_prompts=len(all_shots), compressed_score_bytes=bytes_read)
    score_root = work / "scores"
    if expected_paths != set(score_root.rglob("*.npz")) | set(score_root.rglob("*.json")):
        raise ValueError("Unexpected or missing feedback score files")
    return dict(checked=exposure, panel_sha256=panel_freeze["panel_sha256"],
                source_duration_hours={name: value["frames"] / SR / 3600 for name, value in panel["exposure"].items()},
                feedback_sha256=freeze_sha, calibration_sha256=cal_sha, results_sha256=digest(results_path),
                selected_speed=selected, selected_cut=cal["arms"][str(selected)]["f2"]["cut"],
                source_support_counts={kind: len(bank) for kind, bank in prompts.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    result = verify(args.out)
    destination = args.report or args.out / "LOCAL_SCORE_VERIFICATION.json"
    dump(destination, result)
    print(f"Verified 22 source-only calibration passes and 51 held query receipts in {destination}", flush=True)


if __name__ == "__main__":
    main()
