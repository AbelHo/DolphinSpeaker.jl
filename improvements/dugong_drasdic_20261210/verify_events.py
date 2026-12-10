"""Recount exported waveform selections on the original April sample clock."""
import argparse
import csv
from pathlib import Path

import numpy as np

from qualification import KINDS, OUT, SR, digest, prepare
from qualify import input_checks
from common import dump
from drasdic_metrics import IOUS, lightweight
from scan import read


def waveform_rows(path, record, speed):
    output = []
    with path.open(newline="", encoding="utf-8") as stream:
        for i, row in enumerate(csv.DictReader(stream, delimiter="\t"), 1):
            a, b, p = [int(row[name]) for name in ("Begin Sample", "End Sample", "Score Peak Sample")]
            dt = 960 // speed
            source_a, source_b, offset = [round(float(row[name]) * SR) for name in (
                "Begin Time (s)", "End Time (s)", "File Offset (s)")]
            if ((i, "Waveform 1", "1", record.path.name, speed) != (int(row["Selection"]), row["View"], row["Channel"],
                    row["Begin File"], int(row["Model Seconds Per Source Second"]))
                    or not (0 <= a <= p < b <= record.frames)
                    or (a, b, a) != (source_a, source_b, offset)
                    or a % dt or p % dt or (b != record.frames and b % dt)
                    or "Low Freq (Hz)" in row or "High Freq (Hz)" in row):
                raise ValueError(f"Raven sample clock or waveform schema changed in {path} row {i}")
            prob = float(row["Peak Probability"])
            rank = float(row["Rank Score"])
            if not 0. <= prob <= 1. or not 0. <= rank <= 1.:
                raise ValueError(f"Invalid DRASDIC review score in {path} row {i}")
            output.append((a/SR, b/SR, 0., 0., prob, KINDS.index(row["Prompt Type"]), p/SR, speed))
    result = np.array(output, dtype=np.float64).reshape(-1, 8)
    if len(set(map(tuple, result[:, [0, 1, 5]]))) != len(result):
        raise ValueError(f"Identical same-stream review selections at {path}")
    return result


def verify_block(root, points, keys, records, stretch):
    n_tables = 0
    for profile, value in points.items():
        expected = {root / profile / f"{key}.Table.1.selections.txt" for key in keys}
        if set((root / profile).rglob("*.selections.txt")) != expected:
            raise ValueError(f"Incomplete or unexpected Raven table coverage in {root}/{profile}")
        group = [(records[key], waveform_rows(root / profile / f"{key}.Table.1.selections.txt", records[key], stretch[key]))
                 for key in sorted(keys)]
        n_tables += len(group)
        for iou in IOUS:
            counted = lightweight(group, iou)
            saved = value["metrics"][str(iou)]
            if ((counted["tp"], counted["unmatched"], counted["hits"], counted["totals"]) != (
                    saved["tp"], saved["unmatched"], [saved["by_type"][k]["tp"] for k in KINDS],
                    [saved["by_type"][k]["total"] for k in KINDS])) or not np.isclose(counted["f2"], saved["f2"]):
                raise ValueError(f"Raven counts disagree with saved metrics in {root}/{profile}/{iou}")
            if "budget" in value and counted["reviews"] != value["budget"]["actual"]:
                raise ValueError(f"Saved review budget disagrees with Raven counts in {root}/{profile}")
    return n_tables


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("held", "local"))
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    out = args.out
    records, _, _, _ = prepare(out)
    if args.phase == "held":
        result_path = out / "APRIL_RESULTS.json"
        freeze = out / "BASE_CALIBRATION.json"
        result = read(result_path)
        keys = input_checks(out, "held")
        selected = result["arms"]["selected"]
        if keys != set(result["recordings"]) or keys != set(selected["speed_by_file"]):
            raise ValueError("Held report recording coverage changed")
        n = verify_block(out / "raven" / "selected", selected["points"], keys, records, selected["speed_by_file"])
    else:
        local = out / "local"
        result_path = local / "LOCAL_RESULTS.json"
        freeze = local / "LOCAL_CALIBRATION.json"
        result = read(result_path)
        keys = set(read(local / "FEEDBACK_FREEZE.json")["query_keys"])
        if keys != set(result["query_sha256"]) or result["chosen_speed"] != read(freeze)["chosen"]:
            raise ValueError("Local result recording coverage or transform changed")
        stretch = {key: result["chosen_speed"] for key in keys}
        n = sum(verify_block(local / "raven" / name, data["points"], keys, records, stretch)
                for name, data in result["profiles"].items())
    freeze_sha = digest(freeze)
    if freeze_sha != result["calibration_sha256"]:
        raise ValueError("Evaluation and calibration digests disagree")
    destination = out / f"{args.phase.upper()}_EVENT_VERIFICATION.json"
    dump(destination, dict(phase=args.phase, raven_tables=n, unique_recordings=len(keys), checked_ious=list(IOUS),
                           results_sha256=digest(result_path), calibration_sha256=freeze_sha))
    print(f"Verified {n} Raven timing tables, original sample clocks, and counts at both IoUs: {destination}")


if __name__ == "__main__":
    main()
