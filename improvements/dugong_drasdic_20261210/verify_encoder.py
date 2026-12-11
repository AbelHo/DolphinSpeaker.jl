"""Read back the OpenL3 trial freeze and complete source, calibration and query artifacts."""
import argparse
from pathlib import Path

import numpy as np

from qualification import KINDS, OUT, digest
from common import dump
from encoder_trial import ARMS, DECODE_HOP, fitting_frames, settings
from feedback import setup
from qualify import read_maps
from scan import read, read_score
from drasdic_metrics import cutoff_snapshot
from verify_events import verify_block


def verify(out):
    local, _, records, inventory, _, _, _ = setup(out)
    work = out / "encoder"
    spec = settings(out, work)
    heads_path, cal_path, result_path = (work / f for f in ("HEADS.json", "CALIBRATION.json", "RESULTS.json"))
    heads, cal, result = (read(path) for path in (heads_path, cal_path, result_path))
    original = read(local / "LOCAL_CALIBRATION.json")
    first_cut = original["arms"][str(original["chosen"])]["f2"]["metrics"]["0.3"]["hits"]
    if (heads["sha256"] != digest(work / "HEADS.npz") or cal["head_sha256"] != digest(heads_path)
            or result["heads_sha256"] != digest(heads_path) or result["cal_sha256"] != digest(cal_path)
            or result["local_results_sha256"] != digest(local / "LOCAL_RESULTS.json")
            or cal["minimum_seconds"] != original["minimum_seconds"]):
        raise ValueError("Base DRASDIC or encoder freeze changed")
    fixed = read(local / "FEEDBACK_FREEZE.json")
    source, calibration, query = (fixed[f"{role}_keys"] for role in ("source", "calibration", "query"))
    if any(set(a) & set(b) for a, b in ((source, calibration), (source, query), (calibration, query))):
        raise ValueError("Chronological cohorts overlap")
    for phase, keys, pool in (("source", source, heads["inputs"]), ("calibration", calibration, cal["score_sha256"]),
                              ("query", query, result["held_sha256"])):
        if set(keys) != set(pool):
            raise ValueError(f"Wrong file list for {phase}")
        is_source = phase == "source"
        parent = work / "fit_features" if is_source else work / "scores" / phase
        trace = (dict(role=phase, inference_sha256=digest(work / "INFERENCE_FREEZE.json")) if is_source else
                 dict(role=phase, head_sha256=digest(heads_path),
                      calibration_sha256=digest(cal_path) if phase == "query" else None))
        for key in keys:
            record = records[key]
            path = parent / f"{key}.npz"
            arrays, receipt = read_score(path, inventory["recordings"][key], trace)
            if receipt["archive_sha256"] != pool[key] or not all(np.isfinite(x).all() for x in arrays.values()):
                raise ValueError(f"Score provenance or finiteness changed in {path}")
            if is_source:
                for name, expected in zip(("indices", "targets", "weights"), fitting_frames(record), strict=True):
                    np.testing.assert_array_equal(arrays[name], expected)
            else:
                shape = (len(KINDS), (record.frames + DECODE_HOP - 1) // DECODE_HOP)
                if set(arrays) != set(ARMS) or any(x.shape != shape for x in arrays.values()):
                    raise ValueError(f"Score coverage changed in {path}")
    n_tables = 0
    for name in ARMS:
        arm = cal["arms"][name]
        read_maps(work / arm["maps"], arm["maps_sha256"])
        regenerated = cutoff_snapshot(arm["grid"], first_cut)
        if any(regenerated[key] != arm[key] for key in ("f2", "recall_first", "recall_match")):
            raise ValueError(f"Calibration cut changed in {name}")
        final = result["arms"][name]
        n = verify_block(work / "raven" / name, final["points"], query, records, dict.fromkeys(query, 2))
        if n != final["verified_raven_tables"]:
            raise ValueError(f"Raven table count changed for {name}")
        n_tables += n
    return dict(source_files=len(source), calibration_files=len(calibration), query_files=len(query),
                raven_tables=n_tables, inference_precision=spec["precision"], results_sha256=digest(result_path),
                calibration_sha256=digest(cal_path), fit_sha256=digest(heads_path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    result = verify(args.out)
    destination = args.report or args.out / "encoder" / "VERIFICATION.json"
    dump(destination, result)
    print(f"Verified OpenL3 eligibility, cutoff provenance, and {result['raven_tables']} Raven tables in {destination}")


if __name__ == "__main__":
    main()
