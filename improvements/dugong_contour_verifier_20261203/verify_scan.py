"""Exercise frozen scan/Raven contracts and compare a real held-file replay."""
import argparse
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import soundfile as sf
import torch

from common import ARTIFACTS, HERE, OLD, PEAK, ROOT, SR, april, digest, dump, verify_or_write
from engine import analysis_root, model_sources, rotation
from generators import proposal_path, weight_root
from pilot_run import configure
from raven_io import read_table, reference_ledger
from scan import run


def fixture_manifest(output):
    model = output / "models.json"
    weight = OLD / "artifacts/april/mining/fold4/base.pt"
    dump(model, dict(arms={"cnn": {"path": None, "sha256": None}}))
    manifest = output / "fixture.json"
    dump(manifest, dict(schema="dugong-contour-frozen-v1", method="cnn",
                        detector=dict(peak_floor=PEAK, admission_floor=.075, sample_rate=SR),
                        generator=dict(path=os.path.relpath(weight, output), sha256=digest(weight)),
                        source_sha256=model_sources(),
                        model_manifest=dict(path=model.name, sha256=digest(model)),
                        cutoffs=dict(f2=1., f1=1., recall_first=None)))
    return manifest


def contracts(output):
    with TemporaryDirectory(prefix="dugong-scan-fixture-") as temporary:
        path = Path(temporary)
        fixture = fixture_manifest(path)
        source = path / "input"
        fixture_audio = np.zeros(SR // 2, dtype=np.float32)
        for root in ("one", "two"):
            wav = source / root / "shared/recording.wav"
            wav.parent.mkdir(parents=True)
            sf.write(wav, fixture_audio, SR)
        zero = ROOT / "D1_120426/20260415_120000.flac"
        (source / "zero.flac").write_bytes(zero.read_bytes())
        run_data = run(source, path / "run", fixture, "f2", torch.device("cpu"), 10., False)
        files = run_data["recordings"]
        assert len(files) == 3 and run_data["analyzed_frames"] == SR and not run_data["detections"]
        assert files["zero.flac"]["frames"] == 0
        for key, entry in files.items():
            candidate = path / "run" / entry["raven_file"]
            boxes, _, _ = read_table(candidate)
            assert not len(boxes) and candidate.is_file()
        result = dict(recordings=len(files), frames=run_data["analyzed_frames"], detections=0,
                      checked=["duplicate basename in two nested paths", "zero-frame FLAC",
                               "no annotation file", "header-only Raven output", "CPU scanner"])
    dump(output / "scanner_contracts.json", result)
    return result


def held_replay(output, artifacts, name, group, floor, tag, device, model_manifest=None, profile="f2"):
    split = rotation(group)
    side = split.calibration if group == "final" else split.evaluation
    records, groups, _ = april(artifacts)
    record = next((r for r in records.values() if r.key == name), None)
    if record is None or name not in {r.key for r in groups[side]}:
        raise ValueError(f"Not a recording in the {group} replay cohort {side}: {name}")
    root = analysis_root(artifacts, split, floor, tag)
    calibration = json.loads((root / "calibration.json").read_text())
    model_path = root / "models.json"
    generator = weight_root(artifacts, split.fitting) / "base.pt"
    if model_manifest is None:
        model_manifest = output / "manifest.json"
        verify_or_write(model_manifest, dict(
            schema="dugong-contour-frozen-v1", method=calibration["selected"],
            detector=dict(peak_floor=PEAK, admission_floor=floor, sample_rate=SR),
            generator=dict(path=os.path.relpath(generator, output), sha256=digest(generator)),
            source_sha256=model_sources(), model_manifest=dict(path=os.path.relpath(model_path, output),
                                                              sha256=digest(model_path)),
            cutoffs=calibration["arms"][calibration["selected"]]["cutoffs"]))
    payload = run(record.path, output / "public_scan", model_manifest, profile, device, 10., False)
    path = output / "public_scan" / "proposals" / f"{record.path.name}.npz"
    with np.load(path, allow_pickle=False) as scan_result:
        fresh = {k: scan_result[k] for k in ("raw", "reduced", "proposals", "scores", "estimated_subtype")}
    with np.load(proposal_path(artifacts, split.fitting, side, record.key), allow_pickle=False) as data:
        assert np.array_equal(fresh["raw"], data["raw"]), "raw peak array differs"
        assert np.array_equal(fresh["reduced"], data["reduced"]), "suppressed array differs"
        base = data["reduced"]
        assert np.array_equal(fresh["proposals"], base[base[:, 4] >= floor]), "admission pool differs"
    arm = calibration["selected"]
    cutoff = calibration["arms"][arm]["cutoffs"][profile]
    assert payload["cutoff"] == cutoff
    with np.load(root / "scores" / side / f"{record.key}.npz", allow_pickle=False) as data:
        np.testing.assert_array_equal(fresh["scores"], data[arm])
        selected = np.flatnonzero(data[arm].astype(np.float64) >= cutoff)
        if f"type_{arm}" in data:
            np.testing.assert_array_equal(fresh["estimated_subtype"], data[f"type_{arm}"])
    read, indices, scores = read_table(output / "public_scan/raven" / f"{record.path.name}.Table.1.selections.txt")
    np.testing.assert_array_equal(np.sort(indices), selected)
    tp, fp, fn = reference_ledger(output / "annotation_comparison.json", record, read, indices, scores)
    result = dict(recording=record.key, hours=record.frames/SR/3600, proposals=len(fresh["proposals"]),
                  tp=tp, unmatched=fp, fn=fn, scorer_match=True, profile=profile,
                  output_sha256=digest(path),
                  raven_sha256=payload["recordings"][record.path.name]["raven_sha256"])
    if group == "final":
        result["cohort"] = "final calibration B"
    dump(output / ("scanner_final_parity.json" if group == "final" else "scanner_held_parity.json"), result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--output", type=Path, default=ARTIFACTS / "scanner_qa")
    parser.add_argument("--recording")
    parser.add_argument("--group", choices=("A", "B", "C", "D", "final"), default="D")
    parser.add_argument("--model", type=Path, help="Check an actual frozen manifest against the batch")
    parser.add_argument("--profile", choices=("f1", "f2", "recall-first"), default="f2")
    parser.add_argument("--floor", type=float, default=.075, choices=(.075, .05))
    parser.add_argument("--tag", default="box-only")
    args = parser.parse_args()
    device = configure()
    if args.recording:
        result = held_replay(args.output, args.artifacts, args.recording, args.group, args.floor,
                             args.tag, device, args.model, args.profile.replace("-", "_"))
    else:
        result = contracts(args.output)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
