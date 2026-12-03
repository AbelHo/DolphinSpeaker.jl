"""Scan 48 kHz mono recordings with a frozen dugong detector and export Raven tables."""
import argparse
from dataclasses import dataclass
import json
from pathlib import Path
import time

import numpy as np
import soundfile as sf
import torch

from common import ARTIFACTS, HERE, PEAK, SR, atomic_npz, digest, dump, verify_or_write
from corpus import Recording, Region
from detector import Spectrogram
from engine import load_models
from features import TABULAR, extract, predict
from generators import generate_file
from infer import score_networks
from metrics import Scored, budget
from pilot_run import configure
from raven_io import read_table, write_table
from run_job import log_error
from training import get_model

AUDIO_TYPES = {".flac", ".wav", ".rf64", ".w64"}
REPO = HERE.parents[1]


@dataclass
class ScanRecording(Recording):
    relative: Path | None = None

    @property
    def key(self):
        return self.relative.as_posix()


def inventory(source):
    from audio_compat import install

    install()
    source = source.resolve(strict=True)
    if source.is_file():
        paths = [(Path(source.name), source)]
    else:
        paths = [(p.relative_to(source), p) for p in sorted(source.rglob("*"))
                 if p.is_file() and p.suffix.lower() in AUDIO_TYPES]
    if not paths:
        raise ValueError(f"No WAV or FLAC recordings in {source}")
    output = []
    for relative, path in paths:
        info = sf.info(path)
        if info.samplerate != SR or info.channels != 1:
            raise ValueError(f"Expected {SR} Hz mono WAV or FLAC, got {info.samplerate}/{info.channels}: {path}")
        output.append(ScanRecording(path, info.frames, info.channels, [], relative=relative))
    return output


def checked_file(root, declaration):
    path = (root / declaration["path"]).resolve()
    if digest(path) != declaration["sha256"]:
        raise ValueError(f"Frozen file has changed: {path}")
    return path


def load_frozen(manifest, device):
    payload = json.loads(manifest.read_text())
    if payload.get("schema") != "dugong-contour-frozen-v1":
        raise ValueError(f"Not a contour-verifier freeze: {manifest}")
    if payload["detector"]["peak_floor"] != PEAK or payload["detector"]["sample_rate"] != SR:
        raise ValueError("Frozen detector settings differ from this scanner")
    for relative, sha in payload["source_sha256"].items():
        checked_file(REPO, dict(path=relative, sha256=sha))
    root = manifest.resolve().parent
    generator_path = checked_file(root, payload["generator"])
    model_manifest = checked_file(root, payload["model_manifest"])
    arm = payload["method"]
    classifier, trees = load_models(model_manifest.parent, [arm], device)
    return payload, get_model(generator_path, device), classifier, trees


def single(record, model, spec, networks, trees, device, floor):
    region = Region(record.key, 0, record.frames, 0)
    raw, reduced = generate_file(record, region, model, spec)
    boxes = reduced[reduced[:, 4] >= floor]
    results = dict(raw=raw, reduced=reduced, proposals=boxes, scores=boxes[:, 4],
                   estimated_subtype=boxes[:, 5].astype(np.int8))
    if networks or trees:
        x = extract(record, region, boxes)
        for _, (classifier, width) in trees.items():
            results["scores"] = predict(classifier, x[:, :width])
        neural, _ = score_networks(record, region, boxes, x, networks, device)
        for _, scores in neural.items():
            results["scores"] = scores[:, 0]
            results["estimated_subtype"] = (scores[:, 1] >= .5).astype(np.int8)
        results["features"] = x
        results["feature_names"] = np.asarray(TABULAR)
    return results


def run(input_path, output, manifest, profile, device, review_rate, traces):
    output = output.resolve()
    options = dict(model_manifest_sha256=digest(manifest), profile=profile, review_rate=review_rate,
                   experimental_traces=traces, device=str(device), input=str(input_path.resolve()),
                   scanner_sha256=digest(Path(__file__)), raven_writer_sha256=digest(HERE / "raven_io.py"))
    verify_or_write(output / "run.json", options)
    payload, model, networks, trees = load_frozen(manifest, device)
    cut = payload["cutoffs"].get(profile)
    if profile != "review" and cut is None:
        raise ValueError(f"Profile {profile} was infeasible on the calibration dates")
    if traces and (not networks or next(iter(networks.values())).trace is None):
        raise ValueError("This frozen profile has no trace head")
    records = inventory(input_path)
    spec = Spectrogram().to(device)
    reports, scored, paths = {}, [], {}
    floor = payload["detector"]["admission_floor"]
    for record in records:
        start = time.monotonic()
        path = output / "proposals" / f"{record.key}.npz"
        before = record.path.stat()
        identity = dict(frames=record.frames, modified_ns=before.st_mtime_ns,
                        bytes=before.st_size, source_sha256=digest(record.path))
        verify_or_write(path.with_suffix(".receipt.json"), identity)
        if not path.exists():
            data = single(record, model, spec, networks, trees, device, floor)
            after = record.path.stat()
            if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
                raise OSError(f"Source changed during inference: {record.path}")
            atomic_npz(path, **data)
        with np.load(path, allow_pickle=False) as f:
            rows, scores = f["proposals"], f["scores"]
        paths[record.key] = path
        reports[record.key] = dict(**identity, proposals=len(rows), proposal_sha256=digest(path),
                                  seconds=time.monotonic()-start)
        empty = np.empty((0, 8))
        scored.append(Scored(record, empty, empty, rows, scores))
        print(f"{record.key}: {record.frames/SR:.3f}s, {len(rows)} proposals", flush=True)

    masks = budget(scored, review_rate) if profile == "review" else {
        f.recording.key: f.scores >= cut for f in scored}
    for f in scored:
        record = f.recording
        key = record.key
        with np.load(paths[key], allow_pickle=False) as archive:
            subtype = archive["estimated_subtype"]
            features = archive["features"] if traces else None
        path = output / "raven" / f"{key}.Table.1.selections.txt"
        indices = write_table(path, key, f.boxes, f.scores, masks[key], subtype)
        readback, ids, checked_scores = read_table(path)
        assert (np.array_equal(readback[:, :2], f.boxes[indices, :2])
                and np.array_equal(ids, indices)
                and np.array_equal(checked_scores, f.scores[indices]))
        dump(output / "detections" / f"{key}.json", dict(
            key=key, sample_rate=SR, rows=[dict(candidate_id=int(i)+1, start_sample=round(f.boxes[i,0]*SR),
              stop_sample=round(f.boxes[i,1]*SR), center_sample=round(f.boxes[i,6]*SR), channel=1,
              low_hz=float(f.boxes[i,2]), high_hz=float(f.boxes[i,3]), type=("chirp","trill")[subtype[i]],
              score=float(f.scores[i])) for i in indices]))
        if traces:
            small = f.boxes[indices]
            _, recovered = score_networks(record, Region(key, 0, record.frames, 0), small,
                                           features[indices], networks, device,
                                           trace_mask=np.ones(len(indices), dtype=bool))
            dump(output / "traces" / f"{key}.json",
                 dict(status="experimental", clock="original recording seconds and Hz",
                      traces={str(int(indices[i])+1): points for i, points in recovered.items()}))
        reports[key].update(detections=len(indices), raven_sha256=digest(path), raven_file=str(path.relative_to(output)))
    result = dict(**options, method=payload["method"], cutoff=cut, detector=payload["detector"],
                  analyzed_frames=sum(r.frames for r in records), detections=sum(int(m.sum()) for m in masks.values()),
                  inference_input="waveform plus generator proposals", recordings=reports)
    dump(output / "manifest.json", result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--model", type=Path, default=ARTIFACTS / "frozen.json")
    parser.add_argument("--profile", choices=("f2", "f1", "recall-first", "review"), default="f2")
    parser.add_argument("--device", choices=("cpu", "cuda", "auto"), default="auto")
    parser.add_argument("--detections-per-hour", type=float, default=10.)
    parser.add_argument("--experimental-traces", action="store_true")
    args = parser.parse_args()
    current = configure()
    device = current if args.device == "auto" else torch.device(args.device)
    try:
        result = run(args.input, args.output, args.model, args.profile.replace("-", "_"), device,
                     args.detections_per_hour, args.experimental_traces)
    except Exception as error:
        log_error("contour verifier public scanner", error, audio=str(args.input), output=str(args.output))
        raise
    print(f"{len(result['recordings'])} recordings, {result['detections']} selections")


if __name__ == "__main__":
    main()
