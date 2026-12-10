"""Resumable whole-file scoring for the April calibration and held rotations."""
import argparse
import json
from pathlib import Path
from time import monotonic

import numpy as np
import torch

from qualification import CONFIG, GROUPS, KINDS, HERE, OUT, SPEEDS, SR, digest, prepare, screen, verify_or_write
from common import atomic_npz, dump
from inference import encode_support, environment, model_from_release, n_windows, recording_audio, scores, support_audio
from pilot import mean_scores
from run_job import log_error


def read(path):
    return json.loads(path.read_text())


def specification(out):
    environment_path = out / "ENVIRONMENT.json"
    pilot_path = out / "PILOT.json"
    support_path = out / "SUPPORT_FREEZE.json"
    params = read(environment_path)
    pilot = read(pilot_path)
    if pilot["environment_sha256"] != digest(environment_path) or pilot["support_sha256"] != digest(support_path):
        raise ValueError("Pilot environment or support receipt changed")
    choices = {str(stretch): pilot["results"][str(stretch)]["parity"]["chosen"] for stretch in SPEEDS}
    code = {name: digest(HERE / name) for name in ("qualification.py", "inference.py", "scan.py")}
    spec = dict(environment_sha256=digest(environment_path), support_sha256=digest(support_path),
                pilot_sha256=digest(pilot_path), code_sha256=code, precision=choices,
                query_batch=params["query_batch"], decoder_pairs=params["decoder_pairs"],
                device=params["device"], screening=pilot["sampled_screen"])
    verify_or_write(out / "INFERENCE_FREEZE.json", spec)
    live_env = environment(params["device"], weights=False)
    if any(params[key] != value for key, value in live_env.items()):
        raise ValueError("Incompatible runtime environment")
    return spec


def path_for(out, role, rotation, stretch, key):
    return out / "scores" / role / rotation / f"speed-{stretch}" / f"{key}.npz"


def validate(path, identity, inputs):
    meta = path.with_suffix(".json")
    if not meta.exists():
        return None
    data = read(meta)
    if data["inputs"] != inputs or data["recording"] != identity or data["archive_sha256"] != digest(path):
        raise ValueError(f"Resume receipt mismatch: {path}")
    return data


def save_scored(out, path, record, identity, inputs, official, encoded, spec, stretch, transform):
    started = monotonic()
    with recording_audio(record, stretch, out / "spool") as (audio, dc):
        raw = scores(official.model, encoded, audio, dc, spec["device"], spec["precision"][str(stretch)],
                     spec["query_batch"], spec["decoder_pairs"])
        windows = n_windows(len(audio))
    arrays = transform(raw)
    atomic_npz(path, **arrays)
    data = dict(inputs=inputs, recording=identity, archive_sha256=digest(path), windows=windows,
                elapsed_seconds=monotonic() - started,
                lengths={name: list(value.shape) for name, value in arrays.items()})
    dump(path.with_suffix(".json"), data)
    return data


def read_score(path, identity, expected):
    data = validate(path, identity, expected)
    if data is None:
        raise FileNotFoundError(path.with_suffix(".json"))
    with np.load(path, allow_pickle=False) as archive:
        arrays = {name: archive[name] for name in archive.files}
    if data["lengths"] != {k: list(v.shape) for k, v in arrays.items()}:
        raise ValueError(f"Array schema differs from receipt {path}")
    return arrays, data


def inference_key(out, role, rotation, group, stretch):
    return dict(spec_sha256=digest(out / "INFERENCE_FREEZE.json"), phase=role,
                rotation=rotation, query_group=group, stretch=stretch)


def score_rotations(out, role):
    records, groups, inventory, support = prepare(out)
    spec = specification(out)
    keys = screen(groups, records) if spec["screening"] else sorted(records)
    keys = set(keys)
    freeze_path = out / "BASE_CALIBRATION.json"
    if role == "held":
        frozen = read(freeze_path)
        if frozen["inference_sha256"] != digest(out / "INFERENCE_FREEZE.json"):
            raise ValueError("Held input does not match frozen calibration")
    manifest = dict(role=role, screen=spec["screening"], keys=sorted(keys),
                    inference_sha256=digest(out / "INFERENCE_FREEZE.json"),
                    calibration_sha256=digest(freeze_path) if role == "held" else None)
    verify_or_write(out / f"{role}_manifest.json", manifest)
    torch.manual_seed(0)
    official = model_from_release(spec["device"])
    done, elapsed, written = 0, 0., 0
    total = len(keys) * len(SPEEDS)
    for rotation in GROUPS:
        roles = CONFIG["rotations"][rotation]
        group = roles["calibration"] if role == "calibration" else rotation
        files = [records[r.key] for r in groups[group] if r.key in keys]
        for stretch in SPEEDS:
            trace = inference_key(out, role, rotation, group, stretch)
            prompts = [support[rotation][kind] for kind in KINDS]
            if any(p.group == group or p.key in keys and p.key in {r.key for r in files} for g in prompts for p in g):
                raise ValueError("Support/query lineage intersects within a rotation")
            encoded = None
            for record in files:
                path = path_for(out, role, rotation, stretch, record.key)
                identity = inventory["recordings"][record.key]
                checked = validate(path, identity, trace)
                if checked is None:
                    if encoded is None:
                        wave = [support_audio(records[p.key], p, stretch) for items in prompts for p in items]
                        encoded = torch.stack([encode_support(official.model, audio, mask, spec["device"],
                                                              spec["precision"][str(stretch)])
                                               for audio, mask, _ in wave])
                    try:
                        checked = save_scored(out, path, record, identity, trace, official, encoded, spec, stretch,
                                               lambda raw: dict(logits=mean_scores(raw, list(map(len, prompts)))))
                    except Exception as error:
                        log_error("DRASDIC recording score", error, recording=record.key, **trace)
                        raise
                    written += 1
                done += 1
                elapsed += checked["elapsed_seconds"]
                print(f"{role} {done}/{total} rotation={rotation} speed={stretch} {record.key} "
                      f"{checked['elapsed_seconds']:.2f}s, new={written}, cumulative scan={elapsed:.0f}s", flush=True)
    if done != total:
        raise ValueError(f"Incomplete {role}: {done} of {total}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("role", choices=("calibration", "held"))
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    try:
        score_rotations(args.out, args.role)
    except Exception as error:
        log_error("DRASDIC April rotation replay", error, phase=args.role, output=str(args.out))
        raise


if __name__ == "__main__":
    main()
