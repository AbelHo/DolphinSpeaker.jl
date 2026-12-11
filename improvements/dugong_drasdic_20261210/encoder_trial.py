"""Fit two source-only frame heads and replay the complete fixed local episode."""
import argparse
from hashlib import sha256
from pathlib import Path
from time import monotonic

import numpy as np
import torch
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

from qualification import HERE, KINDS, OUT, SEED, SR, digest, verify_or_write
from common import atomic_npz, dump
from feedback import setup
from qualify import changes, save_maps, read_maps, retrospective
from scan import read, read_score, validate
from decoder import probabilities
from drasdic_metrics import (FrameInput, RATES, ceilings, cutoff_snapshot, decoder_output,
                             outcome, rank_and_grid, select_budget)
from openl3_front import CENTRAL, HOP, WEIGHTS_SHA, Prefix, chunks_for, patches, source_stream
from verify_events import verify_block
from run_job import log_error

ARMS = ("spectrum", "openl3")
FEATURES = {"spectrum": 96, "openl3": 6144}
DECODE_HOP = 480


def fitting_frames(record):
    n = (record.frames + HOP - 1) // HOP
    eligible = np.ones(n, dtype=bool)
    for label in record.labels:
        left = max(0, int(np.floor((label.start - .25) * SR / HOP)))
        right = min(n, int(np.ceil((label.end + .25) * SR / HOP)))
        eligible[left:right] = False
    rng = np.random.default_rng(int(sha256(f"{SEED}:{record.key}".encode()).hexdigest()[:16], 16))
    background = np.flatnonzero(eligible)
    chosen = rng.choice(background, size=min(len(background), 256), replace=False)
    frames = [(int(index), -1, 1.) for index in chosen]
    for target in record.targets:
        first = max(0, int(np.ceil(target.start * SR / HOP)))
        stop = min(n, int(np.ceil(target.end * SR / HOP)))
        if first < stop:
            indices = np.linspace(first, stop - 1, min(stop - first, 24), dtype=int)
        else:
            indices = np.array([min(n - 1, max(0, round(((target.start + target.end) / 2) * SR / HOP)))])
        frames.extend((int(index), KINDS.index(target.kind), 1. / len(indices)) for index in indices)
    if not frames:
        return np.empty(0, dtype=int), np.empty(0, dtype=int), np.empty(0)
    indices, target, weight = map(np.asarray, zip(*sorted(frames), strict=True))
    return indices, target, weight


def settings(out, work):
    pilot = read(work / "PILOT.json")
    names = ("ENCODER_PROTOCOL.md", "openl3_front.py", "encoder_trial.py", "pilot_encoder.py")
    spec = dict(schema="dugong-openl3-frame-head-v1", pilot_sha256=digest(work / "PILOT.json"),
                trial_code={name: digest(HERE / name) for name in names},
                feedback_sha256=digest(out / "local/FEEDBACK_FREEZE.json"), pretrained_sha256=WEIGHTS_SHA,
                batch=pilot["batch"], device=pilot["device"], precision=pilot["parity"]["precision"], seed=SEED)
    verify_or_write(work / "INFERENCE_FREEZE.json", spec)
    return spec


def batches(chunks, batch):
    for i in range(0, len(chunks), batch):
        yield chunks[i:i + batch]


@torch.inference_mode()
def source_features(model, record, spec):
    indices, targets, weights = fitting_frames(record)
    groups = indices // CENTRAL
    chunks = np.unique(groups)
    cols = {k: np.empty((len(indices), d), dtype=np.float32) for k, d in FEATURES.items()}
    if len(chunks):
        with source_stream(record) as stream:
            for active in batches(chunks, spec["batch"]):
                start = np.searchsorted(groups, active[0], side="left")
                stop = np.searchsorted(groups, active[-1], side="right")
                in_batch = np.searchsorted(active, groups[start:stop])
                within = indices[start:stop] % CENTRAL
                wave = torch.from_numpy(patches(stream, active)).to(spec["device"])
                feats = model(wave, spec["precision"])
                for name, array in feats.items():
                    cols[name][start:stop] = array[in_batch, within].cpu().numpy()
    if any(not np.isfinite(v).all() for v in cols.values()):
        raise ValueError(f"Nonfinite features for {record.key}")
    return dict(**cols, indices=indices, targets=targets, weights=weights)


def store(path, identity, trace, results, elapsed):
    atomic_npz(path, **results)
    data = dict(inputs=trace, recording=identity, archive_sha256=digest(path), elapsed_seconds=elapsed,
                lengths={name: list(value.shape) for name, value in results.items()})
    dump(path.with_suffix(".json"), data)
    return data


def fit_heads(work, records, keys, inventory, model, spec):
    paths, inputs = [], {}
    inference_sha = digest(work / "INFERENCE_FREEZE.json")
    trace = dict(role="source", inference_sha256=inference_sha)
    for step, key in enumerate(keys, 1):
        t0 = monotonic()
        path = work / "fit_features" / f"{key}.npz"
        identity = inventory["recordings"][key]
        saved = validate(path, identity, trace)
        if saved is None:
            features = source_features(model, records[key], spec)
            saved = store(path, identity, trace, features, monotonic() - t0)
        paths.append(path)
        inputs[key] = saved["archive_sha256"]
        print(f"encoder fit features {step}/{len(keys)} {key} {saved['elapsed_seconds']:.2f}s", flush=True)
    model_path, receipt = work / "HEADS.npz", work / "HEADS.json"
    if receipt.exists():
        saved = read(receipt)
        if (saved["inputs"] != inputs or saved["sha256"] != digest(model_path)
                or saved["inference_sha256"] != inference_sha):
            raise ValueError("Existing encoder head provenance changed")
    else:
        tables = []
        for key, path in zip(keys, paths, strict=True):
            arrays, _ = read_score(path, inventory["recordings"][key], trace)
            tables.append(arrays)
        targets = np.concatenate([x["targets"] for x in tables])
        event = np.concatenate([x["weights"] for x in tables])
        coefficients = {}
        for method in ARMS:
            features = np.concatenate([x[method] for x in tables])
            weights, biases = [], []
            for code in range(len(KINDS)):
                mask = (targets == code) | (targets == -1)
                x, y, weights_sample = features[mask], targets[mask] == code, event[mask].copy()
                if not y.any() or y.all():
                    raise ValueError(f"Insufficient source fit classes {method}/{code}")
                weights_sample[~y] = 4 * weights_sample[y].sum() / (~y).sum()
                weights_sample *= len(weights_sample) / weights_sample.sum()
                scaler = StandardScaler().fit(x, sample_weight=weights_sample)
                head = LogisticRegression(C=.1, solver="liblinear", max_iter=400, random_state=SEED)
                head.fit(scaler.transform(x), y, sample_weight=weights_sample)
                w = head.coef_[0] / scaler.scale_
                weights.append(w)
                biases.append(float(head.intercept_[0] - scaler.mean_ @ w))
            coefficients[f"{method}_weight"] = np.asarray(weights, dtype=np.float32).T
            coefficients[f"{method}_bias"] = np.asarray(biases, dtype=np.float32)
        atomic_npz(model_path, **coefficients)
        saved = dict(inputs=inputs, sha256=digest(model_path), inference_sha256=inference_sha,
                     background_frames=int((targets == -1).sum()),
                     sampled_event_frames={k: int((targets == i).sum()) for i, k in enumerate(KINDS)},
                     event_weights={k: float(event[targets == i].sum()) for i, k in enumerate(KINDS)})
        dump(receipt, saved)
    with np.load(model_path, allow_pickle=False) as arrays:
        heads = {name: tuple(torch.from_numpy(arrays[f"{name}_{key}"]).to(spec["device"]) for key in ("weight", "bias"))
                 for name in ARMS}
    return heads, digest(receipt)


def align_score(raw, frames):
    count = (frames + DECODE_HOP - 1) // DECODE_HOP
    native = np.arange((frames + HOP - 1) // HOP) * HOP
    target = np.minimum(np.arange(count) * DECODE_HOP + DECODE_HOP // 2, frames - 1)
    return np.stack([np.interp(target, native, col[:len(native)]) for col in raw.T]).astype(np.float32)


@torch.inference_mode()
def dense_scores(model, record, heads, spec):
    if not record.frames:
        return {name: np.empty((2, 0), dtype=np.float32) for name in ARMS}
    chunks = chunks_for(record.frames)
    raw = {name: np.empty((chunks * CENTRAL, 2), dtype=np.float32) for name in ARMS}
    with source_stream(record) as stream:
        for active in batches(range(chunks), spec["batch"]):
            wave = torch.from_numpy(patches(stream, active)).to(spec["device"])
            feats = model(wave, spec["precision"])
            begin, end = active[0] * CENTRAL, (active[-1] + 1) * CENTRAL
            for name, (weight, bias) in heads.items():
                part = (feats[name] @ weight + bias).reshape(-1, 2)
                raw[name][begin:end] = part.cpu().numpy()
    if any(not np.isfinite(v).all() for v in raw.values()):
        raise ValueError(f"Nonfinite OpenL3 frame scores {record.key}")
    return {k: align_score(v, record.frames) for k, v in raw.items()}


def scan_episode(work, phase, keys, records, inventory, model, heads, spec, head_sha, calibration_sha=None):
    trace = dict(role=phase, head_sha256=head_sha, calibration_sha256=calibration_sha)
    values = {name: [] for name in ARMS}
    hashes = {}
    for step, key in enumerate(keys, 1):
        record = records[key]
        identity = inventory["recordings"][key]
        path = work / "scores" / phase / f"{key}.npz"
        try:
            saved = validate(path, identity, trace)
            if saved is None:
                start = monotonic()
                arrays = dense_scores(model, record, heads, spec)
                saved = store(path, identity, trace, arrays, monotonic() - start)
            arrays, _ = read_score(path, identity, trace)
            expected = (2, (record.frames + DECODE_HOP - 1) // DECODE_HOP)
            if any(arrays[name].shape != expected for name in ARMS):
                raise ValueError(f"Incomplete frame score coverage for {key}")
            for name in ARMS:
                values[name].append(FrameInput(record, 2, probabilities(arrays[name])))
        except Exception as error:
            log_error("OpenL3 episode recording", error, phase=phase, recording=key)
            raise
        hashes[key] = saved["archive_sha256"]
        print(f"encoder {phase} {step}/{len(keys)} {key} {saved['elapsed_seconds']:.2f}s", flush=True)
    return values, hashes


def calibrate(work, arms, score_hashes, minimum, head_sha, previous):
    counts = previous["arms"][str(previous["chosen"])]["f2"]["metrics"]["0.3"]["hits"]
    result = {}
    for name, items in arms.items():
        _, maps, grid = rank_and_grid(items, minimum)
        path = Path(f"maps-{name}.npz")
        sha = save_maps(work / path, maps)
        result[name] = dict(**cutoff_snapshot(grid, counts), maps=str(path), maps_sha256=sha)
    cal = work / "CALIBRATION.json"
    verify_or_write(cal, dict(arms=result, head_sha256=head_sha, score_sha256=score_hashes, minimum_seconds=minimum))
    return cal


def evaluate(work, query, cal_path, baselines, records):
    cal = read(cal_path)
    minimum = cal["minimum_seconds"]
    result = {}
    profile_names = ("f2", "recall_match", "recall_first")
    for name, items in query.items():
        branch = cal["arms"][name]
        maps = read_maps(work / branch["maps"], branch["maps_sha256"])
        pool, _, grid = rank_and_grid(items, minimum, maps)
        output = {}
        stems = work / "raven" / name
        for profile in profile_names:
            if branch[profile] is not None:
                rows, suppressed = decoder_output(items, branch[profile]["cut"], minimum, maps)
                output[profile] = dict(**outcome(rows, stems / profile), cross_stream_suppressed=suppressed)
        for rate in RATES:
            profile = f"review_{rate}"
            rows, budget = select_budget(pool, rate)
            output[profile] = dict(**outcome(rows, stems / profile), budget=budget)
        speed = {x.record.key: 2 for x in items}
        review = output["review_10"]
        paired = {key: changes(review, value["review_10"]) for key, value in baselines.items()}
        audited = verify_block(stems, output, sorted(speed), records, speed)
        result[name] = dict(points=output, ceilings=ceilings(pool, speed), grid=grid,
                            retrospective=retrospective(grid, baselines["archive_extent"]["f2"]),
                            gained_lost_10h=paired, verified_raven_tables=audited)
    return result


def run(out):
    local, _, records, inventory, panel, _, _ = setup(out)
    completed = read(local / "LOCAL_RESULTS.json")
    work = out / "encoder"
    spec = settings(out, work)
    fixed = read(local / "FEEDBACK_FREEZE.json")
    local_cal = read(local / "LOCAL_CALIBRATION.json")
    released = {name: completed["profiles"][name]["points"] for name in ("0", "5_nuisance", "5_sham")}
    baseline = {**released, **completed["archived_controls"]}
    if spec["device"] == "cuda":
        torch.backends.cudnn.allow_tf32 = False
    encoder = Prefix().to(spec["device"]).eval()
    heads, head_sha = fit_heads(work, records, fixed["source_keys"], inventory, encoder, spec)
    validation, validation_sha = scan_episode(work, "calibration", fixed["calibration_keys"],
                                             records, inventory, encoder, heads, spec, head_sha)
    cal = calibrate(work, validation, validation_sha, local_cal["minimum_seconds"], head_sha, local_cal)
    print(f"encoder freeze {digest(cal)}; selected cuts {[(k, v['f2']['cut']) for k, v in read(cal)['arms'].items()]}", flush=True)
    del validation
    query, held_sha = scan_episode(work, "query", fixed["query_keys"], records, inventory,
                                   encoder, heads, spec, head_sha, digest(cal))
    verify_or_write(work / "RESULTS.json", dict(arms=evaluate(work, query, cal, baseline, records),
                     exposure=panel["exposure"]["query"], local_results_sha256=digest(local / "LOCAL_RESULTS.json"),
                     heads_sha256=head_sha, cal_sha256=digest(cal), held_sha256=held_sha))
    print("OpenL3 experiment and independent waveform table recount complete", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=OUT, type=Path)
    args = parser.parse_args()
    try:
        run(args.out)
    except Exception as error:
        log_error("OpenL3 encoder comparison", error, output=str(args.out))
        raise


if __name__ == "__main__":
    main()
