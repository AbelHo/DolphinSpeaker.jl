"""Campaign entry points for fit-only training, unseen calibration, and held scoring."""
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import dataclass
import json
import multiprocessing
from pathlib import Path
import time

import joblib
import numpy as np
import torch

from common import (CONFIG, FIT, GROUPS, HERE, OLD, PROTOCOL, SR, allowed, atomic_npz, digest, dump,
                    generator_source, receipt, verify_or_write)
from features import META, TABULAR, cached, predict
from fit_data import add_views, prepare_one, read_overlay, source_inputs, training_summary
from generators import proposal_path, proposals_root, weight_root
from infer import load_network, score_networks
from metrics import Scored, calibrate
from train_verify import ARCH_ARMS, network_fit, tree, write_tree

TREE_ARMS = ("metadata", "acoustic")
BASE_ARMS = ("cnn", *TREE_ARMS, "event", "trace")
MAIN_ARMS = (*BASE_ARMS, "trace_mined")
COMPLEXITY = ("cnn", "metadata", "acoustic", "event", "trace", "trace_mined", "trace_synthetic")


@dataclass(frozen=True)
class Rotation:
    name: str
    fitting: str
    calibration: str
    evaluation: str | None
    cross: dict[str, str]

    @property
    def excluded(self):
        return tuple(sorted(set(GROUPS) - set(self.fitting)))


def rotation(name):
    if name == "final":
        final = CONFIG["final"]
        return Rotation(name, final["fit"], final["calibration"], None, final["cross_generators"])
    split = CONFIG["rotations"][name]
    x, y = split["fit"]
    return Rotation(name, x+y, split["calibration"], name, {x: y, y: x})


def analysis_root(output, fold, floor, tag):
    return output / "verifiers" / tag / f"floor-{floor:g}" / fold.name


def model_sources():
    local = ("augment.py", "engine.py", "features.py", "fit_data.py", "infer.py", "metrics.py", "mining.py",
             "model.py", "train_verify.py", "views.py")
    external = [OLD / "precision_followup" / name for name in
                ("data.py", "evidence.py", "ranker.py", "export_raven.py")]
    external += [OLD / name for name in ("corpus.py", "detector.py", "scoring.py", "training.py")]
    external += [OLD.parent / "tonal_ridge_20261128" / name for name in
                 ("audio_compat.py", "batch.py", "event.py", "labels.py")]
    repo = HERE.parents[1]
    return {str(path.relative_to(repo)): digest(path) for path in
            [*(HERE / name for name in local), PROTOCOL, *external]}


def training_lineage(root, output, fold, floor, arms, records, regions, inventory, overlay):
    ancestry = {target: json.loads((proposals_root(output, generator, target) / "lineage.json").read_text())
                for target, generator in fold.cross.items()}
    for target, data in ancestry.items():
        allowed(data["generator_groups"] + [data["audio_group"]], fold.fitting, fold.excluded)
        if target in data["generator_groups"] or data["audio_group"] != target:
            raise ValueError(f"Training generator heard the proposed recording: {target}")
    train_keys = sorted(r.key for g in fold.fitting for r in regions[g])
    config = dict(rotation=fold.name, fitting=list(fold.fitting), calibration=fold.calibration,
                  evaluation=fold.evaluation, admission_floor=floor, cross_generators=fold.cross,
                  arm_names=list(arms), protocol_sha256=digest(PROTOCOL), code=model_sources(),
                  training_shards=ancestry, source_recordings={k: inventory["recordings"][k] for k in train_keys},
                  source_raven_sha256=inventory["annotation_tables"],
                  learned_groups=dict(weights=list(fold.fitting), feature_normalization=list(fold.fitting),
                                      mining=list(fold.fitting) if "trace_mined" in arms else [],
                                      donor=list(fold.fitting) if any(x in arms for x in
                                             ("trace_mined", "trace_synthetic")) else [],
                                      early_stopping=[], review_acquisition=list(fold.fitting) if overlay else []),
                  review_overlay_sha256=digest(overlay) if overlay else None)
    verify_or_write(root / "fit.json", config)
    return config


def ensure_crops(shards, path, workers):
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for shard in pool.map(lambda x: add_views(x, path), shards):
            print(f"training crops {path.parent.name} {shard.key} {len(shard.dense_rows)}", flush=True)


def fit_rotation(output, records, regions, inventory, fold, floor, arms, device, workers, tag, overlay):
    root = analysis_root(output, fold, floor, tag)
    config = training_lineage(root, output, fold, floor, arms, records, regions, inventory, overlay)
    model_manifest = root / "models.json"
    if model_manifest.exists():
        manifest = json.loads(model_manifest.read_text())
        for arm, entry in manifest["arms"].items():
            if entry["path"] and digest(root / entry["path"]) != entry["sha256"]:
                raise ValueError(f"Weight hash changed: {arm} in {root}")
        return root
    reviews = read_overlay(overlay, fold.fitting, fold.excluded)
    # Map review overlays only to actual proposals issued for this rotation.
    seed = CONFIG["seed"]
    tasks = [(record, r, group, path, floor, root / "training_features",
              inventory["recordings"][record.key], reviews.get(record.key, []), seed+i)
             for i, (record, r, group, path) in enumerate(
        source_inputs(output, records, regions, inventory, fold.cross, fold.excluded))]
    shards = []
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("spawn")) as pool:
        for shard in pool.map(prepare_one, tasks):
            if shard is not None:
                shards.append(shard)
                print(f"training proposals {fold.name} {shard.key}: {len(shard.boxes)}", flush=True)
    if not shards or not any((s.targets >= 0).any() for s in shards):
        raise RuntimeError(f"No usable target training proposals for {fold.name}")
    entries = {}
    for arm in arms:
        if arm == "cnn":
            entries[arm] = dict(path=None, sha256=None)
        if arm in TREE_ARMS:
            width = len(META) if arm == "metadata" else len(TABULAR)
            path = root / f"{arm}.joblib"
            if not path.exists():
                print(f"fitting tree {fold.name}/{arm} from {len(shards)} recordings", flush=True)
                write_tree(path, tree(shards, width, seed), width)
            entries[arm] = dict(path=path.name, sha256=digest(path))
    neural = [arm for arm in arms if arm in ARCH_ARMS]
    if neural:
        ensure_crops(shards, root / "crops", workers)
        dump(root / "training_exposure.json", training_summary(shards))
    neural = sorted(neural, key=lambda item: item == "trace_mined")
    for arm in neural:
        path = root / f"{arm}.pt"
        if arm == "trace_mined":
            from augment import compare_mixtures, mixtures
            from mining import mine

            ledger = root / "mined"
            mined = mine(output / f"miners-{floor:g}", fold.cross, shards, ledger, records, regions,
                         inventory, seed, floor)
            for shard in shards:
                shard.dense_rows = np.union1d(shard.dense_rows, mined[shard.key])
            ensure_crops(shards, root / "crops_mined", workers)
            trials = mixtures(records, regions, fold.fitting, seed, ledger, floor)
            network_fit(path, shards, arm, seed, device, receipt(config), root / "trace.pt",
                        mined=mined, augmentation=trials[0])
            control = {key: compare_mixtures(load_network(root / f"{key}.pt", device), trials, device)
                       for key in ("trace", "trace_mined")}
            dump(ledger / "paired_scores.json", control)
        elif arm == "trace_synthetic":
            from augment import synthetic
            trial = synthetic(records, regions, fold.fitting, seed, root, floor)
            network_fit(path, shards, arm, seed, device, receipt(config), augmentation=trial)
        else:
            model_seed = CONFIG["second_seed"] if arm == "trace_second" else seed
            network_fit(path, shards, arm, model_seed, device, receipt(config))
        entries[arm] = dict(path=path.name, sha256=digest(path))
    verify_or_write(model_manifest, dict(config_sha256=digest(root / "fit.json"), arms=entries))
    return root


def load_models(root, arms, device):
    manifest = json.loads((root / "models.json").read_text())
    nets, trees = {}, {}
    for arm in arms:
        entry = manifest["arms"][arm]
        if entry["path"] is None:
            continue
        path = root / entry["path"]
        if digest(path) != entry["sha256"]:
            raise ValueError(f"Model hash differs from fit receipt: {path}")
        if arm in ARCH_ARMS:
            nets[arm] = load_network(path, device)
        else:
            payload = joblib.load(path)
            trees[arm] = (payload["model"], payload["width"])
    return nets, trees


def available_record(root, output, arm_names, record, region, fold, target, floor, inventory):
    proposal = proposal_path(output, fold.fitting, target, region.key)
    cache = root / "scores" / target / f"{region.key}.npz"
    if json.loads(proposal.with_suffix(".input.json").read_text()) != inventory["recordings"][region.key]:
        raise ValueError(f"Scored proposal input changed: {proposal}")
    verify_or_write(cache.with_suffix(".receipt.json"), dict(
        proposal_sha256=digest(proposal), model_manifest_sha256=digest(root / "models.json"),
        recording=inventory["recordings"][region.key], admission_floor=floor, arms=list(arm_names)))
    with np.load(proposal, allow_pickle=False) as p:
        raw, reduced = p["raw"], p["reduced"]
    return raw, reduced, cache


def score_cohort(root, output, records, regions, inventory, fold, target, floor, arm_names, device):
    if target in fold.fitting or target not in (fold.calibration, fold.evaluation):
        raise ValueError(f"Invalid scoring role: {fold.name} on {target}")
    proposal_receipt = json.loads((proposals_root(output, fold.fitting, target) / "lineage.json").read_text())
    if set(proposal_receipt["generator_groups"]) != set(fold.fitting):
        raise ValueError(f"Inference generator lineage mismatch for {target}")
    if target == fold.evaluation:
        frozen = json.loads((root / "calibration.json").read_text())
        if (frozen["target"] != fold.calibration or frozen["model_manifest_sha256"] != digest(root / "models.json")
                or frozen["proposal_generator_sha256"] != proposal_receipt["weights_sha256"]):
            raise ValueError("Calibrated weights or lineage changed before evaluation")
    nets, trees = load_models(root, arm_names, device)
    files = {arm: [] for arm in arm_names}
    for region in regions[target]:
        record = records[region.key]
        raw, reduced, path = available_record(root, output, arm_names, record, region, fold,
                                             target, floor, inventory)
        boxes = reduced[reduced[:, 4] >= floor]
        if not path.exists():
            start = time.monotonic()
            scores = {"cnn": boxes[:, 4]} if "cnn" in arm_names else {}
            if trees or nets:
                x = cached(root / "inference_features" / target / f"{region.key}.npz", record, region,
                           boxes, digest(proposal_path(output, fold.fitting, target, region.key)),
                           inventory["recordings"][region.key], floor)
                for name, (classifier, width) in trees.items():
                    scores[name] = predict(classifier, x[:, :width])
                results, _ = score_networks(record, region, boxes, x, nets, device)
                for name, values in results.items():
                    scores[name] = values[:, 0]
                    scores[f"type_{name}"] = values[:, 1] >= .5
            atomic_npz(path, **scores)
            print(f"score {fold.name}/{target} {record.key} {len(boxes)} boxes "
                  f"over {record.frames/SR:.2f}s in {time.monotonic()-start:.2f}s", flush=True)
        with np.load(path, allow_pickle=False) as archive:
            for arm in arm_names:
                selected = boxes
                if f"type_{arm}" in archive:
                    selected = boxes.copy()
                    selected[:, 5] = archive[f"type_{arm}"]
                files[arm].append(Scored(record, raw, reduced, selected, archive[arm]))
    return files, proposal_receipt["weights_sha256"]


def calibrate_rotation(root, files, fold, generator_sha, chosen=None):
    result = {name: calibrate(scored) for name, scored in files.items()}
    comparable = [name for name in COMPLEXITY if name in result]
    if fold.name == "final" and chosen is None:
        raise ValueError("Pin the recipe from fitting-side comparisons before choosing final thresholds")
    selected = chosen if chosen is not None else max(
        comparable, key=lambda x: (result[x]["operating_points"]["f2"]["f2"],
                                  min(result[x]["operating_points"]["f2"]["recalls"]), -COMPLEXITY.index(x)))
    doc = dict(target=fold.calibration, selected=selected, arms=result,
               model_manifest_sha256=digest(root / "models.json"), proposal_generator_sha256=generator_sha)
    verify_or_write(root / "calibration.json", doc)
    print(f"calibrated {fold.name} on {fold.calibration}: {selected} "
          f"F2 {result[selected]['operating_points']['f2']['f2']:.4f}", flush=True)
    return doc
