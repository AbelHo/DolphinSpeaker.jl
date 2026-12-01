"""Fit and cross-fit April proposal rankers within the original CNN folds."""
import argparse
from collections import Counter
from dataclasses import dataclass
import json
import math
from pathlib import Path
import time

import joblib
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits

from data import (APRIL_FOLDS, BASE, FLOOR, HERE, META, SEED, SR, april_files, boxes_of, metadata,
                  prediction_hits, rows, subgroups, target_map)
from evidence import DEST, FEATURES, features_file
from export_raven import ARTIFACTS, ScoredFile, budget_cutoff, export, save_scores
from scoring import Block, choose_cutoff, digest, dump, score, threshold_curve

RATES = (2, 10, 50, 200, 1000)
NEG_PER_FILE = 1600
NEG_POS_RATIO = 30
CONFIG = dict(max_iter=100, learning_rate=0.08, max_leaf_nodes=15, min_samples_leaf=24,
              l2_regularization=2.0, early_stopping=False)


@dataclass
class Pool:
    item: object
    boxes: np.ndarray
    features: np.ndarray
    positive: np.ndarray | None
    negative: np.ndarray | None


def read_pool(item, fold, evidence_dir, include_audio):
    boxes = rows(item, fold)
    feats = metadata(boxes)
    if include_audio:
        recording_features = features_file(item, fold, evidence_dir)
        assert len(recording_features) == len(feats), item.key
        feats = np.concatenate((feats, recording_features), axis=1)
    if item.fold == fold:
        return Pool(item, boxes, feats, None, None)
    near, _, associated = target_map(boxes, boxes_of(item.truth))
    assert not ((associated >= 0) & ~near).any()
    return Pool(item, boxes, feats, associated, ~near)


def fit_ranker(pools, width, seed):
    rng = np.random.default_rng(seed)
    predictors, targets, weights = [], [], []
    for pool in pools:
        positives = np.flatnonzero(pool.positive >= 0)
        negative_pool = np.flatnonzero(pool.negative)
        negatives = rng.choice(negative_pool, min(NEG_PER_FILE, len(negative_pool)), replace=False)
        take = np.r_[positives, negatives]
        if len(take) == 0:
            continue
        event_counts = np.bincount(pool.positive[positives], minlength=len(pool.item.truth))
        positive_weights = 1 / event_counts[pool.positive[positives]]
        negative_weights = np.full(len(negatives), len(negative_pool)/max(1, len(negatives)))
        predictors.append(pool.features[take, :width])
        targets.append(np.r_[np.ones(len(positives), bool), np.zeros(len(negatives), bool)])
        weights.append(np.r_[positive_weights, negative_weights])
    x, y, w = map(np.concatenate, (predictors, targets, weights))
    assert y.any() and (~y).any()
    w[~y] *= NEG_POS_RATIO * w[y].sum() / w[~y].sum()
    w *= len(w) / w.sum()
    classifier = HistGradientBoostingClassifier(random_state=seed, **CONFIG)
    classifier.fit(x, y, sample_weight=w)
    return classifier


def rank(classifier, pool, width):
    return classifier.predict_proba(pool.features[:, :width])[:, 1] if len(pool.boxes) else np.empty(0)


def scored_file(pool, scores):
    item = pool.item
    return ScoredFile(item.key, item.fold, item.region.end, pool.boxes, scores)


def as_blocks(scored, items):
    blocks = []
    for file in scored:
        info = items[file.key]
        replaced = file.boxes.copy()
        replaced[:, 4] = file.scores
        blocks.append(Block(info.region, info.truth, replaced, replaced))
    return blocks


def report_score(scored, items, cutoff):
    blocks = as_blocks(scored, items)
    result = score(blocks, cutoff)
    result["detections"] = result["tp"] + result["fp"]
    result["detections_per_hour"] = result["detections"] / result["hours"]
    result["subgroups"] = {}
    t = Counter()
    n = Counter()
    for f in scored:
        local = cutoff[f.fold] if isinstance(cutoff, dict) else cutoff
        item = items[f.key]
        matches = prediction_hits(item, f.boxes[f.scores >= local])
        groups = subgroups(item)
        for name, mask in groups.items():
            t[name] += int(mask.sum())
            n[name] += int(mask[matches[matches >= 0]].sum())
    result["subgroups"] = {name: dict(hits=n[name], total=t[name]) for name in t}
    return result


def quantiles(values):
    if not len(values):
        return []
    return np.quantile(values, [0.1, 0.5, 0.9, 0.99]).tolist()


def confidence_dist(pools):
    hit, other = [], []
    for pool in pools:
        result = prediction_hits(pool.item, pool.boxes)
        hit.extend(pool.boxes[result >= 0, 4])
        other.extend(pool.boxes[result < 0, 4])
    return dict(matched=quantiles(hit), unmatched=quantiles(other), matched_n=len(hit),
                unmatched_n=len(other))


def run_fold(fold, items, evidence_dir, output, arms):
    start = time.monotonic()
    collection = [read_pool(item, fold, evidence_dir, "acoustic" in arms) for item in items]
    train = [p for p in collection if p.item.fold != fold]
    held = [p for p in collection if p.item.fold == fold]
    assert {x.item.key for x in train}.isdisjoint(x.item.key for x in held)
    assert all(x.positive is not None and x.negative is not None for x in train)
    assert all(x.positive is None and x.negative is None for x in held)
    assert sum(len(p.item.truth) for p in train + held) == 1074
    names = {x.key: x for x in items}
    conf = dict(train=confidence_dist(train), held=confidence_dist(held))
    print(f"outer {fold+1}: {len(train)} training / {len(held)} held recordings, "
          f"{sum(len(p.boxes) for p in train):,} train / {sum(len(p.boxes) for p in held):,} held proposals", flush=True)
    result = {}
    for arm in arms:
        mark = time.monotonic()
        model_path = output / "models" / arm / f"fold{fold+1}.joblib"
        calibration, predictions = [], []
        if arm == "cnn":
            calibration = [scored_file(p, p.boxes[:,4]) for p in train]
            predictions = [scored_file(p, p.boxes[:,4]) for p in held]
        else:
            width = len(META) + (len(FEATURES) if arm == "acoustic" else 0)
            for group in sorted({p.item.fold for p in train}):
                tune = [p for p in train if p.item.fold == group]
                fitting = [p for p in train if p.item.fold != group]
                assert len(fitting) + len(tune) == len(train)
                classifier = fit_ranker(fitting, width, SEED + fold*10 + group)
                calibration.extend(scored_file(p, rank(classifier, p, width)) for p in tune)
            classifier = fit_ranker(train, width, SEED + fold*10 + 9)
            predictions = [scored_file(p, rank(classifier, p, width)) for p in held]
            model_path.parent.mkdir(parents=True, exist_ok=True)
            joblib.dump(dict(model=classifier, width=width, train_folds=sorted({p.item.fold for p in train})),
                        model_path, compress=3)
        threshold = choose_cutoff(threshold_curve(as_blocks(calibration, names)))
        calib_hours = sum(x.frames for x in calibration) / SR / 3600
        calib_budgets = {rate: budget_cutoff([p.scores for p in calibration], int(rate * calib_hours))
                         for rate in (10, 50, 200)}
        for p in predictions:
            save_scores(output / "scores" / arm, p.key, p.fold, p.frames, p.boxes, p.scores)
        result[arm] = (dict(joint_recall=threshold, review_budgets=calib_budgets,
                            training_model_sha256=digest(model_path) if arm != "cnn" else None), predictions)
        print(f"outer {fold+1}: {arm}, calibrated at {threshold['cutoff']:.7g}, "
              f"{time.monotonic()-mark:.1f}s", flush=True)
    return result, conf


def review_curve(predictions, items, rate):
    hours = sum(x.frames for x in predictions) / SR / 3600
    cutoff = budget_cutoff([x.scores for x in predictions], math.floor(rate * hours))
    return report_score(predictions, items, cutoff)


def oracle_points(blocks, predictions, items):
    curve = threshold_curve(blocks)
    points = {}
    for required in (0.50, 0.80, 0.90):
        allowed = [x for x in curve if min(x["recalls"]) > required]
        if not allowed:
            points[str(required)] = None
            continue
        choice = max(allowed, key=lambda x: (x["precision"], min(x["recalls"]), x["cutoff"]))
        points[str(required)] = report_score(predictions, items, choice["cutoff"])
    return points, curve


def summarize(arm, preds, items, calibration, output, enable_export):
    score_blocks = as_blocks(preds, items)
    names = set(p.key for p in preds)
    assert names == set(items) and len(names) == len(preds)
    cuts = {fold: cal["joint_recall"]["cutoff"] for fold, cal in calibration.items()}
    trained = report_score(preds, items, cuts)
    train_budgets = {rate: report_score(preds, items, {k: v["review_budgets"][rate] for k, v in calibration.items()})
                     for rate in (10, 50, 200)}
    review = {rate: review_curve(preds, items, rate) for rate in RATES}
    oracle, curve = oracle_points(score_blocks, preds, items)
    point = "train_only_joint_recall"
    if enable_export:
        selected = export(preds, output / "raven" / arm / point, cuts, arm, point)
        assert selected == trained["detections"]
        for rate in (10, 50):
            point = f"review_{rate}_per_h"
            selected = export(preds, output / "raven" / arm / point, review[rate]["cutoff"], arm, point)
            assert selected == review[rate]["detections"]
    return dict(train_cutoffs=cuts, calibration=calibration, train_joint_recall=trained,
                train_review_budgets=train_budgets, held_matched_budget=review,
                oracle_joint_recall=oracle, oracle_curve=curve,
                full_pool=report_score(preds, items, 0.0))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--evidence-dir", type=Path, default=DEST)
    ap.add_argument("--output", type=Path, default=ARTIFACTS)
    ap.add_argument("--metadata-only", action="store_true")
    ap.add_argument("--skip-export", action="store_true", help="Suppress automatic Raven output")
    args = ap.parse_args()
    arms = ("cnn", "metadata") if args.metadata_only else ("cnn", "metadata", "acoustic")
    items = april_files()
    if "acoustic" in arms:
        present = {path.stem for path in args.evidence_dir.glob("*.npz")}
        assert present == {x.basename for x in items}, "Run the complete acoustic extraction first"
    all_results = {arm: [] for arm in arms}
    cal = {arm: {} for arm in arms}
    conf = {}
    for fold, dates in enumerate(APRIL_FOLDS):
        result, conf[fold] = run_fold(fold, items, args.evidence_dir, args.output, arms)
        for arm, (calibration, predictions) in result.items():
            all_results[arm].extend(predictions)
            cal[arm][fold] = calibration
    key_to_item = {x.key: x for x in items}
    results = {}
    for arm, predictions in all_results.items():
        results[arm] = summarize(arm, predictions, key_to_item, cal[arm], args.output, not args.skip_export)
        tp = results[arm]["train_joint_recall"]
        print(arm, "train calibration", tp["tp"], tp["fp"], "at", tp["detections_per_hour"], "review/h", flush=True)
    evidence = dict(
        generator=str(BASE), floor=FLOOR, held_date_pairs=APRIL_FOLDS, generator_weights={
            str(f+1): digest(BASE / f"fold{f+1}" / "base.pt") for f in range(4)},
        model_config=CONFIG, metadata=META, acoustic_features=FEATURES, sample_seed=SEED,
        negatives_per_file=NEG_PER_FILE, negative_weight_ratio=NEG_POS_RATIO,
        confidence_quantiles=[.10,.50,.90,.99], generator_confidence_distribution=conf, arms=results,
        source_sha256={file.name:digest(file) for file in sorted(HERE.glob("*.py"))},
    )
    dump(args.output / "ranker_metrics.json", evidence)


if __name__ == "__main__":
    with threadpool_limits(limits=4):
        main()
