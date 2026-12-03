"""Train a fit-group-only acoustic miner on hand-specified proposal geometry."""
import json
from pathlib import Path

import joblib
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits

from common import GROUPS, HERE, SR, allowed, digest, verify_or_write
from features import FEATURES, META, cached, predict
from fit_data import boxes_of, jitter_boxes
from ranker import CONFIG as TREE_CONFIG


def random_rectangles(record, group_truth, rng, count=48):
    size = min(record.frames / SR, 30.)
    if not len(group_truth) or size <= 0:
        return np.empty((0, 8))
    local = [x for x in record.labels if x.kind not in ("pulse", "boat", "harmonic", "checkpoint")]
    rows = []
    for _ in range(count * 8):
        a, b, lo, hi = group_truth[rng.integers(len(group_truth))]
        duration, width = b-a, hi-lo
        center = rng.uniform(0., record.frames/SR)
        start, end = max(0., center-duration/2), min(record.frames/SR, center+duration/2)
        if any(x.start < end + .25 and x.end > start - .25 for x in local):
            continue
        shift = rng.uniform(-1200., 1200.)
        low = np.clip(lo + shift, 250., 16000. - width)
        rows.append((start, end, low, low + width, .1, 0., center, int(duration > .26)))
        if len(rows) >= count:
            break
    return np.asarray(rows, dtype=np.float64).reshape(-1, 8)


def mine_group(root, group, records, regions, inventory, seed, floor):
    model_path = root / group / "miner.joblib"
    ancestry = dict(group=group, seed=seed, floor=floor, source=digest(HERE / "mining.py"),
                    inventory={r.key: inventory["recordings"][r.key] for r in regions[group]},
                    design="single own-group true-box jitter and uniform time without label overlap")
    verify_or_write(model_path.with_suffix(".fit.json"), ancestry)
    if model_path.exists():
        return joblib.load(model_path), digest(model_path)
    rng = np.random.default_rng(seed + GROUPS.index(group))
    group_truth = boxes_of([label for r in regions[group] for label in records[r.key].targets])
    matrices, labels = [], []
    for region in regions[group]:
        if not region.end:
            continue
        record = records[region.key]
        truth = boxes_of(record.targets)
        pos = jitter_boxes(truth, [int(x.kind == "trill") for x in record.targets], region, floor, rng)
        neg = random_rectangles(record, group_truth, rng)
        if len(pos) + len(neg):
            x = cached(root / group / "features" / f"{region.key}.npz", record, region,
                       np.r_[pos, neg], "independent-hand-boxes", inventory["recordings"][region.key], floor)
            matrices.append(x[:, len(META):])
            labels.append(np.r_[np.ones(len(pos), bool), np.zeros(len(neg), bool)])
    y = np.concatenate(labels)
    allocator = np.where(y, max(1., (len(y)-y.sum()) / y.sum() / 4), 1.)
    miner = HistGradientBoostingClassifier(random_state=seed, **TREE_CONFIG)
    with threadpool_limits(limits=4):
        miner.fit(np.concatenate(matrices), y, sample_weight=allocator)
    pending = model_path.with_suffix(".tmp")
    joblib.dump(miner, pending)
    pending.replace(model_path)
    return miner, digest(model_path)


def mine(root, cross, shards, output, records, regions, inventory, seed, floor):
    chosen, source = {}, {}
    models = {g: mine_group(root, g, records, regions, inventory, seed, floor)
              for g in sorted(set(cross.values()))}
    for shard in shards:
        source_group = cross[shard.group]
        allowed(source_group, cross, (shard.group,))
        model, checksum = models[source_group]
        negative = np.flatnonzero(shard.targets < 0)
        p = predict(model, shard.features[negative, len(META):])
        selected = []
        if len(p):
            pulse = shard.features[negative, len(META)+FEATURES.index("broadband_transient_fraction")]
            persistence = shard.features[negative, len(META)+FEATURES.index("off_box_tone_fraction")]
            texture = np.argmax(np.c_[2*pulse, persistence, np.full(len(p), .10)], axis=1)
            for code in range(3):
                eligible = np.flatnonzero(texture == code)
                upper = eligible[np.argsort(-p[eligible], kind="stable")[:8]]
                rest = np.setdiff1d(eligible, upper)
                boundary = rest[np.argsort(abs(p[rest]-.5), kind="stable")[:4]]
                selected.extend(negative[np.r_[upper, boundary]].tolist())
        chosen[shard.key] = np.asarray(selected, dtype=int)
        source[shard.key] = dict(source_group=source_group, sha256=checksum, indices=selected)
    verify_or_write(output / "mining.json",
                    dict(rounds=1, covered_files=len(chosen), source=source,
                         sampling="up to 8 high-score and 4 near-score-.5 per file and texture"))
    return chosen
