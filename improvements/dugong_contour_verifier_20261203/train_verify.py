"""Balanced proposal training and the single fit-only confuser-mining round."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import math
import time

import joblib
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits
import torch
from torch.nn import functional as F

from common import CONFIG, FIT, HERE, allowed, digest, dump, verify_or_write
from features import META, TABULAR, predict
from fit_data import HARD, RANDOM, STRONG, add_views, training_summary
from model import TraceTargets, Verifier, merge, tensors, trace_loss
from ranker import CONFIG as TREE_CONFIG
from training import atomic_torch

MINED_EPOCHS = 4
ARCH_ARMS = ("event", "trace", "trace_mined", "trace_second", "trace_synthetic", "event_audio_only")


def tree(shards, width, seed):
    x, y, w = [], [], []
    for shard in shards:
        target = shard.targets
        y.append(target >= 0)
        counts = np.bincount(target[target >= 0], minlength=len(shard.target_kind))
        weights = np.full(len(target), FIT["weak_negative_weight"], dtype=np.float64)
        for idx, value in shard.reviews.items():
            if value[0] == "negative" and target[idx] < 0:
                weights[idx] = 1.
        pos = target >= 0
        weights[pos] = 1. / counts[target[pos]]
        x.append(shard.features[:, :width])
        w.append(weights)
    values, labels, weights = (np.concatenate(all_rows) for all_rows in (x, y, w))
    # Fit bias only. Natural-prevalence calibration determines field cuts.
    weights[~labels] *= 30. * weights[labels].sum() / weights[~labels].sum()
    weights *= len(weights) / weights.sum()
    classifier = HistGradientBoostingClassifier(random_state=seed, **TREE_CONFIG)
    with threadpool_limits(limits=4):
        classifier.fit(values, labels, sample_weight=weights)
    return classifier


def write_tree(path, classifier, width):
    pending = path.with_suffix(".partial")
    joblib.dump(dict(model=classifier, width=width, features=list(TABULAR[:width])), pending)
    pending.replace(path)


class Sampling:
    """Draw group, recording, bout, target, then a proposal within that target."""
    def __init__(self, shards, mined=None, augmentation=()):
        self.shards = shards
        self.synthetic_start = len(shards) - len(augmentation)
        self.groups = defaultdict(list)
        self.positives = defaultdict(list)
        self.negatives = {phase: defaultdict(list) for phase in (STRONG, HARD, RANDOM)}
        self.verified = defaultdict(list)
        for j, shard in enumerate(shards):
            dense = shard.dense_rows
            pos = shard.targets[dense]
            status = shard.status[dense]
            if j < self.synthetic_start:
                self.groups[shard.group].append(j)
                by_event = {k: np.flatnonzero(pos == k) for k in np.unique(pos[pos >= 0])}
                last = -math.inf
                bout = -1
                grouped = defaultdict(lambda: defaultdict(list))
                for k in sorted(by_event, key=lambda k: shard.target_rect[k, 0]):
                    a, b, *_ = shard.target_rect[k]
                    if a-last > 30:
                        bout += 1
                    last = max(last, b)
                    grouped[int(shard.target_kind[k])][bout].append(by_event[k])
                for subtype, bouts in grouped.items():
                    self.positives[(shard.group, subtype)].append((j, list(bouts.values())))
                for phase in self.negatives:
                    mask = (pos < 0) & (status == phase)
                    if phase == HARD and mined and shard.key in mined:
                        mask = np.isin(dense, mined[shard.key]) & (pos < 0)
                    if mask.any():
                        self.negatives[phase][shard.group].append((j, np.flatnonzero(mask)))
                reviewed = np.asarray([k for k, q in enumerate(dense)
                                       if shard.reviews.get(q, ("none",))[0] == "negative"], int)
                if len(reviewed):
                    self.verified[shard.group].append((j, reviewed))

    @staticmethod
    def choose(rng, items):
        return items[rng.integers(len(items))]

    def positive(self, rng, subtype):
        groups = [g for g, k in self.positives if k == subtype]
        if not groups:
            subtype = 1-subtype
            groups = [g for g, k in self.positives if k == subtype]
        group = self.choose(rng, groups)
        file, bouts = self.choose(rng, self.positives[group, subtype])
        candidates = self.choose(rng, self.choose(rng, bouts))
        return file, int(self.choose(rng, candidates))

    def negative(self, rng, desired, verified=False):
        pools = ([self.verified] if verified else []) + [
            self.negatives[key] for key in dict.fromkeys((desired, RANDOM, HARD, STRONG))]
        groups = next((p for p in pools if p), None)
        if groups is None:
            raise ValueError("No permitted negative training proposals")
        j, candidates = self.choose(rng, groups[self.choose(rng, sorted(groups))])
        return j, int(self.choose(rng, candidates))

    def draw(self, rng):
        known = 0
        sample = []
        for i in range(FIT["batch"]):
            if i < 16:
                if i < 4 and self.synthetic_start < len(self.shards):
                    j = rng.integers(self.synthetic_start, len(self.shards))
                    item = (int(j), 0)
                else:
                    item = self.positive(rng, int(i % 3 == 2))
            else:
                phase = (STRONG if i < 32 else HARD if i < 48 else RANDOM)
                item = self.negative(rng, phase, verified=i < 32 and known < 4)
                shard = self.shards[item[0]]
                known += shard.reviews.get(shard.dense_rows[item[1]], ("none",))[0] == "negative"
            sample.append(item)
        return sample

    def batch(self, sample, device, arm):
        grouped = defaultdict(list)
        for file, row in sample:
            grouped[file].append(row)
        packed, features, targets, weights, kinds, points, human, background = [], [], [], [], [], [], [], []
        exposed = Counter()
        for j, rows in grouped.items():
            shard = self.shards[j]
            subset = np.asarray(rows, dtype=int)
            selected = shard.dense_rows[subset]
            pack = shard.packed.subset(subset)
            packed.append((pack, len(subset)))
            features.append(shard.features[selected])
            events = shard.targets[selected]
            positive = events >= 0
            targets.append(positive)
            by_class = np.full(len(events), -1, dtype=np.int64)
            by_class[positive] = shard.target_kind[events[positive]]
            kinds.append(by_class)
            weight = np.where(positive, 1., FIT["weak_negative_weight"]).astype(np.float32)
            for k, row in enumerate(selected):
                review = shard.reviews.get(row, ("none",))[0]
                if review == "negative":
                    weight[k] = 1.
                    exposed[("verified_negative", shard.key)] += 1
                if events[k] >= 0:
                    exposed[("positive", f"{shard.key}:{events[k]}")] += 1
                else:
                    exposed[("negative", shard.key)] += 1
            weights.append(weight)
            old_owners = shard.packed.local_index[:, 0]
            ti, tj = (np.searchsorted(old_owners, subset, side=side) for side in ("left", "right"))
            take = np.concatenate([np.arange(a, b) for a, b in zip(ti, tj)])
            points.append(shard.trace_points[take])
            human.append(shard.human_points[take])
            background.append(shard.reviewed_bg[subset])
        pack = merge(packed)
        x = np.concatenate(features)
        if arm == "event_audio_only":
            x[:] = 0.
        return (pack, tensors(pack, x, device),
                torch.as_tensor(np.concatenate(targets), dtype=torch.float32, device=device),
                torch.as_tensor(np.concatenate(weights), device=device),
                torch.as_tensor(np.concatenate(kinds), device=device),
                TraceTargets(np.concatenate(points), np.concatenate(human), np.concatenate(background)), exposed)


def network_fit(path, shards, arm, seed, device, provenance, previous=None, mined=None, augmentation=()):
    trace = arm.startswith("trace")
    if path.exists():
        return
    start = time.monotonic()
    torch.manual_seed(seed)
    net = Verifier(len(TABULAR), trace=trace).to(device, memory_format=torch.channels_last)
    if previous is not None:
        net.load_state_dict(torch.load(previous, map_location=device, weights_only=True)["model"])
    else:
        x = np.concatenate([s.features for s in shards])
        net.mean.copy_(torch.from_numpy(x.mean(0)))
        net.scale.copy_(torch.from_numpy(x.std(0).clip(.001)))
        if arm == "event_audio_only":
            net.mean.zero_()
            net.scale.fill_(1.)
    lr = FIT["learning_rate"] if previous is None else 1e-4
    epochs = FIT["epochs"] if previous is None else MINED_EPOCHS
    optimizer = torch.optim.AdamW(net.parameters(), lr=lr, weight_decay=1e-3, fused=device.type=="cuda")
    progress = path.with_suffix(".in_progress.pt")
    exposure = Counter()
    first = 0
    if progress.exists():
        stored = torch.load(progress, map_location=device, weights_only=True)
        if stored["provenance"] != provenance:
            raise ValueError(f"Checkpoint provenance changed: {progress}")
        net.load_state_dict(stored["model"])
        optimizer.load_state_dict(stored["optimizer"])
        first = stored["epoch"]
        exposure = Counter({tuple(k): v for k, v in stored["exposure"]})
    sampler = Sampling(shards + list(augmentation), mined=mined, augmentation=augmentation)
    for epoch in range(first, epochs):
        begin = time.monotonic()
        rng = np.random.default_rng(seed + 1009*epoch + (4099 if previous else 0))
        torch.manual_seed(int(rng.integers(2**31)))
        total_loss = 0.
        net.train()
        for step in range(FIT["steps_per_epoch"]):
            batch = sampler.draw(rng)
            pack, x, y, w, kind, trace_target, seen = sampler.batch(batch, device, arm)
            optimizer.zero_grad(set_to_none=True)
            with torch.autocast(device.type, dtype=torch.bfloat16, enabled=device.type == "cuda"):
                logits, maps = net(*x, need_trace=trace)
            event_loss = (F.binary_cross_entropy_with_logits(logits[:, 0].float(), y, reduction="none")*w).sum()/w.sum()
            call = kind >= 0
            auxiliary = F.binary_cross_entropy_with_logits(logits[call, 1].float(), kind[call].float())
            loss = event_loss + .10*auxiliary
            if trace:
                loss = loss + FIT["trace_weight"]*trace_loss(maps, pack, trace_target, device)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 5.)
            optimizer.step()
            total_loss += loss.detach().item()
            exposure.update(seen)
        average = total_loss / FIT["steps_per_epoch"]
        if not math.isfinite(average):
            raise FloatingPointError(f"{arm} epoch {epoch+1}: {average}")
        print(f"{path.parent.name}/{arm} {epoch+1}/{epochs} loss {average:.5f} "
              f"{time.monotonic()-begin:.2f}s", flush=True)
        data = dict(model=net.state_dict(), width=len(TABULAR), trace=trace, provenance=provenance,
                    without_tabular=arm == "event_audio_only",
                    epoch=epoch+1, exposure=[[list(k), v] for k, v in sorted(exposure.items())])
        atomic_torch(progress, dict(**data, optimizer=optimizer.state_dict()))
    if first == epochs:
        data = {key: val for key, val in stored.items() if key != "optimizer"}
    atomic_torch(path, data)
    progress.unlink(missing_ok=True)
    dump(path.with_suffix(".training.json"), dict(
        arm=arm, seed=seed, seconds=time.monotonic()-start, epochs=epochs, lr=lr,
        positives=sum(k[0] == "positive" for k in exposure), negative_files=sum(k[0] == "negative" for k in exposure),
        draws=dict(Counter({phase: sum(v for (key, _), v in exposure.items() if key == phase)
                           for phase in ("positive", "negative", "verified_negative")})),
        cuda_peak_bytes=torch.cuda.max_memory_allocated() if device.type == "cuda" else 0))
