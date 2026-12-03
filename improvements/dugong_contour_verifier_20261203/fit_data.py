"""Fit-side proposal labels, guarded review overlays, and bounded training crops."""
from collections import defaultdict
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from numba import njit

from common import CONFIG, FIT, GROUPS, HERE, KINDS, SR, allowed, atomic_npz, digest, verify_or_write
from features import cached
from generators import proposal_path, proposals_root
from views import HZ, TIME, Packed, training_views
from model import weak_points

NEGATIVE, STRONG, HARD, RANDOM = 0, 1, 2, 3
UNCERTAIN = -1
NOVEL = 2
ZERO = np.empty((0, 8))


def boxes_of(labels):
    return np.asarray([(x.start, x.end, x.low, x.high) for x in labels], float).reshape(-1, 4)


@njit(cache=True, nogil=True)
def overlap(box, truth):
    a, b, low, high = box[:4]
    t0, t1, f0, f1 = truth[:4]
    ti = min(t1, b) - max(t0, a)
    fi = min(f1, high) - max(f0, low)
    return ti / max(1e-9, max(t1, b) - min(t0, a)), fi / max(1e-9, max(f1, high) - min(f0, low))


@njit(cache=True, nogil=True)
def assign(boxes, truth, ambiguous, noise):
    associated = np.full(len(boxes), -1, np.int32)
    kind = np.full(len(boxes), RANDOM, np.int8)
    for j, box in enumerate(boxes):
        a, b, low, high = box[:4]
        near = False
        eligible = 0
        for i, target in enumerate(truth):
            if b < target[0] - .25 or a > target[1] + .25:
                continue
            near = True
            t, f = overlap(box, target)
            if t >= .30 and f >= .10:
                associated[j] = i
                eligible += 1
        if eligible >= 2:
            associated[j], kind[j] = -1, UNCERTAIN
        elif eligible == 1:
            kind[j] = NEGATIVE
        elif near:
            kind[j] = UNCERTAIN
        else:
            for target in ambiguous:
                if a < target[1] and b > target[0] and low < target[3] and high > target[2]:
                    kind[j] = UNCERTAIN
                    break
            if kind[j] == RANDOM:
                for target in noise:
                    if a < target[1] and b > target[0] and low < target[3] and high > target[2]:
                        kind[j] = STRONG
                        break
    return associated, kind


def read_overlay(path, fit, excluded):
    by_file = defaultdict(list)
    if path is None:
        return by_file
    payload = json.loads(path.read_text())
    if payload.get("schema") != "dugong-review-overlay-v1":
        raise ValueError(f"Unsupported review format: {path}")
    unique = defaultdict(list)
    for item in payload["items"]:
        group, ancestry = item["group"], item["acquisition_groups"]
        date = int(Path(item["recording"]).name[6:8])
        inferred_group = next(g for g in GROUPS if date in CONFIG["groups"][g])
        if group != inferred_group or group not in ancestry:
            raise ValueError(f"Inconsistent review group for {item['item_id']}")
        if group in fit and set(ancestry) <= set(fit):
            allowed(ancestry, fit, excluded)
            unique[item["unique_id"]].append(item)
    for items in unique.values():
        items.sort(key=lambda x: x["item_id"])
        first = items[0]
        class_sets = {frozenset(c for a in item["annotations"] for c in a["classes"]) for item in items}
        if len(class_sets) > 1:
            for item in items:
                for annotation in item["annotations"]:
                    by_file[item["recording"]].append({**annotation, "classes": ["uncertain"]})
        else:
            by_file[first["recording"]].extend(first["annotations"])
    return by_file


def review_assignment(boxes, truth, associated, status, kinds, reviews):
    info = {}
    targets = list(map(list, truth))
    target_types = list(kinds)
    for review in reviews:
        region = np.array((review["start_sample"] / SR, review["end_sample"] / SR,
                           review["low_hz"], review["high_hz"]), np.float64)
        classes = set(review["classes"])
        on = ((boxes[:, 0] < region[1]) & (boxes[:, 1] > region[0])
              & (boxes[:, 2] < region[3]) & (boxes[:, 3] > region[2]))
        if "uncertain" in classes or review["confidence"] != "high":
            status[on], associated[on] = UNCERTAIN, -1
            continue
        call = classes.intersection(KINDS)
        if len(call) == 1:
            subtype = KINDS.index(next(iter(call)))
            compatible = [(i, t*f) for i, t, f in
                          ((i, *overlap(np.asarray(candidate), region)) for i, candidate in enumerate(targets))
                          if t >= .30 and f >= .10]
            target_id = max(compatible, key=lambda x: x[1])[0] if compatible else len(targets)
            if target_id == len(targets):
                targets.append(region.tolist())
                target_types.append(subtype)
            for j in np.flatnonzero(on):
                t, f = overlap(boxes[j], region)
                if t >= .30 and f >= .10 and associated[j] in (-1, target_id) and status[j] != UNCERTAIN:
                    associated[j], status[j] = target_id, NEGATIVE
                    info[j] = ("positive", region, review.get("points", []))
                elif associated[j] in (-1, target_id) and status[j] == UNCERTAIN:
                    # An explicit review may recover an otherwise weakly masked crop,
                    # but never a proposal that competes with two Raven rectangles.
                    if t >= .30 and f >= .10 and sum(overlap(boxes[j], np.asarray(p))[0] >= .30
                                                      for p in targets) == 1:
                        associated[j], status[j] = target_id, NEGATIVE
                        info[j] = ("positive", region, review.get("points", []))
        elif not call:
            # Explicit negative only if the proposal center and at least 80% of
            # its time-frequency rectangle lie inside the reviewed region.
            a, b, lo, hi, _, _, center, _ = boxes.T
            enclosed = (np.minimum(b, region[1]) - np.maximum(a, region[0]) >= .8 * (b-a)) & (
                np.minimum(hi, region[3]) - np.maximum(lo, region[2]) >= .8 * (hi-lo))
            valid = np.flatnonzero(on & enclosed & (center >= region[0]) & (center < region[1])
                                   & (associated < 0) & (status != UNCERTAIN))
            status[valid] = STRONG
            for j in valid:
                info[j] = ("negative", region, [])
    return np.asarray(targets, float).reshape(-1, 4), target_types, info


def jitter_boxes(truth, types, region, floor, rng):
    rows = []
    for (a, b, low, high), subtype in zip(truth, types):
        duration = b-a
        width = high-low
        a = np.clip(a + rng.uniform(-.20, .12)*duration, 0, region.end / SR)
        b = np.clip(b + rng.uniform(-.12, .20)*duration, 0, region.end / SR)
        low = np.clip(low + rng.uniform(-.16, .1)*width, 0, SR/2)
        high = np.clip(high + rng.uniform(-.1, .16)*width, 0, SR/2)
        rows.append((a, b, low, high, rng.uniform(floor, .25), subtype, (a+b)/2, int(duration > .26)))
    return np.asarray(rows, dtype=np.float64).reshape(-1, 8)


@dataclass
class Shard:
    record: object
    region: object
    group: str
    boxes: np.ndarray
    features: np.ndarray
    targets: np.ndarray
    status: np.ndarray
    target_rect: np.ndarray
    target_kind: np.ndarray
    synthetic_jitter: np.ndarray
    reviews: dict
    dense_rows: np.ndarray
    packed: Packed | None = None
    trace_points: np.ndarray | None = None
    human_points: np.ndarray | None = None
    reviewed_bg: np.ndarray | None = None

    @property
    def key(self):
        return self.record.key


def pick(rng, rows, count):
    return rng.choice(rows, min(count, len(rows)), replace=False)


def source_inputs(output, records, regions, inventory, cross, excluded):
    for group, generator in sorted(cross.items()):
        root = proposals_root(output, generator, group)
        lineage = json.loads((root / "lineage.json").read_text())
        sources = lineage["generator_groups"]
        allowed(sources + [group], cross, excluded)
        if group in sources or set(sources) != set(generator) or lineage["audio_group"] != group:
            raise ValueError(f"Non-held training proposal shard: {generator} -> {group}")
        for region in regions[group]:
            proposal = proposal_path(output, generator, group, region.key)
            if json.loads(proposal.with_suffix(".input.json").read_text()) != inventory["recordings"][region.key]:
                raise ValueError(f"Proposal identity changed: {proposal}")
            yield records[region.key], region, group, proposal


def prepare_one(task):
    record, region, group, proposal, floor, cache, identity, reviews, seed = task
    if not region.end:
        return None
    rng = np.random.default_rng(seed)
    with np.load(proposal, allow_pickle=False) as stored:
        reduced = stored["reduced"]
    boxes = reduced[reduced[:, 4] >= floor]
    truth = boxes_of(record.targets)
    kinds = [KINDS.index(label.kind) for label in record.targets]
    ambiguous = boxes_of([x for x in record.labels if x.kind in ("ambiguous", "mixed", "whistle")])
    noise = boxes_of([x for x in record.labels if x.kind in ("boat", "pulse", "harmonic")])
    target, status = assign(boxes, truth, ambiguous, noise)
    target_boxes, kinds, reviewed = review_assignment(boxes, truth, target, status, kinds, reviews)

    real_count = len(boxes)
    counts = np.bincount(target[target >= 0], minlength=len(target_boxes))
    # Supplement with a single true-box jitter where the training generator
    # supplied <2 usable proposals. The scoring generator never uses a Raven crop.
    unrepresented = np.flatnonzero(counts < 2)
    jitter = jitter_boxes(target_boxes[unrepresented], np.asarray(kinds, int)[unrepresented], region, floor, rng)
    if len(jitter):
        for i, target_id in enumerate(unrepresented):
            extra = jitter[i]
            # Keep overlapping frequency-distinct calls. Suppress an artificial
            # positive when two eligible Raven events truly compete.
            eligible = sum(t >= .30 and f >= .10 for t, f in
                           (overlap(extra, box) for box in target_boxes))
            if eligible == 1:
                reviewed[real_count + i] = ("jitter", target_boxes[target_id], [])
            else:
                unrepresented[i] = -1
        boxes = np.concatenate((boxes, jitter))
        target = np.concatenate((target, unrepresented))
        status = np.concatenate((status, np.where(unrepresented >= 0, NEGATIVE, UNCERTAIN)))
    verified = np.array([idx for idx, v in reviewed.items() if v[0] == "negative"], dtype=int)
    strong = np.flatnonzero((status == STRONG) & ~np.isin(np.arange(len(boxes)), verified))
    ordinary = np.flatnonzero(status == RANDOM)
    if len(ordinary):
        high = np.quantile(boxes[ordinary, 4], .94)
        hard = ordinary[boxes[ordinary, 4] >= high]
    else:
        hard = ordinary
    random_pool = np.setdiff1d(ordinary, hard, assume_unique=True)
    pos = np.flatnonzero(target >= 0)
    dense_pos = []
    for event in np.unique(target[pos]):
        hits = pos[target[pos] == event]
        read = np.array([p for p in hits if reviewed.get(p, ("standard",))[0] == "positive"], dtype=int)
        dense_pos.extend(np.r_[read[:3], pick(rng, np.setdiff1d(hits, read), 3)].tolist())
    dense = np.unique(np.r_[dense_pos, verified, pick(rng, strong, 18), pick(rng, hard, 39),
                            pick(rng, random_pool, 39)]).astype(int)
    if not len(dense):
        return None
    classifier = np.unique(np.r_[dense, pos, pick(rng, ordinary, 1300), pick(rng, strong, 100)]).astype(int)
    matrix = cached(cache / f"{record.key}.features.npz", record, region, boxes[classifier],
                    digest(proposal), identity, floor)
    dense_in_classifier = np.searchsorted(classifier, dense)
    pos_in_classifier = target[classifier]
    info = {i: reviewed[j] for i, j in enumerate(classifier) if j in reviewed}
    category = status[classifier].copy()
    category[np.isin(classifier, hard)] = HARD
    # Jitter is provenance-only, never presented as a true generator output.
    return Shard(record, region, group, boxes[classifier], matrix, pos_in_classifier, category,
                 target_boxes, np.asarray(kinds), classifier >= real_count, info, dense_in_classifier)


def add_views(shard, crop_root, trace=True):
    dense = shard.dense_rows
    path = crop_root / f"{shard.key}.npz"
    verify_or_write(path.with_suffix(".receipt.json"), dict(
        audio=str(shard.record.path), modified_ns=shard.record.path.stat().st_mtime_ns,
        boxes_sha256=sha256(shard.boxes[dense].tobytes()).hexdigest(),
        source={name: digest(HERE / name) for name in ("views.py", "fit_data.py")}))
    if path.exists():
        with np.load(path, allow_pickle=False) as f:
            shard.packed = Packed(**{name: f[name] for name in f.files})
    else:
        shard.packed = training_views(shard.record, shard.region, shard.boxes[dense])
        atomic_npz(path, **shard.packed.arrays())
    geometry = np.full((len(dense), 4), np.nan)
    pos = shard.targets[dense] >= 0
    geometry[pos] = shard.target_rect[shard.targets[dense][pos]]
    shard.trace_points = weak_points(shard.packed, geometry) if trace else np.full(
        shard.packed.local.shape[::2][:2], -1, np.int16)
    shard.human_points = np.zeros_like(shard.trace_points, dtype=bool)
    shard.reviewed_bg = np.full((len(dense), 4), np.nan)
    if not trace:
        return shard
    for k, (i, frame, frequency) in enumerate(shard.packed.local_index):
        review = shard.reviews.get(dense[i])
        if review is None:
            continue
        kind, region, points = review
        if kind == "negative":
            shard.reviewed_bg[i] = region
        elif kind == "positive" and points:
            shard.trace_points[k, :] = -1  # all unsampled human frames remain unknown.
            for point in points:
                t = round(point["sample"] / SR / TIME) - frame
                f = round(point["frequency_hz"] / HZ) - frequency
                if (0 <= t < shard.trace_points.shape[1] and 0 <= f < shard.packed.local.shape[-1]
                        and shard.packed.local[k, 9, t, f]):
                    shard.trace_points[k, t] = f
                    shard.human_points[k, t] = True
    return shard


def training_summary(shards):
    return dict(
        recordings=len(shards), groups=sorted({s.group for s in shards}),
        events=int(sum(len(set(s.targets[s.targets >= 0])) for s in shards)),
        positive_boxes=int(sum((s.targets >= 0).sum() for s in shards)),
        jitter_positive_boxes=int(sum(((s.targets >= 0) & s.synthetic_jitter).sum() for s in shards)),
        weak_background=int(sum((s.targets < 0).sum() for s in shards)),
        explicit_reviewed_background=sum(sum(x[0] == "negative" for x in s.reviews.values()) for s in shards),
        explicit_reviewed_positives=sum(sum(x[0] == "positive" for x in s.reviews.values()) for s in shards),
        dense_examples=sum(len(s.dense_rows) for s in shards),
        weak_trace_points=sum(int((s.trace_points >= 0).sum() - s.human_points.sum()) for s in shards if s.trace_points is not None),
        sparse_reviewed_points=sum(int(s.human_points.sum()) for s in shards if s.human_points is not None))
