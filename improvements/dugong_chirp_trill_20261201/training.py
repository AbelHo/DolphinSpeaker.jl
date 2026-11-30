"""Guarded audio sampling, center supervision, fitting, and hard-negative mining."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import math
from pathlib import Path
import time

import numpy as np
from scipy.ndimage import affine_transform
import soundfile as sf
import torch
import torch.nn.functional as F

from corpus import ALIGN, HOP, KINDS, SR, center, read
from detector import Detector, HIGH, LOW, STEPS, Spectrogram, regression, scan, support
from run_job import log_error

SEED = 20261201
BATCH = 8
MICROBATCH = 4
BASE_EPOCHS = 30
MINED_EPOCHS = 10
CORE_FRAMES = 320
# Coarse long receptive radius is 255 coarse steps plus the shared encoder.
HALO_FRAMES = 1040
CLIP_FRAMES = CORE_FRAMES + 2 * HALO_FRAMES
CORE_SAMPLES = CORE_FRAMES * HOP


def atomic_npz(path, **arrays):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(".partial.npz")
    np.savez_compressed(temp, **arrays)
    temp.replace(path)


def atomic_torch(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(".partial.pt")
    torch.save(data, temp)
    temp.replace(path)


def overlap(labels, start, stop):
    return any(label.start < stop and label.end > start for label in labels)


class Sampler:
    def __init__(self, records, regions, recipe):
        self.records = records
        self.recipe = recipe
        self.regions = [r for r in regions if r.end > r.start]
        sizes = np.asarray([r.end - r.start for r in self.regions], dtype=np.float64)
        self.probabilities = sizes / sizes.sum()
        self.targets = {}
        self.ambiguities = {}
        self.groups = {kind: [] for kind in KINDS}
        for r in self.regions:
            record = records[r.key]
            targets = sorted((label for label in record.targets if r.contains(center(label))), key=center)
            self.targets[r] = targets
            self.ambiguities[r] = [label for label in record.labels if label.kind in ("ambiguous", "mixed", "whistle")]
            bouts = []
            last = -math.inf
            for label in targets:
                if label.start - last > 30:
                    bouts.append([])
                bouts[-1].append(label)
                last = max(last, label.end)
            for bout in bouts:
                for kind in KINDS:
                    selected = [label for label in bout if label.kind == kind]
                    if selected:
                        self.groups[kind].append((r, selected))
        assert all(self.groups.values())
        self.chirps = sum(label.kind == "chirp" for labels in self.targets.values() for label in labels)
        expected = sum(any(r.key == key and r.contains(center(label)) for r in self.regions)
                       for key, record in records.items() for label in record.targets)
        assert sum(map(len, self.targets.values())) == expected
        self.hard = []

    def background(self, rng, radius=CORE_SAMPLES):
        for _ in range(500):
            region = self.regions[rng.choice(len(self.regions), p=self.probabilities)]
            sample = rng.integers(region.start, region.end)
            labels = self.targets[region] + self.ambiguities[region]
            if not overlap(labels, (sample - radius) / SR, (sample + radius) / SR):
                return region, sample
        raise ValueError("Could not sample a label-free background window")

    def choose(self, rng, index, mining):
        slot = index % 12
        if slot < 6:
            kind = KINDS[slot % 3 == 2]
            groups = self.groups[kind]
            region, labels = groups[rng.integers(len(groups))]
            label = labels[rng.integers(len(labels))]
            return region, center(label), 1.0
        if slot < 9 and mining and self.hard:
            region, sample = self.hard[rng.integers(len(self.hard))]
            return region, sample, self.recipe.get("mine_weight", 0.55)
        region, sample = self.background(rng)
        return region, sample, 0.25

    def example(self, task):
        seed, index, mining = task
        rng = np.random.default_rng(seed)
        region, point, weight = self.choose(rng, index, mining)
        # Frame t=0 in the supervised core stays on the full-file 16 ms grid.
        proposed = point - rng.uniform(0.15, 0.85) * CORE_SAMPLES
        start = int(round(proposed / ALIGN)) * ALIGN
        feat_start = start - HALO_FRAMES * HOP
        a, b = support(feat_start, CLIP_FRAMES)
        speed = rng.uniform(0.94, 1.06) if rng.random() < 0.65 else 1.0
        if speed == 1.0:
            pcm = read(self.records[region.key], a, b, region)
        else:
            read_a = math.floor(start + (a - start) * speed)
            read_b = math.ceil(start + (b - start) * speed) + 2
            src = read(self.records[region.key], read_a, read_b, region)
            pcm = affine_transform(src, [speed], offset=start + (a - start) * speed - read_a,
                                   output_shape=(b - a,), order=1, prefilter=False)
        if rng.random() < 0.45:
            radius = (b - a + 1) // 2 if self.recipe.get("clean_donor") else CORE_SAMPLES
            donor, point = self.background(rng, radius)
            donor_start = int(point) - (b - a) // 2
            mix = read(self.records[donor.key], donor_start, donor_start + b - a, donor)
            pcm += np.float32(rng.uniform(0.10, 0.45)) * mix
        pcm *= np.float32(10 ** rng.uniform(-0.3, 0.3))
        boxes = []
        for label in self.targets[region]:
            c = ((center(label) - start) / speed) / HOP
            if 0 <= c < CORE_FRAMES:
                boxes.append((c, (label.end - label.start) / speed, label.low * speed, label.high * speed,
                              KINDS.index(label.kind)))
        ambiguous = []
        for label in self.ambiguities[region]:
            lo = ((label.start * SR - start) / speed) / HOP
            hi = ((label.end * SR - start) / speed) / HOP
            if lo < CORE_FRAMES and hi > 0:
                ambiguous.append((lo, hi, label.low * speed, label.high * speed))
        r0 = ((region.start - start) / speed) / HOP
        r1 = ((region.end - start) / speed) / HOP
        return pcm, boxes, ambiguous, (r0, r1), weight

    def collect_hard(self, rows, region, bins, minimum=0.05):
        record = self.records[region.key]
        exclusion = [x for x in record.labels if x.kind not in ("checkpoint", "boat")]
        selected = {}
        for row in rows:
            if row[4] < minimum or overlap(exclusion, row[0] - 0.05, row[1] + 0.05):
                continue
            bucket = int(row[6] / bins)
            if bucket not in selected or row[4] > selected[bucket][4]:
                selected[bucket] = row
        self.hard.extend((region, row[6] * SR) for row in selected.values())


def eligible(duration, head):
    return (duration <= 0.320 if head == 0 else duration >= 0.200)


def encode(boxes, ambiguous, valid, weight, head, nf=None):
    step = STEPS[head]
    nf = (48, 12)[head] if nf is None else nf
    nt = CORE_FRAMES // step
    hz = (HIGH - LOW) / nf
    heat = np.zeros((nt, nf), np.float32)
    mask = np.full_like(heat, weight)
    mask[:max(0, math.ceil(valid[0] / step))] = 0
    mask[max(0, math.ceil(valid[1] / step)):] = 0
    for a, b, low, high in ambiguous:
        f0 = max(0, math.floor((low - LOW) / hz) - 1)
        f1 = min(nf, math.ceil((high - LOW) / hz) + 1)
        mask[max(0, math.floor(a / step)):min(nt, math.ceil(b / step)), f0:f1] = 0
    entries = []
    used = set()
    for c, duration, low, high, kind in boxes:
        # The other head must not learn to reject a known call.
        f = int(np.clip(math.floor(((low + high) / 2 - LOW) / hz), 0, nf - 1))
        t = min(nt - 1, round(c / step))
        tau = float(np.clip(duration / (step * HOP / SR) / 7, 0.65, 5))
        t0, t1 = max(0, t - math.ceil(3 * tau)), min(nt, t + math.ceil(3 * tau) + 1)
        if not eligible(duration, head):
            mask[t0:t1, max(0, f - 1):min(nf, f + 2)] = 0
            continue
        while (t, f) in used and f + 1 < nf:
            f += 1
        if (t, f) in used:
            continue
        used.add((t, f))
        f0, f1 = max(0, f - 2), min(nf, f + 3)
        gauss = np.exp(-0.5 * (((np.arange(t0, t1) - t) / tau)[:, None] ** 2
                                + ((np.arange(f0, f1) - f) / 0.72)[None, :] ** 2))
        heat[t0:t1, f0:f1] = np.maximum(heat[t0:t1, f0:f1], gauss)
        anchor = LOW + (f + 0.5) * hz
        entries.append((t, f, c / step - t, duration / 2, max(10, anchor - low), max(10, high - anchor),
                        kind, 0.5 if 0.200 <= duration <= 0.320 else 1.0))
    return heat, mask, entries


def head_loss(output, examples, head, iou_weight):
    device = output.device
    begin = HALO_FRAMES // STEPS[head]
    nt = CORE_FRAMES // STEPS[head]
    output = output[:, :, begin:begin + nt].float()
    heat, masks, rows = [], [], []
    for i, (_, boxes, ambiguity, valid, weight) in enumerate(examples):
        h, m, encoded = encode(boxes, ambiguity, valid, weight, head, output.shape[-1])
        heat.append(h)
        masks.append(m)
        rows.extend((i, *row) for row in encoded)
    y = torch.as_tensor(np.stack(heat), device=device)
    mask = torch.as_tensor(np.stack(masks), device=device)
    logits = output[:, 0]
    p = logits.sigmoid()
    negative = (F.softplus(logits) * p.square() * (1 - y).pow(4) * mask).sum()
    if not rows:
        return negative / 2
    vals = torch.as_tensor(rows, dtype=torch.float32, device=device)
    batch, t, f = vals[:, :3].long().T
    delta, duration, low, high, kind, weight = vals[:, 3:].T
    z = output[batch, :, t, f]
    prediction = z[:, 0].sigmoid()
    ttl = weight.sum().clamp_min(2.0)
    positive = (F.softplus(-z[:, 0]) * (1 - prediction).square() * weight).sum()
    offsets, sides, width = regression(z[:, 1:], head)
    step_seconds = STEPS[head] * HOP / SR
    difference = (offsets - delta) * step_seconds
    left, right = difference - sides[:, 0], difference + sides[:, 1]
    union = torch.maximum(right, duration) - torch.minimum(left, -duration)
    intersection = (torch.minimum(right, duration) - torch.maximum(left, -duration)).clamp_min(0)
    temporal_iou = 1 - intersection / union.clamp_min(1e-7)
    duration_loss = F.smooth_l1_loss(sides.log(), duration[:, None].expand_as(sides).log(), reduction="none").mean(1)
    offset_loss = F.smooth_l1_loss(offsets, delta, reduction="none", beta=0.25)
    frequency_loss = F.smooth_l1_loss(width.log(), torch.stack((low, high), dim=1).log(),
                                      reduction="none").mean(1)
    subtype_loss = F.binary_cross_entropy_with_logits(z[:, 6], kind, reduction="none")
    by_call = duration_loss + offset_loss + iou_weight * temporal_iou + 0.25 * frequency_loss + 0.10 * subtype_loss
    return (negative + positive + (weight * by_call).sum()) / ttl


def new_model(seed, device, recipe):
    torch.manual_seed(seed)
    model = Detector(long_extra=recipe.get("long_extra", False),
                     finer_frequency=recipe.get("finer_frequency", False))
    return model.to(device, memory_format=torch.channels_last)


def get_model(path, device):
    state = torch.load(path, map_location=device, weights_only=True)
    model = new_model(state["seed"], device, state["recipe"])
    model.load_state_dict(state["model"])
    return model


def run_epochs(model, spec, sampler, dest, seed, recipe, phase, device, workers, previous=None):
    final = dest / f"{phase}.pt"
    if final.exists():
        state = torch.load(final, map_location=device, weights_only=True)
        assert state["seed"] == seed and state["recipe"] == recipe
        model.load_state_dict(state["model"])
        return
    count = BASE_EPOCHS if phase == "base" else MINED_EPOCHS
    rate = 3e-4 if phase == "base" else 1e-4
    optimizer = torch.optim.AdamW(model.parameters(), lr=rate, weight_decay=1e-3, fused=device.type == "cuda")
    progress = dest / f"{phase}_in_progress.pt"
    first = 0
    if progress.exists():
        saved = torch.load(progress, map_location=device, weights_only=True)
        assert saved["seed"] == seed and saved["recipe"] == recipe
        model.load_state_dict(saved["model"])
        optimizer.load_state_dict(saved["optimizer"])
        first = saved["epoch"]
    elif previous is not None:
        model.load_state_dict(torch.load(previous, map_location=device, weights_only=True)["model"])
    windows = math.ceil(max(192, 3 * sampler.chirps) / BATCH) * BATCH
    phase_seed = seed + (10000 if phase == "mined" else 0)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for epoch in range(first, count):
            start = time.monotonic()
            chosen = np.random.default_rng(phase_seed + epoch).integers(2**62, size=windows)
            iter_tasks = iter((int(s), i, phase == "mined") for i, s in enumerate(chosen))
            cumulative = torch.zeros((), device=device)
            model.train()
            future = [pool.submit(sampler.example, next(iter_tasks)) for _ in range(BATCH)]
            for i in range(0, windows, BATCH):
                examples = [job.result() for job in future]
                future = [pool.submit(sampler.example, task) for _, task in zip(range(BATCH), iter_tasks)]
                optimizer.zero_grad(set_to_none=True)
                for j in range(0, BATCH, MICROBATCH):
                    micro = examples[j:j + MICROBATCH]
                    pcm = torch.from_numpy(np.stack([x[0] for x in micro])).to(device)
                    x = spec(pcm, CLIP_FRAMES)
                    with torch.autocast(device.type, dtype=torch.bfloat16, enabled=device.type == "cuda"):
                        out = model(x)
                    loss = sum(head_loss(z, micro, h, recipe.get("iou_weight", 1.0))
                               for h, z in enumerate(out)) * (len(micro) / BATCH)
                    loss.backward()
                    cumulative += loss.detach()
                optimizer.step()
                if epoch == first and i == 0:
                    print(f"{dest.name}/{phase} first step {(time.monotonic()-start):.3f}s "
                          f"peak allocated {torch.cuda.max_memory_allocated() / 2**30:.2f} GiB", flush=True)
            average = (cumulative / (windows / BATCH)).item()
            if not math.isfinite(average):
                raise FloatingPointError(f"{dest}/{phase} epoch {epoch+1}: {average}")
            print(f"{dest.name}/{phase} {epoch+1}/{count} {windows} windows "
                  f"loss {average:.5f} wall {time.monotonic()-start:.2f}s", flush=True)
            checkpoint = dict(model=model.state_dict(), seed=seed, recipe=recipe, phase=phase, epoch=epoch+1)
            atomic_torch(progress, dict(**checkpoint, optimizer=optimizer.state_dict()))
        if first == count:
            checkpoint = {k: v for k, v in saved.items() if k != "optimizer"}
    atomic_torch(final, checkpoint)
    progress.unlink(missing_ok=True)


def scan_saved(model, spec, records, regions, dest, minimum=0.05):
    groups = defaultdict(list)
    for r in regions:
        groups[r.key].append(r)
    for key, parts in groups.items():
        record = records[key]
        source_path = dest / key.replace("/", "_") / "index"
        pending = [r for r in parts if not (source_path.parent / f"{r.start}-{r.end}.npz").exists()]
        if not pending:
            continue
        for attempt in range(2):
            try:
                with sf.SoundFile(record.path) as stream:
                    for r in pending:
                        raw, reduced = scan(model, spec, record, r, stream, minimum)
                        atomic_npz(source_path.parent / f"{r.start}-{r.end}.npz", raw=raw, reduced=reduced)
                print(f"scanned {dest.name} {key} {sum(r.end-r.start for r in pending)/SR:.3f}s", flush=True)
                break
            except Exception as error:
                log_error("scan recording", error, recording=key, output=str(dest), attempt=attempt + 1)
                if attempt:
                    raise


def saved_rows(dest, region, kind="reduced"):
    path = dest / region.key.replace("/", "_") / f"{region.start}-{region.end}.npz"
    with np.load(path, allow_pickle=False) as data:
        return data[kind]


def fit(records, regions, dest, seed, recipe, device, workers, through="mined"):
    if (dest / f"{through}.pt").exists():
        return
    sampler = Sampler(records, regions, recipe)
    model = new_model(seed, device, recipe)
    spec = Spectrogram().to(device)
    dest.mkdir(parents=True, exist_ok=True)
    run_epochs(model, spec, sampler, dest, seed, recipe, "base", device, workers)
    if through == "base":
        return
    mining = dest / "mining"
    scan_saved(model, spec, records, sampler.regions, mining, minimum=recipe.get("mine_floor", 0.15))
    for r in sampler.regions:
        sampler.collect_hard(saved_rows(mining, r), r, recipe.get("mine_bin", 8), recipe.get("mine_floor", 0.15))
    print(f"{dest.name}: {len(sampler.hard)} hard-negative time bins", flush=True)
    run_epochs(model, spec, sampler, dest, seed, recipe, "mined", device, workers, dest / "base.pt")
