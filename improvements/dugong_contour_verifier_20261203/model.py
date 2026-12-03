"""Two-view call verifier and sparse, frequency-connected trace supervision."""
from dataclasses import dataclass

import numpy as np
from numba import njit
import torch
from torch import nn
from torch.nn import functional as F

from views import HZ, LOCAL_C, SCALE, TIME, WIDE_C, Packed


class Unit(nn.Module):
    def __init__(self, inputs, outputs, stride=(1, 1)):
        super().__init__()
        self.conv = nn.Conv2d(inputs, outputs, 3, stride=stride, padding=1, bias=False)
        self.norm = nn.GroupNorm(4, outputs)
        self.mix = nn.Conv2d(outputs, outputs, 3, padding=1, groups=4, bias=False)
        self.out = nn.GroupNorm(4, outputs)
        self.shortcut = (nn.Conv2d(inputs, outputs, 1, stride=stride, bias=False)
                         if inputs != outputs or stride != (1, 1) else nn.Identity())

    def forward(self, x):
        z = F.silu(self.norm(self.conv(x)))
        return F.silu(self.out(self.mix(z)) + self.shortcut(x))


def masked_summary(x, inside, valid):
    def stats(mask):
        # A tile with no in-box pixels contributes an explicit presence bit.
        n = mask.sum((2, 3)).float()
        maximum = x.masked_fill(~mask, -torch.inf).amax((2, 3)).float()
        maximum = torch.where(n > 0, maximum, 0.)
        mean = (x.float() * mask).sum((2, 3)) / n.clamp_min(1.)
        return torch.cat((maximum, mean, (n > 0).float()), 1)

    shape = x.shape[-2:]
    inside = F.adaptive_max_pool2d(inside.float(), shape).bool()
    valid = F.adaptive_max_pool2d(valid.float(), shape).bool()
    return torch.cat((stats(inside & valid), stats(~inside & valid)), 1)


def collapse(x, owners, size):
    by_owner = torch.zeros((size, x.shape[1]), device=x.device, dtype=x.dtype)
    by_owner.index_add_(0, owners, x)
    counts = torch.zeros((size, 1), device=x.device, dtype=x.dtype)
    counts.index_add_(0, owners, torch.ones_like(x[:, :1]))
    peak = torch.full_like(by_owner, -torch.inf)
    peak.scatter_reduce_(0, owners[:, None].expand_as(x), x, "amax", include_self=True)
    return torch.cat((by_owner / counts.clamp_min(1), peak), 1)


class Verifier(nn.Module):
    def __init__(self, tabular, trace=False):
        super().__init__()
        self.local_stem = Unit(LOCAL_C, 16)
        self.local = nn.Sequential(Unit(16, 32, (1, 2)), Unit(32, 64, (1, 2)))
        self.wide = nn.Sequential(Unit(WIDE_C, 16, (4, 2)), Unit(16, 32, (2, 2)), Unit(32, 64, (2, 2)))
        self.trace = nn.Conv2d(16, 1, 1) if trace else None
        width = 4 * (4 * 64 + 2) + tabular
        self.fused = nn.Sequential(nn.Linear(width, 96), nn.LayerNorm(96), nn.SiLU(),
                                   nn.Dropout(.12), nn.Linear(96, 2))
        self.register_buffer("mean", torch.zeros(tabular))
        self.register_buffer("scale", torch.ones(tabular))

    def forward(self, local, loc_owner, wide, wide_owner, tabular, need_trace=False):
        lo = self.local_stem(local)
        local_vector = masked_summary(self.local(lo), local[:, 6:7] > 0, local[:, 9:10] > 0)
        wide_vector = masked_summary(self.wide(wide), wide[:, 3:4] > 0, wide[:, 5:6] > 0)
        x = torch.cat((collapse(local_vector, loc_owner, len(tabular)),
                       collapse(wide_vector, wide_owner, len(tabular)),
                       ((tabular - self.mean) / self.scale).clamp(-8., 8.)), 1)
        trace = self.trace(lo).squeeze(1) if self.trace is not None and need_trace else None
        return self.fused(x), trace


def tensors(packed, acoustic, device):
    def view(a):
        return torch.from_numpy(a).to(device).float().div_(SCALE).contiguous(memory_format=torch.channels_last)

    def owners(a):
        return torch.as_tensor(a[:, 0].copy(), device=device, dtype=torch.long)

    return (view(packed.local), owners(packed.local_index), view(packed.wide), owners(packed.wide_index),
            torch.as_tensor(acoustic, dtype=torch.float32, device=device))


def merge(groups):
    local, local_index, wide, wide_index = [], [], [], []
    n = 0
    for pack, size in groups:
        local.append(pack.local)
        wide.append(pack.wide)
        for result, desc in ((local_index, pack.local_index), (wide_index, pack.wide_index)):
            value = desc.copy()
            value[:, 0] += n
            result.append(value)
        n += size
    return Packed(*(np.concatenate(arr) for arr in (local, local_index, wide, wide_index)))


@njit(cache=True)
def viterbi(evidence, valid, minimum, max_jump=4, penalty=.75, allowed_gap=4):
    """Find a moving trace with a reset after a weak or absent span."""
    length, width = evidence.shape
    back = np.full((length, width), -1, np.int32)
    history = np.full(length, -1, np.int32)
    current = np.full(width, -1e6)
    mark = np.full(length, -1, np.int32)
    supported = np.zeros(length, np.bool_)
    last = -1
    for t in range(length):
        strongest = -1e6
        for f in range(width):
            if valid[t, f]:
                strongest = max(strongest, evidence[t, f])
        if strongest < minimum:
            continue
        if last < 0 or t - last > allowed_gap:
            current[:] = -1e6
        nxt = np.full(width, -1e6)
        for f in range(width):
            if not valid[t, f]:
                continue
            best = 0.
            step = max(1, t - last)
            for g in range(max(0, f - max_jump*step), min(width, f + max_jump*step + 1)):
                gain = current[g] - penalty * abs(g - f) - 1.5 * (step - 1)
                if gain > best:
                    best = gain
                    back[t, f] = g
            nxt[f] = best + evidence[t, f] - minimum
        history[t] = last if last >= 0 and t-last <= allowed_gap else -1
        mark[t] = np.argmax(nxt)
        supported[t] = True
        last, current = t, nxt
    out = np.full(length, -1, np.int32)
    f = -1
    previous = -1
    for t in range(length - 1, -1, -1):
        if not supported[t]:
            continue
        if f < 0 or t != previous:
            f = mark[t]
        if evidence[t, f] >= minimum:
            out[t] = f
        previous, f = history[t], back[t, f]
    return out


def weak_points(packed, target_boxes):
    """Dual-window ridge agreement. An absent or disagreeing frame remains unknown."""
    output = np.full((len(packed.local), packed.local.shape[2]), -1, np.int16)
    for i, (box_index, t0, f0) in enumerate(packed.local_index):
        a, b, low, high = target_boxes[box_index]
        if not np.isfinite(a):
            continue
        sample_times = (t0 + np.arange(packed.local.shape[2])) * TIME
        frequencies = (f0 + np.arange(packed.local.shape[3])) * HZ
        tile = packed.local[i]
        supported = ((tile[6] > 0) & (sample_times[:, None] >= a) & (sample_times[:, None] <= b)
                     & (frequencies[None, :] >= low) & (frequencies[None, :] <= high))
        s = viterbi((tile[2].astype(np.float32) + tile[4]) / 8., supported, 3.0)
        l = viterbi((tile[3].astype(np.float32) + tile[5]) / 8., supported, 3.0)
        select = (s >= 0) & (l >= 0) & (abs(s-l) <= 1)
        # Tune-free abstention for one-frame peaks.
        consecutive = np.convolve(select.astype(int), np.ones(3, int), mode="same") >= 2
        output[i, select & consecutive] = l[select & consecutive]
    return output


@dataclass
class TraceTargets:
    points: np.ndarray
    human: np.ndarray
    background: np.ndarray  # per candidate: a,b,low,high, or NaN


def trace_loss(logits, packed, targets, device):
    if logits is None:
        return torch.zeros((), device=device)
    tile, t = np.nonzero(targets.points >= 0)
    positive = logits[tile, t, targets.points[tile, t]].float()
    if len(tile):
        # Time-frequency likelihood rewards the sparse points plus the chosen connected ridge.
        weight = torch.as_tensor(np.where(targets.human[tile, t], 1., .35), device=device)
        loss = (F.softplus(-positive) * weight).sum() / weight.sum().clamp_min(1.)
    else:
        loss = logits.sum() * 0
    negative_tiles = []
    for i, (owner, t0, f0) in enumerate(packed.local_index):
        a, b, low, high = targets.background[owner]
        if np.isfinite(a):
            t_grid = (t0 + np.arange(logits.shape[-2])) * TIME
            f_grid = (f0 + np.arange(logits.shape[-1])) * HZ
            mask = ((a <= t_grid[:, None]) & (t_grid[:, None] < b) &
                    (low <= f_grid[None]) & (f_grid[None] <= high) & (packed.local[i, 9] > 0))
            if mask.any():
                negative_tiles.append(F.softplus(logits[i][torch.from_numpy(mask).to(device)].float()).mean())
    return loss + (torch.stack(negative_tiles).mean() if negative_tiles else 0.)


def contour_points(logit, local, desc):
    """Abstain on weak frames; link only across an acoustically supported gap."""
    best = {}
    for z, tile, (idx, t0, f0) in zip(logit, local, desc):
        contrast = (tile[3].astype(np.float32) + tile[5]) / 8.
        e = z + .25 * contrast
        valid = (tile[6] > 0) & (contrast >= 2.5) & (z > 0.)
        trace = viterbi(e, valid, .75)
        for t, f in enumerate(trace):
            if f < 0:
                continue
            confidence = float(1. / (1. + np.exp(-np.clip(z[t, f], -30, 30))))
            key = (int(idx), int(t0+t))
            if key not in best or confidence > best[key][1]:
                best[key] = (float((f0+f)*HZ), confidence)
    output = {}
    for (idx, frame), (hz, confidence) in sorted(best.items()):
        points = output.setdefault(idx, [])
        segment = (points[-1][3] + int(frame*TIME-points[-1][0] > .0161 or abs(points[-1][1]-hz) > 750)
                   if points else 0)
        points.append((frame * TIME, hz, confidence, segment))
    return output
