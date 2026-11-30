"""Multiresolution features, frequency-aware center heads, and continuous decoding."""
import math

import numpy as np
from numba import njit
import torch
from torch import nn
import torch.nn.functional as F

from corpus import ALIGN, CONTEXT, HOP, SR, PCMWindow

LOW, HIGH, BANDS = 250, 16000, 192
STEPS = (1, 4)
NORM_FRAMES = 2 * SR // HOP
CORE = 32 * SR
PROPOSAL_FLOOR = 0.05
COLUMNS = ("start", "end", "low", "high", "score", "type", "center", "head")


class Spectrogram(nn.Module):
    def __init__(self):
        super().__init__()
        for win in (512, 2048):
            centers = LOW + (torch.arange(BANDS) + 0.5) * (HIGH - LOW) / BANDS
            x = centers * (win / SR)
            self.register_buffer(f"window_{win}", torch.hann_window(win))
            self.register_buffer(f"index_{win}", x.long())
            self.register_buffer(f"ratio_{win}", x - x.long())

    def spectrum(self, audio, win, frames):
        offset = 1024 - win // 2
        samples = audio[:, offset:].unfold(-1, win, HOP)[:, :frames]
        power = torch.fft.rfft(samples * getattr(self, f"window_{win}")).abs().square() / (win * win)
        j = getattr(self, f"index_{win}")
        r = getattr(self, f"ratio_{win}")
        return (power[..., j] * (1 - r) + power[..., j + 1] * r).clamp_min(1e-12).log10()

    def forward(self, audio, frames):
        # The raw reader starts 500 hops plus half a long FFT earlier.
        raw = torch.stack([self.spectrum(audio, win, frames + NORM_FRAMES) for win in (512, 2048)], dim=1)
        summed = F.pad(raw.cumsum(dim=2, dtype=torch.float64), (0, 0, 1, 0))
        past = (summed[:, :, NORM_FRAMES:-1] - summed[:, :, :-NORM_FRAMES-1]) / NORM_FRAMES
        current = raw[:, :, NORM_FRAMES:]
        return torch.cat(((current + 7) / 3, (current - past.float()) / 2), dim=1)


def support(start, frames):
    return start - NORM_FRAMES * HOP - 1024, start + (frames - 1) * HOP + 1024


class ChannelNorm(nn.Module):
    def __init__(self, channels):
        super().__init__()
        self.norm = nn.LayerNorm(channels)

    def forward(self, x):
        return self.norm(x.permute(0, 2, 3, 1)).permute(0, 3, 1, 2)


class Residual(nn.Module):
    def __init__(self, channels, dilation=1, temporal=False):
        super().__init__()
        kernel = (3, 1) if temporal else (3, 3)
        padding = (dilation, 0 if temporal else 1)
        self.depth = nn.Conv2d(channels, channels, kernel, padding=padding,
                               dilation=(dilation, 1), groups=channels, bias=False)
        self.mix = nn.Conv2d(channels, channels, 1, bias=False)
        self.norm = ChannelNorm(channels)

    def forward(self, x):
        return x + F.silu(self.norm(self.mix(self.depth(x))))


def project(cin, cout, kernel, stride, padding):
    return nn.Sequential(nn.Conv2d(cin, cout, kernel, stride, padding, bias=False),
                         ChannelNorm(cout), nn.SiLU())


class Detector(nn.Module):
    def __init__(self, long_extra=False, finer_frequency=False):
        super().__init__()
        stride = 2 if finer_frequency else 4
        self.fine = nn.Sequential(project(4, 24, (3, 5), (1, stride), (1, 2)), Residual(24))
        self.middle = nn.Sequential(project(24, 40, 3, 2, 1), Residual(40))
        self.coarse = nn.Sequential(project(40, 64, 3, 2, 1), Residual(64))
        self.mid_link = nn.Conv2d(40, 24, 1)
        self.coarse_link = nn.Conv2d(64, 24, 1)
        self.short = nn.Sequential(Residual(24), nn.Conv2d(24, 7, 1))
        self.long_context = nn.Sequential(
            *(Residual(64, dilation, temporal=True) for dilation in (1, 2, 4, 8, 16, 32, 64, 128)),
            *([Residual(64)] if long_extra else []))
        self.long = nn.Conv2d(64, 7, 1)
        for head in (self.short[-1], self.long):
            with torch.no_grad():
                head.bias[:] = torch.tensor([-4.6, 0, 0, 0, 0, 0, 0])
                head.weight.mul_(0.1)

    @staticmethod
    def up(x, scale):
        return F.interpolate(x, scale_factor=scale, mode="nearest")

    def forward(self, x):
        fine = self.fine(x.contiguous(memory_format=torch.channels_last))
        middle = self.middle(fine)
        coarse = self.coarse(middle)
        fine = fine + self.up(self.mid_link(middle), 2) + self.up(self.coarse_link(coarse), 4)
        return self.short(fine), self.long(self.long_context(coarse))


def regression(values, head):
    """Last axis has six values after confidence. Distances are center-relative."""
    offset = 0.5 * values[..., 0].tanh()
    bounds = values[..., 1:3].clamp(-5, 5).exp() * (0.06 if head == 0 else 0.3)
    frequency_width = values[..., 3:5].clamp(-5, 3).exp() * (850 if head == 0 else 1200)
    return offset, bounds.clamp(max=0.5 if head == 0 else 12), frequency_width


def decode(heads, start, a, b, eof, minimum=PROPOSAL_FLOOR):
    batches = []
    for head, (feature, step) in enumerate(zip(heads, STEPS)):
        z = feature[0].float()
        nf = z.shape[-1]
        logits = z[0]
        peak = F.max_pool2d(logits[None, None], 3, stride=1, padding=1)[0, 0]
        t, f = ((logits == peak) & (logits >= math.log(minimum / (1 - minimum)))).nonzero(as_tuple=True)
        values = z[:, t, f].T
        delta, sides, widths = regression(values[:, 1:], head)
        grid_sample = t * (step * HOP) + start
        centers_gpu = (grid_sample.double() + delta.double() * (step * HOP)) / SR
        keep = (centers_gpu >= a / SR) & (centers_gpu < b / SR)
        # Bin centers and anchors are identical in target construction.
        anchor = LOW + (f + 0.5) * ((HIGH - LOW) / nf)
        rows = torch.stack(((centers_gpu - sides[:, 0]).clamp(0, eof / SR),
                            (centers_gpu + sides[:, 1]).clamp(0, eof / SR),
                            (anchor - widths[:, 0]).clamp(LOW, HIGH),
                            (anchor + widths[:, 1]).clamp(LOW, HIGH),
                            values[:, 0].sigmoid(), (values[:, 6] >= 0).float(),
                            centers_gpu, torch.full_like(centers_gpu, head)), dim=1)[keep]
        batches.append(rows.cpu().numpy())
    return np.concatenate(batches)


@njit(cache=True)
def suppress(rows):
    """Descending-score joint temporal and frequency overlap suppression."""
    chronological = np.argsort(rows[:, 0], kind="mergesort")
    initial = rows[chronological, 0].copy()
    rank = np.argsort(-rows[chronological, 4], kind="mergesort")
    position = np.argsort(rank)
    muted = np.zeros(len(rows), np.bool_)
    output = np.empty(len(rows), np.int64)
    count = 0
    longest = 0.0
    for row in rows:
        longest = max(longest, row[1] - row[0])
    for i in rank:
        if muted[i]:
            continue
        index = chronological[i]
        output[count] = index
        count += 1
        start, stop, low, high = rows[index, :4]
        a = np.searchsorted(initial, start - longest)
        b = np.searchsorted(initial, stop)
        for j in range(a, b):
            if muted[j] or position[j] <= position[i]:
                continue
            other = chronological[j]
            x1, x2, y1, y2 = rows[other, :4]
            if min(stop, x2) - max(start, x1) < 0.5 * (max(stop, x2) - min(start, x1)):
                continue
            if min(high, y2) - max(low, y1) >= 0.3 * (max(high, y2) - min(low, y1)):
                muted[j] = True
    return output[:count]


@torch.inference_mode()
def scan(model, spec, record, region, source=None, minimum=PROPOSAL_FLOOR, core=CORE):
    device = next(model.parameters()).device
    candidates = []
    model.eval()
    window = PCMWindow(record, region, source)
    for a in range(region.start, region.end, core):
        b = min(a + core, region.end)
        start = a - CONTEXT
        frames = ((b + CONTEXT - start + ALIGN - 1) // ALIGN) * (ALIGN // HOP)
        raw_a, raw_b = support(start, frames)
        pcm = window.read(raw_a, raw_b)
        audio = torch.from_numpy(pcm)[None].to(device)
        features = spec(audio, frames)
        with torch.autocast(device.type, dtype=torch.bfloat16, enabled=device.type == "cuda"):
            heads = model(features)
        candidates.append(decode(heads, start, a, b, record.frames, minimum))
    raw = np.concatenate(candidates) if candidates else np.empty((0, len(COLUMNS)))
    return raw, raw[suppress(raw)]
