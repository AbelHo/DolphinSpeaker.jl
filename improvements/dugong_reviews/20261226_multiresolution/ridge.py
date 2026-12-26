"""Apply a frozen cell classifier on a physically shorter time grid, no time resampling."""

import os

import numpy as np
import torch
import torch.nn.functional as F

from lab import CACHE, OLD, POOLS, SR, ear_source, read, sha

os.environ.setdefault("NUMBA_CACHE_DIR", str(CACHE / "numba"))
SM = ear_source()
import ear
import voice

SPECS = {"long64": (1024, 64), "long192": (1024, 192), "short512": (512, 0), "short256": (256, 0)}
CORE, SIDE = 1872, 192
SPAN = CORE + 2 * SIDE
BATCH_BASE = 4
LIMIT = 288
RATES = (-40000.0, -20000.0, 0.0, 20000.0, 40000.0)


class Grid:
    """The unit of the pretrained model is a time-frequency cell, not a physical Hz or second."""

    def __init__(self, view, device="cuda"):
        self.view = view
        self.n, self.shift = SPECS[view]
        self.scale = 1024 // self.n
        self.hop = self.n // 4
        self.low = 12 // self.scale
        self.bins = 320 // self.scale
        self.keep = LIMIT // self.scale
        self.df = SR / self.n
        self.batch = BATCH_BASE * self.scale
        # Preserve the phases in the normalized window. Physical rates multiply by scale².
        time = (np.arange(self.n) - self.n / 2) * self.scale / SR
        win = lambda n: np.hanning(n + 1)[:-1]
        hann = win(self.n)
        bank = np.stack([np.exp(-1j * np.pi * r * time**2) * hann for r in RATES])
        self.bank = torch.as_tensor(bank, dtype=torch.complex64, device=device)
        self.hann = torch.as_tensor(hann, dtype=torch.float32, device=device)
        small = np.zeros(self.n)
        small[self.n // 4 : 3 * self.n // 4] = win(self.n // 2)
        self.small = torch.as_tensor(small, dtype=torch.float32, device=device)
        self.long = torch.as_tensor(win(2 * self.n), dtype=torch.float32, device=device)

    def front(self, x, g):
        def frames(v, n):
            return F.pad(v[:, None], (n // 2, n // 2), mode="reflect")[:, 0].unfold(1, n, self.hop)

        def power(v, w, lo, hi):
            z = torch.fft.fft(v * w, dim=-1)[..., lo:hi]
            return torch.view_as_real(z).square().sum(-1)

        y, inv = x / g, 1 / g
        fy, fi, fx = (frames(v, self.n) for v in (y, inv, x))
        norm = (fi * self.hann.square()).sum(-1, keepdim=True)
        lo, hi = self.low, self.low + self.bins
        channels = [power(fy, v, lo, hi) / norm for v in self.bank]
        channels.append(power(fy, self.small, lo, hi) / (fi * self.small.square()).sum(-1, keepdim=True))
        ly, li = frames(y, 2 * self.n), frames(inv, 2 * self.n)
        p = power(ly, self.long, 2 * lo - 1, 2 * hi) / (li * self.long.square()).sum(-1, keepdim=True)
        channels.extend(
            [
                torch.maximum(p[..., :-1:2], p[..., 1::2]),
                power(fx, self.hann, lo, hi) / self.hann.square().sum(),
            ]
        )
        return torch.log(torch.stack(channels, 1) + 0.05).transpose(2, 3)[..., :SPAN]

    def sections(self, x):
        # Core coordinates are offset in original samples. Padding is never exposed as new data.
        x = x[self.shift :]
        pad = F.pad(x, (SIDE * self.hop, (SPAN + SIDE + 4 * CORE) * self.hop))
        return pad.unfold(0, SPAN * self.hop, CORE * self.hop)

    def frames(self, n):
        return (n - self.shift) // self.hop + 1

    @torch.inference_mode()
    def listen(self, w, g, nets, parity=False):
        """Harvest only ridge tops on device. All arithmetic before the conv net stays float32."""
        n = self.frames(len(w))
        wf, gf = self.sections(w), self.sections(g)
        tiles = ((len(w) // 256 + CORE) // CORE) * self.scale
        assert len(wf) >= tiles and len(gf) >= tiles
        gathered = {p: [] for p in nets}
        dense = {p: [] for p in nets}
        for i in range(0, tiles, self.batch):
            b = min(self.batch, tiles - i)
            x = wf[i : i + b].contiguous()
            level = gf[i : i + b].contiguous().clamp_min(0.25)
            # An all-zero padded tail is noise-free. Do not let inverse weights jump there.
            level = torch.where(x == 0, torch.ones_like(level), level)
            feat = self.front(x, level).contiguous(memory_format=torch.channels_last)
            upto = min(n - i * CORE, b * CORE)
            for p, net in nets.items():
                with torch.autocast("cuda", torch.float16):
                    post = net(feat)
                result = (
                    post[:, :, : self.keep, SIDE : SIDE + CORE]
                    .permute(0, 3, 2, 1)
                    .reshape(-1, self.keep, 7)[:upto]
                )
                logit = result[:, :, 0].float()
                keep = logit - 1.6 > -3
                keep[:, 1:] &= logit[:, 1:] >= logit[:, :-1]
                keep[:, :-1] &= logit[:, :-1] >= logit[:, 1:]
                t, k = torch.where(keep)
                near = result[t, k].float()
                vals = torch.stack(
                    [
                        (t + i * CORE).float(),
                        k.float(),
                        near[:, 0],
                        near[:, 1],
                        1.0 + near[:, 2:].argmax(1).float(),
                    ],
                    1,
                )
                gathered[p].append(vals)
                if parity:
                    dense[p].append(result.float().cpu().numpy())
                del result, post
        return {p: torch.cat(v).cpu().numpy() for p, v in gathered.items()}, (
            {p: np.concatenate(v) for p, v in dense.items()} if parity else None
        )


def networks():
    manifest = read(OLD / "manifest.json")
    nets = {}
    for p in POOLS:
        kind = manifest["pool_ear"][p]
        path = SM / "artifacts" / "ears" / (kind + ".pt")
        assert sha(path) == manifest["ears"][kind]["sha256"]
        nets[p] = ear.load(path).to(memory_format=torch.channels_last)
    return nets


@torch.inference_mode()
def waveform(x, seed=None):
    w = ear.whitened(x)
    if seed is not None:
        v = voice.scramble(w, SR, period=0.0007, seed=seed)
        assert torch.equal(v.abs(), w.abs())
        w = v
    g = voice.instantaneous_level(w, SR)
    assert len(g) == len(w) and torch.isfinite(g).all() and torch.isfinite(w).all()
    return w, g
