"""The time and frequency grid that everything is measured on, and how the background is made equally loud everywhere.

1. `whiten` divides by a 20 s median spectrum. That removes steady sound.
2. `instantaneous_level` measures the noise at every moment as a median across sub-bands. A snap fills all of them, a tone only one. So
   dividing by it takes weight from snaps and not from tones.

`scramble` destroys every tone and keeps each swell and snap of the same minutes. What is still heard then, noise alone can do.
"""
import math

import torch
import torch.nn.functional as F

SR = 48000
WIN, HOP = 1024, 256
DF, FRAME = SR / WIN, HOP / SR                                       # Hz per bin, seconds per frame
B0, BINS = 12, 288                                                   # 562 Hz to 14.0 kHz
LOOK = WIN / 6                                                       # power of a unit-amplitude tone in one Hann look, in noise units
LN2 = math.log(2)


def whiten(x, sr, nfft=2048, block=20.0, highpass=0.0):
    """Divide by a slowly varying median spectrum. White noise leaves with unit variance."""
    hop = nfft // 2
    w = torch.hann_window(nfft, device=x.device).sqrt()
    z = torch.stft(x, nfft, hop, window=w, return_complex=True, center=True)
    n = max(1, round(z.shape[1] * hop / sr / block))
    med = torch.stack([torch.view_as_real(q).square().sum(-1).median(dim=1).values for q in torch.tensor_split(z, n, dim=1)], 1)
    gain = F.interpolate(med[None], size=z.shape[1], mode="linear", align_corners=False)[0]
    gain = gain.div_(LN2 * w.square().sum()).add_(1e-20).rsqrt_()
    gain[:math.ceil(highpass * nfft / sr)] = 0
    return torch.istft(z.mul_(gain), nfft, hop, window=w, length=len(x), center=True)


def instantaneous_level(x, sr, win=96, hop=24, low=1500.0, high=20000.0):
    """Noise power against time from the median across sub-bands, at the audio rate."""
    w = torch.hann_window(win, device=x.device)
    f = torch.arange(win // 2 + 1, device=x.device) * sr / win
    band = (f >= low) & (f <= high)
    pad = F.pad(x[None], (win // 2, win // 2), mode="reflect")[0]
    frames, some = len(x) // hop + 1, 400000                         # 200 s at a time
    g = []
    for i in range(0, frames, some):
        z = torch.stft(pad[i * hop:(min(i + some, frames) - 1) * hop + win], win, hop, window=w, return_complex=True, center=False)
        g.append(torch.view_as_real(z[band]).square().sum(-1).median(dim=0).values)
    g = torch.cat(g) / LN2 / w.square().sum()
    return F.interpolate(g[None, None].clamp_min(0.25), size=len(x), mode="linear", align_corners=False)[0, 0]


def scramble(x, sr, period=0.0015, seed=0):
    """Random sign flips about every `period` seconds. |x| is untouched, coherence is gone."""
    g = torch.Generator(device=x.device).manual_seed(seed)
    flips = torch.rand(len(x), device=x.device, generator=g) < 1 / (period * sr)
    return x * (1 - 2 * (flips.cumsum(0) % 2).to(x.dtype))
