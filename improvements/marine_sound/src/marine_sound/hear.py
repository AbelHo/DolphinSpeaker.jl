"""Listen to a recording: every line that sounds like a voice, with all that is measured about it."""
from math import gcd

import numpy as np
from scipy.signal import resample_poly
import soundfile as sf
import torch

from . import beside, calls, decode, describe, ear, near

STEP = ear.CHUNK / ear.SR                                            # pieces of long files start on the network's own grid
MARGIN = 2 * STEP                                                    # shared by neighbouring pieces, about 20 s


def pieces(path, channel, minutes):
    """Mono float32 at 48 kHz in pieces: (offset in s, sound, first and last second this piece answers for)."""
    with sf.SoundFile(path) as f:
        if not 0 < f.frames < 2 ** 62:
            raise ValueError("no readable sound. The file is empty or was cut off while recording")
        if channel > f.channels:
            raise ValueError(f"{path.name} has {f.channels} channel(s), channel {channel} was asked for")
        sr, core = f.samplerate, max(6, round(minutes * 60 / STEP)) * STEP
        want, at = round((core + 2 * MARGIN) * sr), 0
        while True:
            if at:
                f.seek(round(at * core * sr))
            x = f.read(want, dtype="float32", always_2d=True)[:, channel - 1]
            last = len(x) < want
            if sr != ear.SR:
                g = gcd(sr, ear.SR)
                x = resample_poly(x, ear.SR // g, sr // g).astype(np.float32)
            if len(x) >= ear.SR:
                yield at * core, x, (at * core + MARGIN if at else 0), (np.inf if last else (at + 1) * core + MARGIN)
            if last:
                return
            at += 1


@torch.no_grad()
def hear(net, front, w, floor=3.0, batch=12):
    """Every line in one whitened sound."""
    logit, slope, order = ear.listen(net, front, w, batch=batch)
    return decode.decode(logit.cpu().numpy(), slope.cpu().numpy(), order.cpu().numpy(), floor=floor)


def listen(net, front, path, channel, minutes, batch):
    """Every voice in one recording as plain arrays: when, its pitch over time, its measurements. Also the length in seconds.

    Voice i owns frame[at[i]:at[i + 1]] and freq[at[i]:at[i + 1]].
    """
    events, feats, seconds = [], [], 0.0
    frame, freq, side = [], [], []
    for offset, x, lo, hi in pieces(path, channel, minutes):
        seconds = offset + len(x) / ear.SR
        w = ear.whitened(x)
        ev = calls.group(hear(net, front, w, batch=batch))
        for e, env, b in zip(ev, describe.ride(w, ev) if ev else [], beside.measure(w, ev)):
            mid = offset + (e["start"] + e["end"]) / 2
            if lo <= mid < hi:
                feats.append(describe.features(e, env))
                events.append(dict(start=offset + e["start"], end=offset + e["end"], low=e["low"], high=e["high"]))
                frame.append(e["frame"] + round(offset * ear.SR / ear.HOP))
                freq.append(e["freq"])
                side.append(b)
        del w
        torch.cuda.empty_cache()
    feats = np.array(feats, np.float32).reshape(-1, len(describe.NAMES))
    return dict({k: np.array([e[k] for e in events]) for k in ("start", "end", "low", "high")}, at=np.cumsum([0, *map(len, frame)]),
                frame=np.concatenate([np.zeros(0, np.int64), *frame]), freq=np.concatenate([np.zeros(0, np.float32), *freq]),
                beside=np.array(side, np.float32).reshape(-1, len(beside.NAMES)), x=feats, near=near.setting(events, feats), seconds=seconds)
