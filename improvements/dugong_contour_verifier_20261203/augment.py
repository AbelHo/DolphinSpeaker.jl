"""Exact synthetic FM contours and measured-level fitting-side mixtures."""
import math
from pathlib import Path

import numpy as np
from scipy.signal import butter, sosfilt

from common import SR, verify_or_write
from corpus import Recording, Region, read
from data import metadata
from evidence import FFT, HALO, HOP, measure, spectrum
from fit_data import Shard
from views import HZ, TIME, training_views

TRACE_RATE = 192 / SR


def rms(samples, lo, hi):
    lo = max(25., lo)
    hi = min(SR/2 - 100., max(lo+50., hi))
    clean = sosfilt(butter(3, (lo, hi), fs=SR, btype="bandpass", output="sos"), samples)
    return max(1e-7, float(np.sqrt(np.mean(clean**2))))


def background(records, regions, group, rng, samples):
    candidate = [r for r in regions[group] if r.end > samples]
    for _ in range(1000):
        region = candidate[rng.integers(len(candidate))]
        start = int(rng.integers(region.end-samples+1))
        recording = records[region.key]
        if not any(x.kind in ("chirp", "trill", "mixed", "ambiguous", "whistle")
                   and x.start < (start + samples)/SR and x.end > start/SR
                   for x in recording.labels):
            return read(recording, start, start+samples, region), region.key, start
    raise ValueError("No safe fitting-side augmentation background")


def materialize(key, pcm, group, box, label, points):
    record = Recording(Path("augmentation") / key, len(pcm), 1, [], pcm.astype(np.float32))
    region = Region(record.key, 0, len(pcm), 0)
    box = np.asarray(box, dtype=np.float64)[None, :]
    window = read(record, -HALO - FFT//2, len(pcm) + HALO + FFT//2, region)
    db, side, broad = spectrum(window)
    tabular = np.column_stack((metadata(box), measure(db, side, broad, box, -HALO//HOP)))
    pack = training_views(record, region, box)
    mapped = np.full((len(pack.local_index), pack.local.shape[-2]), -1, np.int16)
    if points is not None:
        for i, (_, t0, f0) in enumerate(pack.local_index):
            for t in range(mapped.shape[1]):
                hz = points.get(t0+t)
                cell = round(hz/HZ) - f0 if hz is not None else -1
                if 0 <= cell < pack.local.shape[-1] and pack.local[i, 9, t, cell]:
                    mapped[i, t] = cell
    return Shard(record, region, group, box, tabular, np.array([0 if label >= 0 else -1]),
                 np.array([0]), box[:, :4], np.array([label]), np.zeros(1, dtype=bool), {},
                 np.array([0]), pack, mapped, mapped >= 0, np.full((1, 4), np.nan))


def synthetic(records, regions, fit, seed, output, floor, n=48):
    rng = np.random.default_rng(seed)
    result, ledger = [], []
    for i in range(n):
        group = fit[i % len(fit)]
        subtype = i % 2
        targets = [(r.key, t) for r in regions[group] for t in records[r.key].targets
                   if (t.kind == "trill") == bool(subtype)]
        owner, label = targets[rng.integers(len(targets))]
        duration = label.end - label.start
        width = min(7500., label.high-label.low)
        low = float(np.clip((label.low+label.high-width)/2 + rng.uniform(-450.,450.), 300., 15600.-width))
        high = low + width
        support = round(duration * SR)
        start = 2 * SR
        pcm, donor, donor_start = background(records, regions, group, rng, support + 4*SR)
        t = np.arange(support, dtype=np.float64) / max(support-1, 1)
        phase = rng.uniform(0, 2*np.pi)
        if subtype:
            fraction = .5 + .40 * np.sin(2*np.pi * rng.uniform(2., max(2.2, 10.*duration)) * t + phase)
        else:
            slope = t ** rng.uniform(.55, 2.)
            fraction = .1+.8*(slope if i % 4 == 0 else 1-slope)
        hz = low + width*fraction
        envelope = np.minimum(1., np.minimum(t, 1.-t) / .08)
        if support > .3*SR and i % 3 == 0:
            envelope[(t > .40) & (t < .47)] = 0.
        wave = envelope * np.sin(phase + np.cumsum(2*np.pi*hz/SR))
        snr = float(rng.uniform(-14., 2.))
        background_rms = rms(pcm[start:start+support], low, high)
        wave *= background_rms * 10**(snr/20.) / max(1e-7, np.sqrt(np.mean(wave**2)))
        pcm[start:start+support] += wave.astype(np.float32)
        a, b = start/SR, (start+support)/SR
        box = (a, b, low, high, rng.uniform(floor, .25), subtype, (a+b)/2, int(duration > .26))
        points = {frame: hz[frame*192-start] for frame in range(start//192, (start+support)//192)
                  if 0 <= frame*192-start < len(hz) and envelope[frame*192-start] >= .35}
        result.append(materialize(f"synth-{group}-{i}.wav", pcm, group, box, subtype, points))
        ledger.append(dict(group=group, donor=donor, donor_start_sample=donor_start,
                           real_shape_example=owner, selection=label.selection, snr_db=snr,
                           type=("chirp", "trill")[subtype], duration=duration, low=low, high=high))
    verify_or_write(output / "synthetic.json", dict(seed=seed, synthetic_share_max=.25, examples=ledger))
    return result


def mixtures(records, regions, fit, seed, output, floor, n=24):
    """Compare the same clean, call-plus-confuser and noise-only physical boxes."""
    rng = np.random.default_rng(seed)
    mixed, clean, noise, ledger = [], [], [], []
    for group in fit:
        candidates = [(r, t) for r in regions[group] for t in records[r.key].targets]
        confusers = [(r, t) for r in regions[group] for t in records[r.key].labels
                    if t.kind in ("pulse", "harmonic", "boat")
                    and not any(p.start < t.end and p.end > t.start for p in records[r.key].targets)]
        if not confusers:
            continue
        for i in range(max(1, n//len(fit))):
            valid_examples = [(r, t) for r, t in candidates if t.end-t.start < 2.0]
            if not valid_examples:
                continue
            call_region, call = valid_examples[rng.integers(len(valid_examples))]
            noise_region, confuser = confusers[rng.integers(len(confusers))]
            start = round(call.start*SR)
            duration = max(1, round((call.end-call.start)*SR))
            pcm = read(records[call_region.key], start-2*SR, start+duration+2*SR, call_region)
            noise_center = round((confuser.start+confuser.end)*SR/2)
            clip = read(records[noise_region.key], noise_center-duration//2-2*SR,
                        noise_center-duration//2+duration+2*SR, noise_region)
            snr = float(rng.uniform(-7., 6.))
            interval = slice(2*SR, 2*SR+duration)
            scale = rms(pcm[interval], call.low, call.high) / rms(clip[interval], call.low, call.high) / 10**(snr/20.)
            clip = clip * min(scale, 30.)
            actual_snr = 20*math.log10(rms(pcm[interval], call.low, call.high) /
                                       rms(clip[interval], call.low, call.high))
            a, b = 2., 2.+duration/SR
            k = int(call.kind == "trill")
            box = (a,b,call.low,call.high,max(.11,floor),k,(a+b)/2,int(duration/SR > .26))
            key = f"{group}-{i}"
            clean_item = materialize(f"clean-{key}.wav", pcm, group, box, k, None)
            from model import weak_points
            way = weak_points(clean_item.packed, clean_item.target_rect)
            path = {frame+t:(offset+f)*HZ for j, (_, frame, offset) in enumerate(clean_item.packed.local_index)
                    for t, f in enumerate(way[j]) if f >= 0}
            clean.append(clean_item)
            mixed.append(materialize(f"mixed-{key}.wav", pcm+clip, group, box, k, path))
            noise.append(materialize(f"noise-{key}.wav", clip, group, box, -1, None))
            ledger.append(dict(group=group, call_recording=call_region.key, call_selection=call.selection,
                               noise_recording=noise_region.key, noise_selection=confuser.selection,
                               noise_disposition=confuser.kind, measured_local_snr_db=actual_snr))
    verify_or_write(output / "mixtures.json", dict(rows=ledger, seed=seed,
                    status="Raven-marked training confusers, not adjudicated absent reviewer confirmation"))
    return mixed, clean, noise


def compare_mixtures(network, trials, device):
    from model import tensors
    import torch

    values = {}
    for role, shards in zip(("mixture", "clean", "noise"), trials):
        scores = []
        for s in shards:
            x = tensors(s.packed, s.features, device)
            with torch.inference_mode():
                z, _ = network(*x, need_trace=False)
            scores.append(float(z[0, 0].sigmoid().cpu()))
        values[role] = scores
    return values
