"""Timed full April recording and official API parity at both speeds."""
import argparse
from math import ceil
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.special import expit
import torch

from inference import (MODEL_HOP, WINDOW, STRIDE, encode_support, environment, model_from_release,
                       n_windows, recording_audio, scores, support_audio)
from qualification import KINDS, OUT, PILOT, PILOT_ROTATION, SPEEDS, SR, prepare, verify_or_write
from common import atomic_npz, digest, dump
from run_job import log_error


def error(candidate, reference):
    logit = abs(candidate - reference)
    delta = abs(expit(candidate) - expit(reference))
    return dict(logit_max=float(logit.max()), logit_p99=float(np.quantile(logit, .99)),
                sigmoid_max=float(delta.max()), sigmoid_p99=float(np.quantile(delta, .99)))


def passed(comparison):
    return comparison["logit_p99"] <= .1 and comparison["sigmoid_p99"] <= .015


def mean_scores(values, counts):
    return np.stack([item.mean(axis=0) for item in np.split(values, np.cumsum(counts)[:-1])])


def parity(official, prompts, excerpt, device, query_batch, pairs):
    encoding = torch.stack([encode_support(official.model, wave, labels, device, "fp32")
                            for group in prompts for wave, labels, _ in group])
    native = []
    for group in prompts:
        official.cached_support.clear()
        official.min_support_vox_dur = np.inf
        for wave, _, table in group:
            official.load_support(wave, table)
        native.append(official.predict_logits(torch.from_numpy(excerpt), batch_size=query_batch).cpu().numpy())
    cadence = len(excerpt) // MODEL_HOP
    if any(len(stream) != cadence for stream in native):
        raise ValueError("Parity excerpt must have complete upstream windows")
    counts = [len(group) for group in prompts]
    full = mean_scores(scores(official.model, encoding, excerpt, 0., device, "fp32", query_batch, pairs), counts)
    fp32_parity = [error(ours, theirs) for ours, theirs in zip(full, native, strict=True)]
    if not all(passed(values) for values in fp32_parity):
        raise ValueError(f"Optimized versus upstream float32 logits differ: {fp32_parity}")
    precision = "fp32"
    amp_parity = None
    if device.startswith("cuda"):
        encoded = torch.stack([encode_support(official.model, wave, labels, device, "bf16")
                                for group in prompts for wave, labels, _ in group])
        fast = mean_scores(scores(official.model, encoded, excerpt, 0., device, "bf16", query_batch, pairs), counts)
        amp_parity = [error(ours, theirs) for ours, theirs in zip(fast, full, strict=True)]
        if all(passed(values) for values in amp_parity):
            precision = "bf16"
    official.cached_support.clear()
    return dict(chosen=precision, fp32_vs_native=fp32_parity, bf16_vs_fp32=amp_parity,
                excerpt_samples=len(excerpt), combined_stream_logits=int(full.size))


def run(out, device, query_batch, pairs):
    info = environment(device)
    info.update(query_batch=query_batch, decoder_pairs=pairs)
    verify_or_write(out / "ENVIRONMENT.json", info)
    records, groups, inventory, support = prepare(out)
    record = records[PILOT]
    if PILOT in {item.key for stream in support[PILOT_ROTATION].values() for item in stream}:
        raise ValueError("Pilot leaked into its support")
    official = model_from_release(device)
    results = {}
    for stretch in SPEEDS:
        prompt_groups = [[support_audio(records[p.key], p, stretch) for p in support[PILOT_ROTATION][kind]]
                         for kind in KINDS]
        if device.startswith("cuda"):
            torch.cuda.reset_peak_memory_stats(device)
        started = monotonic()
        with recording_audio(record, stretch, out / "spool") as (audio, dc):
            decoded = monotonic()
            excerpt = np.asarray(audio[:WINDOW + 2 * STRIDE], dtype=np.float32) - dc
            comparison = parity(official, prompt_groups, excerpt, device, query_batch, pairs)
            tail = np.asarray(audio[-len(excerpt):], dtype=np.float32) - dc
            comparison["last_excerpt"] = parity(official, prompt_groups, tail, device, query_batch, pairs)
            if comparison["last_excerpt"]["chosen"] == "fp32":
                comparison["chosen"] = "fp32"
            readback = monotonic()
            print(f"pilot stretch={stretch} parity={comparison}", flush=True)
            precision = comparison["chosen"]
            encoded = torch.stack([encode_support(official.model, wave, labels, device, precision)
                                   for group in prompt_groups for wave, labels, _ in group])
            ready = monotonic()

            def progress(index, total):
                if index in (query_batch, 32, total) or index % 128 == 0:
                    elapsed = monotonic() - ready
                    print(f"pilot stretch={stretch} {index}/{total} windows, {elapsed:.1f}s, "
                          f"~{elapsed / index * (total - index):.0f}s remaining this speed", flush=True)

            raw = scores(official.model, encoded, audio, dc, device, precision, query_batch, pairs, progress)
            elapsed = monotonic() - ready
            relative = Path("pilot") / f"speed-{stretch}.npz"
            destination = out / relative
            counts = [len(g) for g in prompt_groups]
            if len(audio) != ceil(record.frames * stretch / 3) or raw.shape[1] != ceil(len(audio) / MODEL_HOP):
                raise ValueError("Full pilot exposure did not cover the source recording")
            atomic_npz(destination, logits=mean_scores(raw, counts), per_prompt=raw)
            timing = dict(source_frames=record.frames, source_seconds=record.frames / SR,
                          model_samples=len(audio), windows=n_windows(len(audio)), prompts=counts,
                          dsp_seconds=decoded - started, parity_seconds=readback - decoded,
                          encode_seconds=ready - readback, inference_seconds=elapsed,
                          elapsed_seconds=monotonic() - started,
                          gpu_peak_mib=torch.cuda.max_memory_allocated(device) / (1024**2)
                          if device.startswith("cuda") else None)
            print(f"pilot stretch={stretch} timing={timing}", flush=True)
            results[str(stretch)] = dict(timing=timing, parity=comparison,
                                         output=str(relative), output_sha256=digest(destination))
    full_seconds = sum(r.frames for r in records.values()) / SR
    projection = 2 * full_seconds * sum((x["timing"]["dsp_seconds"] + x["timing"]["inference_seconds"])
                                       / x["timing"]["source_seconds"] for x in results.values())
    results = dict(pilot=PILOT, rotation=PILOT_ROTATION, results=results,
                   projected_full_two_speed_gpu_hours=projection / 3600,
                   sampled_screen=projection > 24 * 3600,
                   environment_sha256=digest(out / "ENVIRONMENT.json"),
                   support_sha256=digest(out / "SUPPORT_FREEZE.json"))
    dump(out / "PILOT.json", results)
    print(f"complete both speeds; full two-speed matrix projected {projection / 3600:.2f}h", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--device", default="cuda")
    parser.add_argument("--query-batch", type=int, default=2)
    parser.add_argument("--pairs", type=int, default=4)
    args = parser.parse_args()
    try:
        run(args.out, args.device, args.query_batch, args.pairs)
    except Exception as error:
        log_error("DRASDIC real-file pilot", error, output=str(args.out))
        raise


if __name__ == "__main__":
    main()
