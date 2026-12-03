"""Fit source-group CNNs and cache whole-file raw and suppressed proposals."""
import argparse
import math
import time

import numpy as np
import soundfile as sf
import torch

from common import (ARTIFACTS, CONFIG, GROUPS, PEAK, SR, allowed, april, atomic_npz, digest,
                    generator_source, proposal_source, sample_round, verify_or_write)
from detector import Spectrogram, scan, suppress
from run_job import log_error
from training import BASE_EPOCHS, fit, get_model


def weight_root(output, groups):
    return output / "generators" / "".join(sorted(groups))


def ensure_fit(output, records, regions, sources, inventory, device, workers):
    root = weight_root(output, sources)
    seed = CONFIG["seed"] + sum(2 ** GROUPS.index(group) for group in sources)
    recipe = CONFIG["generator"]["recipe"]
    fit_regions = [r for group in sources for r in regions[group]]
    fit_keys = sorted(r.key for r in fit_regions)
    assert BASE_EPOCHS == CONFIG["generator"]["epochs"]
    configuration = dict(seed=seed, recipe=recipe, epochs=BASE_EPOCHS,
                         training_inventory={key: inventory["recordings"][key] for key in fit_keys},
                         annotation_tables=inventory["annotation_tables"], code=generator_source(),
                         lineage=dict(weights=list(sources), donor=list(sources), normalization=[],
                                      candidate_mining=[], early_stopping=[], review_acquisition=[]))
    verify_or_write(root / "fit.json", configuration)
    print(f"generator {sources}: {len(fit_keys)} files", flush=True)
    fit({key: records[key] for key in fit_keys}, fit_regions, root, seed, recipe, device, workers, through="base")
    verify_or_write(root / "model.json", dict(**configuration, weight_sha256=digest(root / "base.pt")))
    return root


def proposals_root(output, sources, target):
    return weight_root(output, sources) / "proposals" / target


def proposal_path(output, sources, group, key):
    return proposals_root(output, sources, group) / f"{key}.npz"


def generate_file(record, region, model, spec, core=None):
    if not region.end:
        return np.empty((0, 8)), np.empty((0, 8))
    options = {"core": core} if core is not None else {}
    with sf.SoundFile(record.path) as stream:
        raw, _ = scan(model, spec, record, region, stream, minimum=PEAK, **options)
    raw = sample_round(raw, region.end)
    return raw, raw[suppress(raw)]


def ensure_proposals(output, records, regions, inventory, sources, targets, device):
    if set(sources) & set(targets):
        raise ValueError(f"Out-of-generator-fit proposals required: {sources} -> {targets}")
    weight = weight_root(output, sources) / "base.pt"
    model = get_model(weight, device)
    spec = Spectrogram().to(device)
    for target in targets:
        root = proposals_root(output, sources, target)
        verify_or_write(root / "lineage.json", dict(
            generator_groups=list(sources), audio_group=target, normalization_groups=[], source=proposal_source(),
            weights_sha256=digest(weight), peak_floor=PEAK, temporal_nms_iou=0.5, frequency_nms_iou=0.3))
        for region in regions[target]:
            dest = proposal_path(output, sources, target, region.key)
            expected = inventory["recordings"][region.key]
            verify_or_write(dest.with_suffix(".input.json"), expected)
            if dest.exists():
                continue
            started = time.monotonic()
            raw, reduced = generate_file(records[region.key], region, model, spec)
            atomic_npz(dest, raw=raw, reduced=reduced)
            print(f"proposals {sources}->{target} {region.key} {len(raw)}/{len(reduced)} "
                  f"{region.end/SR:.2f}s audio {time.monotonic()-started:.2f}s wall", flush=True)


def generator_schedule():
    jobs = {g: set() for g in GROUPS}
    for held, split in CONFIG["rotations"].items():
        fit_groups = split["fit"]
        x, y = fit_groups
        jobs[x].add(y)
        jobs[y].add(x)
        jobs[fit_groups] = {held, split["calibration"]}
    final = CONFIG["final"]
    for target, source in final["cross_generators"].items():
        jobs[source].add(target)
    jobs[final["fit"]] = {final["calibration"]}
    for sources, groups in jobs.items():
        allowed(sources, GROUPS, groups)
    return jobs


def run(output, device, workers, phase, source=None):
    records, regions, inventory = april(output)
    jobs = generator_schedule()
    if source is not None:
        jobs = {source: jobs[source]}
    for sources, targets in jobs.items():
        if phase != "proposals":
            ensure_fit(output, records, regions, sources, inventory, device, workers)
        if phase != "weights":
            ensure_proposals(output, records, regions, inventory, sources, sorted(targets), device)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=type(ARTIFACTS), default=ARTIFACTS)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cuda")
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--phase", choices=("all", "weights", "proposals"), default="all")
    parser.add_argument("--source", choices=tuple(generator_schedule()))
    args = parser.parse_args()
    try:
        run(args.output, torch.device(args.device), args.workers, args.phase, args.source)
    except Exception as error:
        log_error("dugong contour generators", error, phase=args.phase, source=args.source)
        raise


if __name__ == "__main__":
    main()
