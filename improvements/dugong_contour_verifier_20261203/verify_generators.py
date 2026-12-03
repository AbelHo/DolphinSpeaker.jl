"""Verify all April generator weights and out-of-fit whole-file proposals."""
import argparse
from itertools import chain
import json
from pathlib import Path

import numpy as np
import torch

from common import (ARTIFACTS, CONFIG, GROUPS, PEAK, PROTOCOL, SR, april, digest, dump,
                    generator_source, proposal_source, receipt)
from detector import HIGH, LOW, suppress
from generators import generator_schedule, proposal_path, proposals_root, weight_root


def read(path):
    return json.loads(path.read_text())


def check_rows(raw, frames, source):
    if raw.ndim != 2 or raw.shape[1] != 8 or not np.isfinite(raw).all():
        raise ValueError(f"Invalid raw peak array: {source}")
    if not frames and len(raw):
        raise ValueError(f"Zero-frame source has proposals: {source}")
    clock = raw[:, (0, 1, 6)] * SR
    if (not np.allclose(clock, np.rint(clock), rtol=0, atol=1e-7)
            or (clock < 0).any() or (clock > frames).any()
            or (raw[:, 0] >= raw[:, 1]).any()
            or (raw[:, 2] < LOW).any() or (raw[:, 3] > HIGH).any()
            or (raw[:, 2] >= raw[:, 3]).any()
            or (raw[:, 4] < PEAK-1e-6).any() or (raw[:, 4] > 1).any()
            or not np.isin(raw[:, (5, 7)], (0, 1)).all()):
        raise ValueError(f"Invalid peak coordinates or metadata: {source}")


def verify(output):
    _, regions, inventory = april(output)
    schedule = generator_schedule()
    model_hashes, role_entries, inventory_keys = {}, {}, set()
    paths_seen = set()
    for sources, targets in schedule.items():
        model_root = weight_root(output, sources)
        weight = model_root / "base.pt"
        weight_hash = digest(weight)
        manifest = read(model_root / "model.json")
        training_inventory = {r.key: inventory["recordings"][r.key]
                              for r in chain.from_iterable(regions[group] for group in sources)}
        expected_seed = CONFIG["seed"] + sum(2 ** GROUPS.index(group) for group in sources)
        expected_epochs = CONFIG["generator"]["epochs"]
        assert (manifest["training_inventory"] == training_inventory
                and manifest["annotation_tables"] == inventory["annotation_tables"]
                and manifest["code"] == generator_source()
                and manifest["weight_sha256"] == weight_hash)
        assert manifest["lineage"] == dict(weights=list(sources), donor=list(sources),
                                             normalization=[], candidate_mining=[], early_stopping=[],
                                             review_acquisition=[])
        assert manifest == dict(read(model_root / "fit.json"), weight_sha256=weight_hash)
        checkpoint = torch.load(weight, map_location="cpu", weights_only=True)
        assert checkpoint["epoch"] == manifest["epochs"] == expected_epochs
        assert checkpoint["seed"] == manifest["seed"] == expected_seed
        assert checkpoint["recipe"] == manifest["recipe"] == CONFIG["generator"]["recipe"]
        assert checkpoint["phase"] == "base"
        model_hashes[sources] = dict(sha256=weight_hash, epochs=expected_epochs,
                                     training_recordings=len(training_inventory), seed=expected_seed)
        for target in sorted(targets):
            assert target not in sources
            root = proposals_root(output, sources, target)
            lineage = read(root / "lineage.json")
            assert lineage == dict(generator_groups=list(sources), audio_group=target,
                                   normalization_groups=[], source=proposal_source(),
                                   weights_sha256=weight_hash, peak_floor=PEAK,
                                   temporal_nms_iou=.5, frequency_nms_iou=.3)
            by_file = {}
            raw_count = reduced_count = upper_count = analyzed = zero = 0
            for region in regions[target]:
                record_key = region.key
                path = proposal_path(output, sources, target, record_key)
                paths_seen.add(path)
                inventory_keys.add(record_key)
                identity = read(path.with_suffix(".input.json"))
                assert identity == inventory["recordings"][record_key]
                assert identity["group"] == target and region.start == 0 and region.end == identity["frames"]
                assert record_key not in training_inventory
                with np.load(path, allow_pickle=False) as data:
                    raw, reduced = data["raw"], data["reduced"]
                check_rows(raw, region.end, path)
                if not np.array_equal(reduced, raw[suppress(raw)]):
                    raise ValueError(f"Suppression replay differs: {path}")
                by_file[record_key] = dict(proposal_sha256=digest(path), input_sha256=receipt(identity))
                raw_count += len(raw)
                reduced_count += len(reduced)
                upper_count += int((reduced[:, 4] >= .075).sum())
                analyzed += region.end
                zero += int(region.end == 0)
            role_entries[f"{sources}->{target}"] = dict(
                recordings=len(by_file), zero_frame_recordings=zero, frames=analyzed,
                raw=raw_count, suppressed_at_005=reduced_count, admitted_at_0075=upper_count,
                lineage_sha256=digest(root / "lineage.json"), shard_index_sha256=receipt(by_file))
        print(f"Verified {sources}, 30 epochs and {len(targets)} excluded proposal roles", flush=True)
    assert paths_seen == set((output / "generators").glob("*/proposals/*/*/*.npz"))
    assert inventory_keys == set(inventory["recordings"])
    return dict(schema="contour-generator-verification-v1", protocol_sha256=digest(PROTOCOL),
                inventory_sha256=receipt(inventory), unique_recordings=len(inventory_keys),
                generated_recording_shards=len(paths_seen), passes_per_role=role_entries,
                model_fits=model_hashes, suppression_replayed=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--output", type=Path, default=ARTIFACTS / "generator_verification.json")
    args = parser.parse_args()
    result = verify(args.artifacts)
    dump(args.output, result)
    print(f"{len(result['model_fits'])} verified fits and {result['generated_recording_shards']} proposal shards")


if __name__ == "__main__":
    main()
