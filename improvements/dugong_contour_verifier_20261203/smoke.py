"""Exercise real full-file verifier crops and a chunk-boundary replay."""
import argparse
import json
from pathlib import Path
import resource
import time

import numpy as np
import torch

from common import ARTIFACTS, OLD, SR, atomic_npz, digest, dump
from corpus import Region, pilot
from data import AudioFile, rows
from export_raven import write_table
from features import TABULAR, extract
from infer import score_networks
from model import Verifier
from pilot_run import configure
from views import CORE, descriptors, view_batches


def smoke(output, device):
    records, _, _ = pilot()
    record = next(iter(records.values()))
    group = Region(record.key, 0, record.frames, 3)
    target = {x.selection:x for x in record.targets}
    overlap_publish = []
    for selection in ("633", "634"):
        label = target[selection]
        a, b = round(label.start * SR) / SR, round(label.end * SR) / SR
        overlap_publish.append([a, b, label.low, label.high, 1., 0., (a+b)/2, 0.])
    overlap_publish = np.asarray(overlap_publish, dtype=np.float64)
    # For controlled tiling checks introduce a long geometry and a chunk
    # crossing explicitly, independently of the generator's output.
    boundary = CORE / SR
    artificial = np.array([[boundary-.18,boundary+.42,5800,8350,.13,0,boundary+.05,1],
                           [179.72,186.062,3400,10100,.16,1,183.,1]], dtype=np.float64)
    diagnostic = np.concatenate((overlap_publish, artificial))
    local, wide = descriptors(diagnostic)
    def compare(core):
        return {int(i): (p.local[p.local_index[:,0] == j], p.wide[p.wide_index[:,0] == j])
                for ids, p in view_batches(record, group, diagnostic, core=core)
                for j, i in enumerate(ids)}
    original, alternate = compare(CORE), compare(CORE // 2)
    for i in range(len(diagnostic)):
        for left, right in zip(original[i], alternate[i]):
            if not np.array_equal(left, right):
                raise ValueError(f"Chunk-dependent crops in geometry {i}")
    # Distinct frequencies are retained despite the overlapping selection centers.
    f = overlap_publish[:, 2:4].mean(axis=1)
    assert abs(f[0] - f[1]) > 4000
    assert len(local[local[:,0] == 3]) > 1 and len(wide[wide[:,0] == 3]) > 1
    boxes = rows(AudioFile(record, group), 3, floor=.075)
    assert len(boxes) and record.frames == SR * 3000
    torch.manual_seed(20261203)
    network = Verifier(len(TABULAR), trace=True).to(device, memory_format=torch.channels_last).eval()
    if device.type == "cuda":
        torch.cuda.reset_peak_memory_stats()
    started = time.monotonic()
    features = extract(record, group, boxes)
    extraction = time.monotonic() - started
    result, _ = score_networks(record, group, boxes, features, {"unfit": network}, device)
    elapsed = time.monotonic() - started
    rank = result["unfit"][:, 0]
    order = np.argsort(-rank, kind="stable")[:25]
    export = output / "raven" / f"{record.path.name}.Table.1.selections.txt"
    write_table(export, record.path.name, boxes[order], rank[order])
    atomic_npz(output / "unfit_smoke.npz", boxes=boxes, scores=rank, features=features)
    metadata = dict(record=record.key, frames=record.frames, sample_rate=SR, channels=record.channels,
                    proposals=len(boxes), archive_sha256=digest(output / "unfit_smoke.npz"),
                    archive_bytes=(output / "unfit_smoke.npz").stat().st_size, raven_sha256=digest(export),
                    raven_rows=len(order), wall_seconds=elapsed, acoustic_feature_seconds=extraction,
                    proposals_per_wall_second=len(boxes)/elapsed,
                    cpu_peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,
                    cuda_peak_allocated_mib=torch.cuda.max_memory_allocated()/1024**2 if device.type == "cuda" else None,
                    verifier_untrained=True, device=str(device), real_full_file=True,
                    verified=["frequency-distinct overlapping 633/634", "chunk-grid crop equality",
                              "6.342 s long geometry tiles through both ends", "Raven table with scores"],
                    scenario_samples=np.rint(diagnostic[:, :2]*SR).astype(int).tolist())
    dump(output / "smoke.json", metadata)
    print(json.dumps(metadata, indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ARTIFACTS / "smoke")
    parser.add_argument("--device", choices=("cuda", "cpu"))
    args = parser.parse_args()
    device = configure()
    smoke(args.output, torch.device(args.device) if args.device else device)


if __name__ == "__main__":
    main()
