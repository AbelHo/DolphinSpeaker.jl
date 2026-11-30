"""Train the singleton, coupled, and all-audio pilot fits."""
import argparse
from dataclasses import asdict
import json
from pathlib import Path

import soundfile as sf
import torch

from corpus import SR, pilot, training_regions
from detector import Spectrogram
from training import SEED, fit, get_model, scan_saved

RECIPE = {"iou_weight": 1.0, "mine_bin": 8, "mine_floor": 0.15}
ARTIFACTS = Path(__file__).resolve().parent / "artifacts/pilot"


def configure():
    torch.set_num_threads(2)
    torch.backends.cuda.matmul.allow_tf32 = True
    # Fixed batch geometry lets cuDNN choose its fast convolution kernels.
    torch.backends.cudnn.benchmark = False
    return torch.device("cuda" if torch.cuda.is_available() else "cpu")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ARTIFACTS)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    records, regions, bouts = pilot()
    record = next(iter(records.values()))
    record.pcm, rate = sf.read(record.path, dtype="float32")
    assert (len(record.pcm), rate) == (record.frames, SR)
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    (out / "coverage.json").write_text(json.dumps({
        "file": record.key, "frames": record.frames, "sample_rate": SR, "train_recipe": RECIPE,
        "regions": [asdict(r) for r in regions], "bouts": [[asdict(x) for x in b] for b in bouts],
    }, indent=2) + "\n")
    device = configure()
    print(f"Pilot {record.key}: {record.frames / SR}s, device {device}, folds guarded at 8s", flush=True)
    spec = Spectrogram().to(device)
    for index, folds in enumerate(((0,), (1,), (2,), (1, 2), (0, 2), (0, 1), (0, 1, 2))):
        dest = out / ("fit_" + "".join(str(f + 1) for f in folds))
        fit(records, training_regions(regions, set(folds)), dest, SEED + index, RECIPE, device, args.workers)
        for phase in ("base", "mined"):
            model = get_model(dest / f"{phase}.pt", device)
            mask = set(range(3)) - set(folds) or set(range(3))
            for f in sorted(mask):
                scan_saved(model, spec, records, [r for r in regions if r.fold == f], dest / f"{phase}_fold{f+1}")
    print("Pilot fits and full inference complete", flush=True)


if __name__ == "__main__":
    main()
