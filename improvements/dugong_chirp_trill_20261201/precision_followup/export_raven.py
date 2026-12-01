"""Export an April ranker operating point as one Raven selection table per recording."""
import argparse
import csv
from dataclasses import dataclass
import json
from pathlib import Path
from shutil import copyfile

import numpy as np

from data import HERE, KIND, RESEARCH, SR, april_files, rows
from scoring import digest, dump, write_raven

ARTIFACTS = HERE / "artifacts"
ARM_NAMES = ("cnn", "metadata", "acoustic")


@dataclass
class ScoredFile:
    key: str
    fold: int
    frames: int
    boxes: np.ndarray
    scores: np.ndarray


def save_scores(destination, key, fold, frames, boxes, scores):
    from training import atomic_npz

    path = destination / f"fold{fold+1}" / (key.replace("/", "_") + ".npz")
    atomic_npz(path, key=np.asarray(key), fold=fold, frames=frames, boxes=boxes, scores=scores)


def load_scores(directory):
    files = []
    for path in sorted(directory.glob("fold*/*.npz")):
        with np.load(path, allow_pickle=False) as data:
            files.append(ScoredFile(str(data["key"]), int(data["fold"]), int(data["frames"]),
                                    data["boxes"], data["scores"]))
    if len(files) != 150 or len({item.key for item in files}) != 150:
        raise ValueError(f"Expected all 150 April recordings in {directory}, got {len(files)}")
    assert all(len(f.boxes) == len(f.scores) and np.isfinite(f.scores).all() for f in files)
    return files


def budget_cutoff(arrays, limit):
    """Choose a single minimum score with at most limit rows, keeping ties together."""
    values = np.sort(np.concatenate(arrays).astype(np.float64, copy=False))
    if limit >= len(values):
        return 0.0
    if limit == 0:
        return float(np.nextafter(values[-1], np.inf))
    candidate = float(values[-limit])
    if len(values) - np.searchsorted(values, candidate) <= limit:
        return candidate
    higher = np.searchsorted(values, candidate, side="right")
    return float(values[higher] if higher < len(values) else np.nextafter(candidate, np.inf))


def write_table(path, source, boxes, scores):
    path.parent.mkdir(parents=True, exist_ok=True)
    pending = path.with_suffix(path.suffix + ".partial")
    order = np.lexsort((boxes[:, 2], boxes[:, 0]))
    fields = ("Selection", "View", "Channel", "Begin Time (s)", "End Time (s)", "Low Freq (Hz)",
              "High Freq (Hz)", "Begin File", "File Offset (s)", "Rank Score", "CNN Confidence",
              "Estimated CNN Type", "CNN Head")
    with pending.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(fields)
        for number, index in enumerate(order, 1):
            a, b, lo, hi, confidence, kind, _, head = boxes[index]
            writer.writerow((number, "Spectrogram 1", 1, f"{a:.6f}", f"{b:.6f}", f"{lo:.3f}", f"{hi:.3f}",
                             source, f"{a:.6f}", f"{scores[index]:.9g}", f"{confidence:.9g}",
                             KIND[int(kind)], ("short", "long")[int(head)]))
    pending.replace(path)


def export(files, destination, cutoff, arm, point):
    info = {}
    for item in files:
        local_cut = cutoff[item.fold] if isinstance(cutoff, dict) else cutoff
        selected = item.scores.astype(np.float64, copy=False) >= local_cut
        folder, name = item.key.split("/")
        path = destination / folder / (name + ".Table.1.selections.txt")
        write_table(path, name, item.boxes[selected], item.scores[selected])
        info[item.key] = dict(selections=int(selected.sum()), cutoff=local_cut, path=str(path.relative_to(destination)))
    total = sum(x["selections"] for x in info.values())
    dump(destination / "manifest.json", dict(arm=arm, operating_point=point, rows=total, files=info))
    return total


def export_released(destination):
    """Bundle published April detections and exact copies of the frozen June tables."""
    frozen = json.loads((RESEARCH / "frozen_april.json").read_text())
    cutoff = frozen["cutoff"]
    totals = {}
    files = {}
    for item in april_files():
        boxes = rows(item, item.fold, "published", cutoff)
        relative = item.key + ".Table.1.selections.txt"
        path = destination / relative
        write_raven(path, boxes)
        files[item.key] = dict(origin="April held-date, selected mined fit", path=relative, rows=len(boxes),
                               sha256=digest(path))

    june = RESEARCH / "artifacts" / "june"
    metrics = json.loads((june / "metrics.json").read_text())["frozen"]["0.30"]
    evidence = json.loads((june / "manifest.json").read_text())
    for relative, checksum in evidence["output_sha256"].items():
        if relative.startswith("raven/D1_180626/") and relative.endswith(".Table.1.selections.txt"):
            source = june / relative
            name = relative.removeprefix("raven/")
            path = destination / name
            path.parent.mkdir(parents=True, exist_ok=True)
            if digest(source) != checksum:
                raise ValueError(f"Frozen June Raven table changed: {source}")
            copyfile(source, path)
            assert digest(path) == checksum
            with path.open(newline="") as stream:
                reader = csv.reader(stream, delimiter="\t")
                next(reader)
                selections = sum(1 for _ in reader)
            key = name.removesuffix(".Table.1.selections.txt")
            files[key] = dict(origin="Frozen June table, exact copy", path=name, rows=selections, sha256=checksum)

    for key, item in files.items():
        folder = key.split("/")[0]
        group = totals.setdefault(folder, dict(files=0, selections=0))
        group["files"] += 1
        group["selections"] += item["rows"]
    assert {f: v["files"] for f, v in totals.items()} == {"D1_080426":73, "D1_120426":77, "D1_180626":99}
    assert totals["D1_080426"]["selections"] + totals["D1_120426"]["selections"] == 974 + 313801
    assert totals["D1_180626"]["selections"] == metrics["tp"] + metrics["fp"]
    dump(destination / "manifest.json", dict(cutoff=cutoff, folders=totals, files=files,
                                             frozen_april_sha256=digest(RESEARCH / "frozen_april.json")))
    for folder, totals in sorted(totals.items()):
        print(f"{folder}: {totals['files']} tables, {totals['selections']:,} selections")
    print(f"Raven tables: {destination}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arm", choices=ARM_NAMES + ("contextual", "shifted_context"), default="acoustic")
    parser.add_argument("--run-dir", type=Path, default=ARTIFACTS)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--released", action="store_true", help="Bundle the published April and June Raven tables")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--detections-per-hour", type=float)
    selection.add_argument("--cutoff", type=float)
    selection.add_argument("--train-cutoffs", action="store_true", help="Use the saved training-only cutoffs")
    args = parser.parse_args()
    if args.released:
        export_released(args.output or args.run_dir / "published_raven")
        return
    files = load_scores(args.run_dir / "scores" / args.arm)
    if args.train_cutoffs:
        info = json.loads((args.run_dir / "ranker_metrics.json").read_text())["arms"][args.arm]
        cutoff = {int(k): v for k, v in info["train_cutoffs"].items()}
        profile = "train_only_joint_recall"
    elif args.cutoff is not None:
        cutoff, profile = args.cutoff, "manual_cutoff"
    else:
        rate = 10.0 if args.detections_per_hour is None else args.detections_per_hour
        if not np.isfinite(rate) or rate < 0:
            parser.error("detections per hour must be finite and nonnegative")
        limit = int(rate * sum(x.frames for x in files) / SR / 3600)
        cutoff = budget_cutoff([x.scores for x in files], limit)
        profile = f"review_{rate:g}_per_h"
    directory = args.output or args.run_dir / "raven" / args.arm / profile
    count = export(files, directory, cutoff, args.arm, profile)
    print(f"Wrote {len(files)} Raven tables and {count:,} selections under {directory}")


if __name__ == "__main__":
    main()
