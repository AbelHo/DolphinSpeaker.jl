"""Run the dugong research detector and write reviewable selections for new audio."""
import argparse
import csv
import json
import math
from pathlib import Path

import joblib
import numpy as np
import soundfile as sf
import torch

from data import AudioFile, BASE, FLOOR, KIND, META, RESEARCH, SR, metadata
from context import with_context
from corpus import Recording, Region
from detector import COLUMNS, Spectrogram, scan
from evidence import FEATURES, compute
from experiment import FREEZE
from export_raven import ARTIFACTS, ScoredFile, budget_cutoff, write_table
from pilot_run import configure
from scoring import digest, dump
from training import atomic_npz, get_model

AUDIO_EXTENSIONS = {".flac", ".wav", ".rf64", ".w64"}


def inventory(path):
    if path.is_file():
        paths = [(Path(path.name), path)]
    elif path.is_dir():
        paths = [(file.relative_to(path), file) for file in sorted(path.rglob("*"))
                 if file.is_file() and file.suffix.lower() in AUDIO_EXTENSIONS]
    else:
        raise ValueError(f"Input not found: {path}")
    if not paths:
        raise ValueError(f"No WAV or FLAC recordings found in {path}")
    output = []
    for relative, file in paths:
        info = sf.info(file)
        if info.samplerate != SR or info.channels != 1:
            raise ValueError(f"{file}: expected 48000 Hz mono, got {info.samplerate} Hz and {info.channels} channels")
        if info.frames == (1 << 63) - 1:
            raise ValueError(f"{file}: the decoder reported an unknown frame count. Decode and verify it before scanning.")
        output.append((relative, Recording(file, info.frames, info.channels, [])))
    return output


def verify(path, expected):
    actual = digest(path)
    if actual != expected:
        raise ValueError(f"SHA-256 mismatch for {path}")
    return {"path": str(path), "sha256": actual}


def model_pair(method, fold, device):
    frozen = json.loads(FREEZE.read_text())
    if method == "frozen-cnn":
        weight = RESEARCH / frozen["weights_path"]
        receipt = {"cnn": verify(weight, frozen["weights_sha256"]), "freeze_sha256": digest(FREEZE)}
        return get_model(weight, device), None, frozen["decoder"]["peak_floor"], frozen["cutoff"], receipt

    metrics_path = ARTIFACTS / "ranker_metrics.json"
    metrics = json.loads(metrics_path.read_text())
    weight = BASE / f"fold{fold}" / "base.pt"
    ranker_path = ARTIFACTS / "models" / "acoustic" / f"fold{fold}.joblib"
    arm = metrics["arms"]["acoustic"]
    receipt = {
        "cnn": verify(weight, metrics["generator_weights"][str(fold)]),
        "ranker": verify(ranker_path, arm["calibration"][str(fold - 1)]["training_model_sha256"]),
        "april_metrics_sha256": digest(metrics_path),
        "pair": fold,
    }
    stored = joblib.load(ranker_path)
    width = len(META) + len(FEATURES)
    if (stored["width"] != width or stored["model"].n_features_in_ != width
            or set(stored["train_folds"]) != set(range(4)) - {fold - 1}):
        raise ValueError(f"Unexpected feature schema or fit partition in {ranker_path}")
    return get_model(weight, device), stored["model"], frozen["decoder"]["peak_floor"], None, receipt


def scan_file(record, model, spec, classifier, method, floor):
    region = Region(record.key, 0, record.frames, 0)
    with sf.SoundFile(record.path) as stream:
        raw, reduced = scan(model, spec, record, region, stream, minimum=floor)
    if classifier is None:
        return dict(raw=raw, reduced=reduced, candidates=reduced, rank_score=reduced[:, 4])
    selected = reduced[reduced[:, 4] >= FLOOR]
    # The saved acoustic pipeline accepts four proposal groups per recording.
    empty = selected[:0]
    item = AudioFile(record, region)
    evidence = compute(item, [selected, empty, empty, empty])["fold0"]
    features = np.column_stack((metadata(selected), evidence))
    local_score = classifier.predict_proba(features)[:, 1] if len(selected) else np.empty(0)
    rank_score = local_score
    bonus = np.zeros(len(selected))
    if method == "contextual":
        scored = ScoredFile(record.key, 0, record.frames, selected, local_score)
        updated, bonus = with_context(scored, 0.)
        rank_score = updated.scores
    return dict(raw=raw, reduced=reduced, candidates=selected, rank_score=rank_score,
                acoustic_score=local_score, context_log_odds_bonus=bonus, features=features,
                feature_names=np.asarray((*META, *FEATURES)))


def write_detections(path, boxes, scores, cutoff):
    path.parent.mkdir(parents=True, exist_ok=True)
    pending = path.with_suffix(".partial")
    order = np.lexsort((boxes[:, 2], boxes[:, 0]))
    with pending.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(("start_s", "end_s", "low_hz", "high_hz", "estimated_type", "cnn_confidence",
                         "rank_score", "center_s", "head", "selected_for_raven"))
        for i in order:
            start, end, lo, hi, confidence, kind, center, head = boxes[i]
            writer.writerow((f"{start:.6f}", f"{end:.6f}", f"{lo:.3f}", f"{hi:.3f}", KIND[int(kind)],
                             f"{confidence:.9g}", f"{scores[i]:.9g}", f"{center:.6f}",
                             ("short", "long")[int(head)], int(scores[i] >= cutoff)))
    pending.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="48 kHz mono WAV or FLAC, or a directory of recordings")
    parser.add_argument("--output", type=Path, required=True, help="New or empty output directory")
    parser.add_argument("--method", choices=("acoustic", "contextual", "frozen-cnn"), default="acoustic")
    parser.add_argument("--fold", type=int, choices=range(1, 5), default=1, help="Matching CNN and acoustic ranker pair")
    parser.add_argument("--device", choices=("auto", "cpu", "cuda"), default="auto")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--detections-per-hour", type=float)
    selection.add_argument("--top", type=int, help="Maximum total selections, handy on short clips")
    selection.add_argument("--cutoff", type=float, help="Explicit cutoff in the selected method's score units")
    args = parser.parse_args()
    for name, value in (("--detections-per-hour", args.detections_per_hour), ("--cutoff", args.cutoff)):
        if value is not None and (not math.isfinite(value) or value < 0):
            parser.error(f"{name} must be finite and nonnegative")
    if args.top is not None and args.top < 0:
        parser.error("--top must be nonnegative")
    files = inventory(args.input.resolve())
    out = args.output.resolve()
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        parser.error(f"Choose a new or empty output directory: {out}")
    auto = configure()
    if args.device == "cuda" and not torch.cuda.is_available():
        parser.error("CUDA is unavailable")
    device = auto if args.device == "auto" else torch.device(args.device)
    model, classifier, floor, default_cutoff, weights = model_pair(args.method, args.fold, device)
    spec = Spectrogram().to(device)
    scores = []
    hours = sum(f.frames for _, f in files) / SR / 3600
    for relative, f in files:
        result = scan_file(f, model, spec, classifier, args.method, floor)
        atomic_npz(out / "proposals" / (str(relative) + ".npz"), columns=np.asarray(COLUMNS), **result)
        scores.append(result["rank_score"])
        print(f"Scanned {relative}: {len(result['candidates']):,} scored proposals", flush=True)
    limit, rate = args.top, args.detections_per_hour
    cutoff = args.cutoff
    if cutoff is None and limit is None and rate is None:
        if default_cutoff is not None:
            cutoff = default_cutoff
        else:
            rate = 10.
    if rate is not None:
        limit = math.floor(rate * hours)
    if limit is not None:
        cutoff = budget_cutoff(scores, limit)
    details = {}
    for relative, f in files:
        archive = out / "proposals" / (str(relative) + ".npz")
        with np.load(archive, allow_pickle=False) as results:
            boxes, rank = results["candidates"], results["rank_score"]
            count_raw, count_reduced = len(results["raw"]), len(results["reduced"])
        selected = rank >= cutoff
        raven = out / "raven" / (str(relative) + ".Table.1.selections.txt")
        tsv = out / "detections" / (str(relative) + ".tsv")
        write_table(raven, relative.name, boxes[selected], rank[selected])
        write_detections(tsv, boxes, rank, cutoff)
        details[str(relative)] = dict(
            input=str(f.path), frames=f.frames, seconds=f.frames / SR, raw=count_raw, nms=count_reduced,
            scored=len(boxes), raven_selections=int(selected.sum()),
            proposals=str(archive.relative_to(out)), detections=str(tsv.relative_to(out)),
            raven=str(raven.relative_to(out)))
    dump(out / "manifest.json", dict(
        method=args.method, device=str(device), cnn_peak_floor=floor,
        reranker_floor=FLOOR if classifier is not None else None,
        cutoff=cutoff, total_review_slots=limit, requested_detections_per_hour=rate, audio_hours=hours,
        weights=weights, files=details))
    total = sum(x["raven_selections"] for x in details.values())
    print(f"Wrote {len(details)} Raven tables with {total:,} selections to {out}")


if __name__ == "__main__":
    main()
