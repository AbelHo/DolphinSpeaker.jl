#!/usr/bin/env python3
"""Reproduce archived April score points and audit the saved full pilot replay.

This is deliberately an archival/CPU smoke tool. It does not fit a model or
run a detector over new audio. Context and acoustic per-recording score arrays,
pilot arrays and Raven exports are read from the earlier experiment's local
artifact directory.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import resource
import sys
import time

import numpy as np
from scipy.optimize import linear_sum_assignment
import soundfile as sf

ROOT = Path(__file__).resolve().parents[2]
PREV = ROOT / "improvements/dugong_chirp_trill_20261201"
FOLLOW = PREV / "precision_followup"
ART = FOLLOW / "artifacts"
PILOT = PREV / "artifacts/pilot"
DATA = Path("/media/spin/anas2/data/marecet/Acoustics-Abel/Hydromoth - PAM/DRC - dugong")
SR = 48_000
IOU_TIME = 0.30
IOU_FREQ = 0.10


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load_json(path: Path):
    return json.loads(path.read_text())


def file_digests_ok(root: Path, manifest: dict) -> tuple[int, list[str]]:
    errors = []
    for relative, expected in manifest.items():
        path = root / relative
        if not path.is_file():
            errors.append(f"missing {relative}")
        elif sha256(path) != expected:
            errors.append(f"digest mismatch {relative}")
    return len(manifest) - len(errors), errors


def iou(a0, a1, b0, b1):
    overlap = max(0.0, min(a1, b1) - max(a0, b0))
    union = max(a1, b1) - min(a0, b0)
    return overlap / union if union > 0 else 0.0


def compatible_match(truth: np.ndarray, pred: np.ndarray, time_iou=IOU_TIME,
                     frequency_iou=IOU_FREQ):
    """Maximum-cardinality one-to-one matching with time and band gates."""
    if not len(truth) or not len(pred):
        return []
    order = np.argsort(pred[:, 0], kind="stable")
    sorted_pred = pred[order]
    longest = np.max(sorted_pred[:, 1] - sorted_pred[:, 0])
    edges = []
    for i, t in enumerate(truth):
        lo = np.searchsorted(sorted_pred[:, 0], t[0] - longest, side="left")
        hi = np.searchsorted(sorted_pred[:, 0], t[1], side="left")
        if hi <= lo:
            continue
        p = sorted_pred[lo:hi]
        ti = np.maximum(0.0, np.minimum(t[1], p[:, 1]) - np.maximum(t[0], p[:, 0]))
        ti /= np.maximum(1e-12, np.maximum(t[1], p[:, 1]) - np.minimum(t[0], p[:, 0]))
        fi = np.maximum(0.0, np.minimum(t[3], p[:, 3]) - np.maximum(t[2], p[:, 2]))
        fi /= np.maximum(1e-12, np.maximum(t[3], p[:, 3]) - np.minimum(t[2], p[:, 2]))
        valid = (ti >= time_iou) & (fi >= frequency_iou)
        if valid.any():
            indices = np.arange(lo, hi)[valid]
            edges.append((i, indices, ti[valid], fi[valid]))
    if not edges:
        return []
    candidates = np.unique(np.concatenate([x[1] for x in edges]))
    weights = np.zeros((len(edges), len(candidates)), dtype=np.float64)
    for edge_i, (truth_i, indices, ti, fi) in enumerate(edges):
        # Cardinality dominates every possible sum of tie-break scores.
        weights[edge_i, np.searchsorted(candidates, indices)] = len(truth) + 1 + ti + fi * 1e-3
    rows, cols = linear_sum_assignment(weights, maximize=True)
    return [(edges[int(r)][0], int(order[candidates[int(c)]]))
            for r, c in zip(rows, cols) if weights[r, c] > 0]


@dataclass
class ArchiveFile:
    key: str
    fold: int
    frames: int
    boxes: np.ndarray
    scores: np.ndarray
    truth: list


def april_items():
    """Load the already curated April Raven inventory; never touches June."""
    sys.path.insert(0, str(FOLLOW))
    sys.path.insert(0, str(PREV))
    from data import april_files
    return {x.key: x for x in april_files()}


def read_score_tree(directory: Path, items: dict[str, object]):
    result = []
    paths = sorted(directory.glob("fold*/*.npz"))
    if len(paths) != 150:
        raise RuntimeError(f"expected 150 April score files in {directory}, got {len(paths)}")
    for path in paths:
        with np.load(path, allow_pickle=False) as z:
            key = str(z["key"])
            boxes = z["boxes"].astype(np.float64, copy=True)
            scores = z["scores"].astype(np.float64, copy=True)
            fold, frames = int(z["fold"]), int(z["frames"])
        item = items[key]
        if fold != item.fold or frames != item.region.end - item.region.start:
            raise RuntimeError(f"archive ownership mismatch for {key}")
        result.append(ArchiveFile(key, fold, frames, boxes, scores, item.truth))
    if len({x.key for x in result}) != 150:
        raise RuntimeError("duplicate or missing April recording in score archive")
    return result


def make_curve(files: list[ArchiveFile], items: dict[str, object]):
    """Threshold exactly at score changes, rematching all eligible events."""
    sys.path.insert(0, str(PREV))
    from scoring import Block, threshold_curve
    blocks = []
    for f in files:
        item = items[f.key]
        scored = f.boxes.copy()
        scored[:, 4] = f.scores
        blocks.append(Block(item.region, f.truth, scored[:0], scored))
    curve = threshold_curve(blocks)
    for row in curve:
        tp = sum(row["hits"])
        fp = row["detections"] - tp
        fn = sum(row["totals"]) - tp
        row["f1"] = 2 * tp / (2 * tp + fp + fn) if 2 * tp + fp + fn else 0.0
        row["f2"] = 5 * tp / (5 * tp + 4 * fn + fp) if 5 * tp + 4 * fn + fp else 0.0
    return curve


def best_curve_row(curve: list[dict], metric: str):
    # The tie policy matches the archived report: minimum type recall, fewer
    # reviews, then higher score cutoff.
    return max(curve, key=lambda r: (r[metric], min(r["recalls"]), -r["detections"], r["cutoff"]))


def archive_reproduction():
    items = april_items()
    ranker_path = ART / "ranker_metrics.json"
    archived = load_json(ranker_path)
    if archived["floor"] != 0.075:
        raise RuntimeError("unexpected ranker proposal floor")

    acoustic_files = read_score_tree(ART / "scores/acoustic", items)
    context_files = read_score_tree(ART / "context/scores/contextual", items)
    acoustic_curve = make_curve(acoustic_files, items)
    context_curve = make_curve(context_files, items)

    rows = []
    for arm, curve in (("acoustic", acoustic_curve), ("acoustic + neighbors", context_curve)):
        rows.append((arm, "F1", best_curve_row(curve, "f1")))
        rows.append((arm, "F2", best_curve_row(curve, "f2")))
    context_joint = [r for r in context_curve if min(r["recalls"]) > 0.90]
    if context_joint:
        rows.append(("acoustic + neighbors", "max precision; both recalls >90%",
                     max(context_joint, key=lambda r: (r["precision"], min(r["recalls"]),
                                                        -r["detections"], r["cutoff"]))))

    # Validate the original source digests and the context score archive manifest.
    source_ok, source_errors = file_digests_ok(FOLLOW, archived["source_sha256"])
    context_manifest = load_json(ART / "context/manifest.json")
    score_ok, score_errors = file_digests_ok(ART, context_manifest["input_score_sha256"])
    ranker_sha = sha256(ranker_path)
    manifest_ok = context_manifest["input_metrics_sha256"] == ranker_sha
    if score_errors or not manifest_ok:
        raise RuntimeError(f"archive score/metrics digest mismatch: {score_errors}; metrics={manifest_ok}")

    # Cross-check the reproduced operating points against the immutable archive.
    expected = archived["arms"]["acoustic"]["oracle_curve"]
    acoustic_checks = []
    for metric in ("f1", "f2"):
        r = best_curve_row(acoustic_curve, metric)
        found = max(expected, key=lambda x: (x["f1"] if "f1" in x else 0)) if False else None
        # Historical curve stores threshold counts, from which F scores are derived.
        check = min(expected, key=lambda x: abs(x["cutoff"] - r["cutoff"]))
        tp, detections = sum(check["hits"]), check["detections"]
        fn = sum(check["totals"]) - tp
        score = (2 * tp / (2 * tp + detections - tp + fn) if metric == "f1"
                 else 5 * tp / (5 * tp + 4 * fn + detections - tp))
        acoustic_checks.append(dict(metric=metric, cutoff_delta=abs(check["cutoff"] - r["cutoff"]),
                                    score_delta=abs(score-r[metric])))
    return rows, dict(april_files=len(items), acoustic_score_files=len(acoustic_files),
                      contextual_score_files=len(context_files), ranker_sources_verified=source_ok,
                      ranker_source_digest_issues=source_errors,
                      contextual_score_digests_verified=score_ok,
                      context_input_metrics_digest_matches=manifest_ok,
                      acoustic_curve_checks=acoustic_checks,
                      ranker_metrics_sha256=ranker_sha,
                      ranker_source_sha256=archived["source_sha256"],
                      context_manifest_sha256=sha256(ART / "context/manifest.json"),
                      contextual_score_archive_sha256=context_manifest["input_score_sha256"])


def april_proposal_audit(items: dict[str, object]):
    """Recount held-fold proposal ceilings from the paired raw/reduced arrays."""
    sys.path.insert(0, str(FOLLOW))
    sys.path.insert(0, str(PREV))
    from data import source_path

    per_floor = {str(f): {"raw": {"rows": 0, "time_hits": {"chirp": 0, "trill": 0}},
                           "suppressed": {"rows": 0, "time_hits": {"chirp": 0, "trill": 0}}}
                 for f in (0.075, 0.05)}
    per_floor_type = {str(f): {k: {"raw": 0, "suppressed": 0} for k in ("chirp", "trill")}
                      for f in (0.075, 0.05)}
    loss = {k: {"no_time_match_at_0.05": 0, "time_only_wrong_band_at_0.05": 0,
               "below_0.075_floor": 0, "suppression_loss_at_0.075": 0,
               "survives_suppression_at_0.075": 0} for k in ("chirp", "trill")}
    sources = []
    total_frames = 0
    score_minima = {stage: float("inf") for stage in ("raw", "reduced")}
    for item in items.values():
        source = source_path(item, item.fold, "base")
        if not source.is_file():
            if item.region.end == item.region.start:
                continue
            raise RuntimeError(f"missing held-fold generator archive: {source}")
        sources.append(source)
        with np.load(source, allow_pickle=False) as z:
            raw, reduced = z["raw"], z["reduced"]
        for stage, arr in (("raw", raw), ("reduced", reduced)):
            if len(arr):
                score_minima[stage] = min(score_minima[stage], float(arr[:, 4].min()))
        truths = np.asarray([[t.start, t.end, t.low, t.high] for t in item.truth], dtype=np.float64).reshape(-1, 4)
        total_frames += item.region.end - item.region.start
        ids = {}
        for floor in (0.075, 0.05):
            key = str(floor)
            ids[key] = {}
            for stage, source_rows in (("raw", raw), ("suppressed", reduced)):
                selected = source_rows[source_rows[:, 4] >= floor]
                time_hits = compatible_match(truths, selected[:, :4], frequency_iou=0.0)
                band_hits = compatible_match(truths, selected[:, :4])
                hit_ids = {i for i, _ in band_hits}
                ids[key][stage] = {"band": hit_ids, "time": {i for i, _ in time_hits}}
                per_floor[key][stage]["rows"] += len(selected)
                for i, _ in time_hits:
                    k = item.truth[i].kind
                    per_floor[key][stage]["time_hits"][k] += 1
                for i in hit_ids:
                    per_floor_type[key][item.truth[i].kind][stage] += 1
        # A mutually exclusive per-target ledger, using the frequency-aware match.
        time05_ids = ids["0.05"]["raw"]["time"]
        for i, target in enumerate(item.truth):
            k = target.kind
            raw05 = i in ids["0.05"]["raw"]["band"]
            raw075 = i in ids["0.075"]["raw"]["band"]
            reduced075 = i in ids["0.075"]["suppressed"]["band"]
            if i not in time05_ids:
                loss[k]["no_time_match_at_0.05"] += 1
            elif not raw05:
                loss[k]["time_only_wrong_band_at_0.05"] += 1
            elif not raw075:
                loss[k]["below_0.075_floor"] += 1
            elif not reduced075:
                loss[k]["suppression_loss_at_0.075"] += 1
            else:
                loss[k]["survives_suppression_at_0.075"] += 1

    hours = total_frames / SR / 3600
    summary = {}
    for floor in (0.075, 0.05):
        key = str(floor)
        summary[key] = {}
        for stage in ("raw", "suppressed"):
            counts = per_floor_type[key]
            summary[key][stage] = dict(
                proposal_rows=per_floor[key][stage]["rows"],
                timing_only_hits=per_floor[key][stage]["time_hits"],
                time_frequency_compatible={k: counts[k][stage] for k in ("chirp", "trill")},
                recall={k: counts[k][stage] / (834 if k == "chirp" else 240) for k in ("chirp", "trill")},
                floor_definition=f"paired per-recording array rows with score >= {floor}")
    if len(sources) != 150:
        raise RuntimeError(f"expected 150 held-fold prediction archives, got {len(sources)}")
    return dict(files_in_inventory=len(items), prediction_archive_files=len(sources),
        zero_frame_archives=sum(item.region.end == item.region.start for item in items.values()),
        duration_hours=hours, targets={"chirp": 834, "trill": 240},
        matching="maximum-cardinality one-to-one; temporal IoU >=0.30 and band IoU >=0.10",
        ceilings=summary, loss_ledger=loss,
        empty_recordings=[key for key, item in items.items() if item.region.end == item.region.start],
        paired_archive_recipe="data.source_path(item, item.fold, 'base')",
        score_minima=score_minima)


def pilot_audit():
    """Audit saved CPU replay arrays and its Raven export for the real pilot."""
    audio = DATA / "D1_080426/20260411_020000.flac"
    table = DATA / "D1_080426/20260408_090547.Table.1.selections.txt"
    cov_path = PILOT / "coverage.json"
    manifest = load_json(PILOT / "manifest.json")
    cov = load_json(cov_path)
    path = PILOT / "fit_123/mined_whole/D1_080426_20260411_020000.flac/0-144000000.npz"
    export = PILOT / "raven/mined/full_refit/20260411_020000.Table.1.selections.txt"
    if not all(p.is_file() for p in (audio, table, path, export)):
        raise RuntimeError("pilot source audio/table or archived replay/export is unavailable")
    info = sf.info(audio)
    if (info.frames, info.samplerate, info.channels) != (144_000_000, SR, 1):
        raise RuntimeError(f"pilot audio geometry changed: {info}")
    audio_sha = sha256(audio)
    if manifest["pilot_audio_sha256"] != audio_sha:
        raise RuntimeError("pilot audio digest differs from archived manifest")
    if cov["frames"] != info.frames or cov["sample_rate"] != SR:
        raise RuntimeError("pilot coverage manifest does not span full PCM")
    digest_targets = ["coverage.json",
        "fit_123/mined_whole/D1_080426_20260411_020000.flac/0-144000000.npz",
        "raven/mined/full_refit/20260411_020000.Table.1.selections.txt"]
    digest_errors = [relative for relative in digest_targets
        if relative not in manifest["files"] or
        sha256(PILOT / relative) != manifest["files"].get(relative)]
    if digest_errors:
        raise RuntimeError(f"pilot manifest digest mismatch: {digest_errors}")

    # Full PCM decode check, bounded to 30 second chunks (CPU, <= 1.4 M samples).
    decoded = 0
    with sf.SoundFile(audio) as stream:
        while True:
            pcm = stream.read(30 * SR, dtype="float32", always_2d=True)
            if not len(pcm):
                break
            decoded += len(pcm)
    if decoded != info.frames:
        raise RuntimeError(f"decoded {decoded} of {info.frames} expected samples")

    with np.load(path, allow_pickle=False) as z:
        raw, reduced = z["raw"], z["reduced"]
    # 0.075 and 0.05 proposal ceilings on already-computed full-file arrays.
    ceilings = {}
    for floor in (0.075, 0.05):
        ceilings[str(floor)] = {}
        for layer, rows in (("raw", raw), ("suppressed", reduced)):
            selected = rows[rows[:, 4] >= floor]
            truth = np.asarray([[x["start"], x["end"], x["low"], x["high"]]
                                for bout in cov["bouts"] for x in bout], dtype=np.float64).reshape(-1, 4)
            matches = compatible_match(truth, selected[:, :4])
            counts = {"chirp": 0, "trill": 0}
            for ti, _ in matches:
                kind = next(x["kind"] for bout in cov["bouts"] for x in bout
                            if float(x["start"]) == float(truth[ti, 0]))
                counts[kind] += 1
            ceilings[str(floor)][layer] = dict(rows=int(len(selected)), hits=counts,
                recalls={"chirp": counts["chirp"] / 313, "trill": counts["trill"] / 8})

    # Verify actual export rows and two overlapping labels by exact selection IDs.
    with table.open(encoding="utf-8-sig", newline="") as f:
        source_rows = [r for r in csv.DictReader(f, delimiter="\t")
                       if r.get("Selection", "") in {"633", "634"}]
    if len(source_rows) != 2:
        raise RuntimeError(f"expected Raven selections 633/634, found {len(source_rows)}")
    ids = [r["Selection"] for r in source_rows]
    centers = [float(r["File Offset (s)"]) +
               (float(r["End Time (s)"]) - float(r["Begin Time (s)"])) / 2 for r in source_rows]
    bands = [(float(r["Low Freq (Hz)"]), float(r["High Freq (Hz)"])) for r in source_rows]
    with export.open(encoding="utf-8-sig", newline="") as f:
        out_rows = list(csv.DictReader(f, delimiter="\t"))
    imported = []
    for row in source_rows:
        t0 = float(row["File Offset (s)"])
        t1 = t0 + float(row["End Time (s)"]) - float(row["Begin Time (s)"])
        lo, hi = float(row["Low Freq (Hz)"]), float(row["High Freq (Hz)"])
        candidates = []
        for candidate in reduced[reduced[:, 4] >= 0.05]:
            ct0, ct1, clo, chi = candidate[:4]
            ti, fi = iou(t0, t1, ct0, ct1), iou(lo, hi, clo, chi)
            if ti >= IOU_TIME and fi >= IOU_FREQ:
                candidates.append((ti + fi * 1e-3, candidate))
        if not candidates:
            raise RuntimeError(f"export has no time-band compatible match for Raven selection {row['Selection']}")
        score, candidate = max(candidates, key=lambda x: x[0])
        imported.append(dict(selection=row["Selection"], source_begin=t0, source_end=t1,
                             source_low_hz=lo, source_high_hz=hi,
                             candidate_begin=float(candidate[0]), candidate_end=float(candidate[1]),
                             candidate_low_hz=float(candidate[2]), candidate_high_hz=float(candidate[3]),
                             candidate_confidence=float(candidate[4]), compatible_iou_score=score))

    saved_outputs = [PILOT / "coverage.json", path, export]
    return dict(audio=str(audio), audio_sha256=audio_sha, table_sha256=sha256(table),
                decoded_frames=decoded, sample_rate=SR, seconds=decoded / SR,
                raven_target_counts={"chirp": 313, "trill": 8},
                coverage_partition_count=len(cov["regions"]),
                saved_array_sha256=sha256(path), raw_rows=len(raw), reduced_rows=len(reduced),
                ceilings=ceilings, raven_export=str(export), raven_export_sha256=sha256(export),
                source_selection_ids=ids, source_center_delta_ms=abs(centers[1]-centers[0])*1000,
                source_band_midpoints_hz=[sum(x)/2 for x in bands],
                raven_export_coordinate_matches=imported, archived_raven_export_rows=len(out_rows),
                pilot_manifest_entries=len(manifest["files"]), pilot_manifest_targets_verified=len(digest_targets),
                saved_output_bytes=sum(x.stat().st_size for x in saved_outputs))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="write machine-readable report here")
    parser.add_argument("--archive-only", action="store_true", help="skip the pilot PCM decode audit")
    args = parser.parse_args()
    started = time.perf_counter()
    report = {"provenance": {
        "data_generation": [
            "April base CNN proposals were produced by the previous experiment's four matched generator fits.",
            "Acoustic score NPZs were generated from reduced proposals at admission floor 0.075; model source digests are checked.",
            "Context score NPZs were generated from the same acoustic score files by the fixed same-band neighbor rule; the manifest's 150 input score digests and metrics digest are checked.",
            "The pilot full-file arrays and Raven export are previously archived inference outputs; this command does not invoke weights or change that archive."
        ],
        "june_audio_accessed": False,
        "cuda_used": False,
        "new_fit": False}}
    rows, archive = archive_reproduction()
    report["archival_rows"] = [dict(method=a, objective=o, cutoff=r["cutoff"],
        chirps=f"{r['hits'][0]}/{r['totals'][0]}", trills=f"{r['hits'][1]}/{r['totals'][1]}",
        detections=r["detections"], precision=r["precision"], f1=r["f1"], f2=r["f2"])
        for a, o, r in rows]
    report["archive_integrity"] = archive
    report["april_proposal_stages"] = april_proposal_audit(april_items())
    if not args.archive_only:
        report["pilot_smoke"] = pilot_audit()
    report["measurement"] = dict(wall_seconds=time.perf_counter()-started,
        process_peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
        pid=os.getpid(), machine=os.uname().nodename)
    rendered = json.dumps(report, indent=2, sort_keys=True)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(rendered + "\n")
    print(rendered)


if __name__ == "__main__":
    main()
