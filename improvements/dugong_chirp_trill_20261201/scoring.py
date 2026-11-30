"""Score owned, continuous predictions with Raven's chirp/trill denominators."""
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from corpus import KINDS, SR, center
from detector import COLUMNS, PROPOSAL_FLOOR
from event import counts, intervals, iou_matrix, match
from training import saved_rows

STRATA = (*KINDS, "faint", "nonfaint", *(f"{k}/{f}" for k in KINDS for f in ("faint", "nonfaint")))


@dataclass
class Block:
    region: object
    truth: list
    candidates: np.ndarray
    reduced: np.ndarray


def load_blocks(records, regions, dest):
    return [Block(r, [x for x in records[r.key].targets if r.contains(center(x))],
                  saved_rows(dest, r, "raw"), saved_rows(dest, r)) for r in regions]


def precision(n_tp, n_dets):
    return n_tp / n_dets if n_dets else 0.0


def gate(summary):
    return (all(summary["by_type"][k]["recall"] > 0.9 for k in KINDS)
            and (summary["precision"] or 0) > 0.8)


def score(blocks, cutoff, threshold=0.30, layer="reduced", prefix=None, audit=False):
    n_det, n_hit, initial_fp, frames = 0, 0, 0, 0
    totals, hits = Counter(), Counter()
    timing, dispositions = [], []
    for block in blocks:
        r = block.region
        frames += r.end - r.start
        truth = block.truth
        boxes = intervals(truth)
        proposed = getattr(block, layer)
        local_cutoff = cutoff[r.fold] if isinstance(cutoff, dict) else cutoff
        detections = proposed[proposed[:, 4] >= local_cutoff]
        pairs = match(boxes, detections[:, :2], threshold)
        associations = {i: (j, iou) for i, j, iou in pairs}
        matched_predictions = {j for _, j, _ in pairs}
        totals.update(label.kind for label in truth)
        totals.update("faint" if label.faint else "nonfaint" for label in truth)
        totals.update(f"{x.kind}/{'faint' if x.faint else 'nonfaint'}" for x in truth)
        hits.update(truth[i].kind for i, _, _ in pairs)
        hits.update("faint" if truth[i].faint else "nonfaint" for i, _, _ in pairs)
        hits.update(f"{truth[i].kind}/{'faint' if truth[i].faint else 'nonfaint'}" for i, _, _ in pairs)
        if prefix is not None and r.start < prefix * SR:
            initial_fp += sum(row[6] < prefix and j not in matched_predictions
                              for j, row in enumerate(detections))
        n_det += len(detections)
        n_hit += len(pairs)
        for i, j, iou in pairs:
            row = detections[j]
            timing.append((row[0] - truth[i].start, row[1] - truth[i].end, iou))
        if not audit:
            continue
        raw_matches = {i for i, _, _ in match(boxes, block.candidates[:, :2], threshold)}
        reduced_matches = {i for i, _, _ in match(boxes, block.reduced[:, :2], threshold)}
        for i, label in enumerate(truth):
            alternatives = block.candidates[
                (block.candidates[:, 6] >= label.start) & (block.candidates[:, 6] < label.end)]
            common = dict(file=r.key, selection=label.selection, type=label.kind, faint=label.faint,
                          truth=[label.start, label.end, label.low, label.high])
            if i in associations:
                j, iou = associations[i]
                choice = dict(status="matched", iou=iou, prediction=detections[j].tolist())
            else:
                if i in reduced_matches:
                    reason = "below threshold"
                elif i in raw_matches:
                    reason = "duplicate suppression"
                elif len(alternatives):
                    reason = "misplaced boundaries or competing match"
                else:
                    reason = "no proposal"
                near = block.candidates[
                    (block.candidates[:, 1] > label.start) & (block.candidates[:, 0] < label.end)]
                proposal = None
                if len(near):
                    ious = iou_matrix(boxes[i:i + 1], near[:, :2])[0]
                    j = int(np.argmax(ious))
                    proposal = dict(iou=float(ious[j]), prediction=near[j].tolist())
                choice = dict(status=reason, prediction=None, nearest_proposal=proposal)
            dispositions.append(dict(**common, **choice))
    summary = counts(n_hit, n_det - n_hit, totals["chirp"] + totals["trill"] - n_hit, frames / SR / 3600)
    summary["by_type"] = {k: dict(hits=hits[k], total=totals[k],
                                  recall=hits[k] / totals[k] if totals[k] else None)
                          for k in STRATA}
    summary["cutoff"] = cutoff
    if prefix is not None:
        summary["prefix_false_alarms"] = int(initial_fp)
    if timing:
        timing = np.asarray(timing)
        summary["timing"] = dict(
            median_signed_start_ms=float(np.median(timing[:, 0]) * 1000),
            median_signed_end_ms=float(np.median(timing[:, 1]) * 1000),
            median_abs_start_ms=float(np.median(np.abs(timing[:, 0])) * 1000),
            median_abs_end_ms=float(np.median(np.abs(timing[:, 1])) * 1000),
            p90_abs_start_ms=float(np.quantile(np.abs(timing[:, 0]), 0.90) * 1000),
            p90_abs_end_ms=float(np.quantile(np.abs(timing[:, 1]), 0.90) * 1000),
            median_iou=float(np.median(timing[:, 2])))
    if audit:
        summary["dispositions"] = dispositions
    return summary


def viable_predictions(boxes, rows, iou=0.30):
    if not len(rows) or not len(boxes):
        return rows[:0]
    order = np.argsort(rows[:, 0], kind="stable")
    sorted_rows = rows[order]
    longest = np.max(rows[:, 1] - rows[:, 0])
    valid = np.zeros(len(rows), dtype=bool)
    for box in boxes:
        a = np.searchsorted(sorted_rows[:, 0], box[0] - longest)
        b = np.searchsorted(sorted_rows[:, 0], box[1])
        if b > a:
            good = iou_matrix(box[None], sorted_rows[a:b, :2])[0] >= iou
            valid[order[a:b][good]] = True
    return rows[valid]


def threshold_curve(blocks, iou=0.30):
    """Evaluate every cutoff at which a new potential match enters the pool."""
    differences = defaultdict(lambda: np.zeros(len(KINDS), dtype=np.int64))
    scores = []
    totals = Counter()
    for block in blocks:
        rows = block.reduced
        scores.append(rows[:, 4])
        totals.update(x.kind for x in block.truth)
        boxes = intervals(block.truth)
        potential = viable_predictions(boxes, rows, iou)
        previous = np.zeros(len(KINDS), dtype=np.int64)
        for cutoff in np.unique(potential[:, 4])[::-1]:
            selected = potential[potential[:, 4] >= cutoff]
            hits = Counter(block.truth[i].kind for i, _, _ in match(boxes, selected[:, :2], iou))
            observed = np.asarray([hits[k] for k in KINDS])
            differences[float(cutoff)] += observed - previous
            previous = observed
    # Entering an unmatched prediction by itself cannot improve any objective.
    differences[float(PROPOSAL_FLOOR)]
    differences[1.0]
    grid = np.asarray(sorted(differences, reverse=True))
    ranked = np.sort(np.concatenate(scores)) if scores else np.empty(0)
    dets = len(ranked) - np.searchsorted(ranked, grid)
    curve = []
    hits = np.zeros(len(KINDS), dtype=np.int64)
    for cutoff, n_det in zip(grid, dets):
        hits += differences[float(cutoff)]
        curve.append(dict(cutoff=float(cutoff), detections=int(n_det), hits=hits.tolist(),
                          totals=[totals[k] for k in KINDS], precision=precision(int(hits.sum()), int(n_det)),
                          recalls=[int(hits[i]) / totals[k] if totals[k] else 0.0 for i, k in enumerate(KINDS)]))
    return curve


def choose_cutoff(curve):
    eligible = [x for x in curve if min(x["recalls"]) > 0.9]
    if eligible:
        return max(eligible, key=lambda x: (x["precision"], min(x["recalls"]), x["cutoff"]))
    return max(curve, key=lambda x: (min(x["recalls"]), x["precision"], x["cutoff"]))


def dump(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    pending = path.with_suffix(path.suffix + ".partial")
    pending.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")
    pending.replace(path)


def digest(path):
    with path.open("rb") as stream:
        return sha256_file(stream)


def sha256_file(stream):
    checksum = sha256()
    while chunk := stream.read(1024 * 1024):
        checksum.update(chunk)
    return checksum.hexdigest()


def write_raven(path, rows):
    """One table per source. Start and end are seconds within that source."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(("Selection", "View", "Channel", "Begin Time (s)", "End Time (s)",
                         "Low Freq (Hz)", "High Freq (Hz)", "Confidence", "Estimated Type", "Center (s)", "Head"))
        for i, row in enumerate(sorted(rows, key=lambda x: (x[0], x[2])), 1):
            writer.writerow((i, "Spectrogram 1", 1, f"{row[0]:.6f}", f"{row[1]:.6f}",
                             f"{row[2]:.3f}", f"{row[3]:.3f}", f"{row[4]:.8f}",
                             KINDS[int(row[5])], f"{row[6]:.6f}", ("short", "long")[int(row[7])]))


def row_line(name, s):
    c, t = [s["by_type"][k] for k in KINDS]
    pct = f"{s['precision']:.2%}" if s["precision"] is not None else "—"
    fp_rate = f"{s['unmatched_per_hour']:.2f}" if s["unmatched_per_hour"] is not None else "—"
    return (f"| {name} | {c['hits']}/{c['total']} | {t['hits']}/{t['total']} | "
            f"{s['tp']} / {s['fp']} / {s['fn']} | {pct} | {fp_rate} |")


TABLE_HEADER = [
    "| Model or split | Chirps | Trills | TP / unmatched / FN | Precision | Unmatched/h |",
    "|---|---:|---:|---:|---:|---:|",
]
