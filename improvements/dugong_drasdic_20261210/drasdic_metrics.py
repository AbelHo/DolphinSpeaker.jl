"""Calibration and timing-only evaluation under canonical one-to-one matching."""
from collections import Counter, defaultdict
from dataclasses import dataclass
import csv
from math import floor

import numpy as np

from qualification import KINDS, SR
from decoder import CUTS, EMPTY, clock, decode, merge, pool
from event import intervals, match
from metrics import Scored, _strata, _summaries, top_mask

IOUS = (.30, .50)
RATES = (2, 10, 50)


@dataclass
class FrameInput:
    record: object
    stretch: int
    probs: np.ndarray


def span_ledger(items):
    return dict(files=len(items), seconds=sum(x.recording.frames for x in items) / SR,
                files_with_targets=sum(bool(x.recording.targets) for x in items),
                by_type={kind: sum(x.kind == kind for item in items for x in item.recording.targets) for kind in KINDS})


def scored(record, rows, rank=None):
    return Scored(record, EMPTY, EMPTY, rows, rows[:, 4] if rank is None else rank)


def true_ids(record, rows, iou, typed=False):
    truth = record.targets
    if not typed:
        return match(intervals(truth), rows[:, :2], iou)
    result = []
    for code, kind in enumerate(KINDS):
        true = np.flatnonzero([label.kind == kind for label in truth])
        pred = np.flatnonzero(rows[:, 5] == code)
        pairs = match(intervals(truth)[true], rows[pred, :2], iou)
        result.extend((int(true[i]), int(pred[j]), k) for i, j, k in pairs)
    return result


def lightweight(files, iou):
    total = Counter(label.kind for record, _ in files for label in record.targets)
    hit = Counter()
    reviews = 0
    for record, rows in files:
        reviews += len(rows)
        hit.update(record.targets[i].kind for i, _, _ in true_ids(record, rows, iou))
    hours = sum(record.frames for record, _ in files) / (SR * 3600)
    hits, totals = [hit[k] for k in KINDS], [total[k] for k in KINDS]
    tp = sum(hits)
    denom = reviews + 4 * sum(totals)
    return dict(hits=hits, totals=totals, reviews=reviews, tp=tp, unmatched=reviews - tp,
                precision=tp / reviews if reviews else None, f2=5 * tp / denom if denom else 0.,
                recalls=[a / b if b else None for a, b in zip(hits, totals, strict=True)],
                unmatched_per_hour=(reviews - tp) / hours if hours else None)


def rank_and_grid(items, minimum, maps=None, with_grid=True):
    raw, same_peak = [], []
    for item in items:
        every_cut, unique_peaks = pool(item.probs, minimum, item.stretch, item.record.frames)
        raw.append(every_cut)
        same_peak.append(unique_peaks)
    if maps is None:
        scores = np.concatenate(same_peak)
        maps = [np.sort(scores[scores[:, 5] == kind, 4]) for kind in range(len(KINDS))]
    population = []
    for item, full, peaks in zip(items, raw, same_peak, strict=True):
        unique, rank, _ = merge(peaks, maps)
        population.append(Scored(item.record, full, peaks, unique, rank))
    grid = []
    if with_grid:
        for cut in (None, *CUTS):
            rows = [decode(item.probs, cut, minimum, item.stretch, item.record.frames, maps) for item in items]
            values = {str(iou): lightweight([(x.record, row[0]) for x, row in zip(items, rows, strict=True)], iou)
                      for iou in IOUS}
            grid.append(dict(cut=cut, metrics=values, cross_stream_suppressed=sum(row[2] for row in rows)))
    return population, maps, grid


def f2_order(point):
    row = point["metrics"]["0.3"]
    return row["f2"], min((x for x in row["recalls"] if x is not None), default=0.), -row["reviews"], point["cut"] or 1.


def recall_match(grid, hits, iou):
    def stats(item):
        return item["metrics"][str(iou)]

    eligible = [p for p in grid if all(got >= want for got, want in zip(stats(p)["hits"], hits, strict=True))]
    return min(eligible, key=lambda p: (stats(p)["unmatched"], stats(p)["reviews"], -(p["cut"] or 1.)), default=None)


def cutoff_snapshot(grid, reference_hits=None):
    best = max(grid, key=f2_order)
    eligible = [p for p in grid if all((recall or 0.) > .90 for recall in p["metrics"]["0.3"]["recalls"])]
    recall_first = max(eligible, key=lambda p: (p["metrics"]["0.3"]["precision"], f2_order(p)), default=None)
    matched = recall_match(grid, reference_hits, .30) if reference_hits is not None else None
    return dict(f2=best, recall_match=matched, recall_first=recall_first, grid=grid,
                target_hits=reference_hits, scope="prespecified sigmoid cut grid")


def minimum_duration(prompts):
    return [min(p.stop - p.start for p in prompts[kind]) / SR for kind in KINDS]


def decoder_output(items, cut, minimum, maps, heuristic=True):
    output, duplicates = [], 0
    for item in items:
        rows, rank, removed = decode(item.probs, cut, minimum, item.stretch, item.record.frames, maps, heuristic)
        duplicates += removed
        output.append(scored(item.record, rows, rank))
    return output, duplicates


def budget_masks(files, rate):
    seconds = sum(x.recording.frames for x in files) / SR
    target = floor(seconds * rate / 3600 + .5)
    actual = min(sum(len(x.boxes) for x in files), target)
    return top_mask(files, actual), dict(requested=target, actual=actual, shortfall=target - actual)


def select_budget(files, rate):
    masks, budget = budget_masks(files, rate)
    output = [scored(x.recording, x.boxes[masks[x.recording.key]], x.scores[masks[x.recording.key]]) for x in files]
    return output, budget


def write_raven(path, item):
    """A waveform selection table contains only time and source coordinates."""
    path.parent.mkdir(parents=True, exist_ok=True)
    pending = path.with_suffix(".partial")
    order = np.lexsort((item.boxes[:, 5], item.boxes[:, 1], item.boxes[:, 0]))
    with pending.open("w", newline="") as file:
        writer = csv.writer(file, delimiter="\t")
        writer.writerow(("Selection", "View", "Channel", "Begin Time (s)", "End Time (s)", "Begin File",
                         "File Offset (s)", "Prompt Type", "Peak Probability", "Rank Score", "Begin Sample",
                         "End Sample", "Score Peak Sample", "Model Seconds Per Source Second"))
        for idx, index in enumerate(order, 1):
            start, stop, _, _, confidence, kind, peak, stretch = item.boxes[index]
            a, b, p = [round(x * SR) for x in (start, stop, peak)]
            writer.writerow((idx, "Waveform 1", 1, f"{a / SR:.9f}", f"{b / SR:.9f}", item.recording.path.name,
                             f"{a / SR:.9f}", KINDS[int(kind)], f"{confidence:.9g}", f"{item.scores[index]:.17g}",
                             a, b, p, int(stretch)))
    pending.replace(path)


def outcome(files, raven=None, timing_only=True):
    result = dict(exposure=span_ledger(files), metrics={}, by_date={}, by_file={}, matched={})
    dates = defaultdict(list)
    for item in files:
        key = item.recording.key
        dates[item.recording.path.stem[:8]].append(item)
        if raven is not None:
            write_raven(raven / f"{key}.Table.1.selections.txt", item)
    for iou in IOUS:
        key = str(iou)
        result["metrics"][key], result["matched"][key] = detailed(files, iou, timing_only)
        result["by_date"][key] = {date: lightweight([(x.recording, x.boxes) for x in col], iou)
                                  for date, col in sorted(dates.items())}
        result["by_file"][key] = {x.recording.key: lightweight([(x.recording, x.boxes)], iou) for x in files}
    return result


def detailed(files, iou, timing_only):
    stats = _summaries([(x.recording.targets, x.boxes, x.recording.frames / (3600 * SR)) for x in files], iou)
    stats.pop("fp", None)
    if timing_only:
        stats.pop("band_center_compatible", None)
        stats.pop("band_center_compatibility", None)
    strata = defaultdict(Counter)
    strict, matches = Counter(), {}
    for item in files:
        rec, rows = item.recording, item.boxes
        truth = rec.targets
        pairs = {i: (j, overlap) for i, j, overlap in true_ids(rec, rows, iou)}
        if pairs:
            matches[rec.key] = {str(truth[i].selection): dict(kind=truth[i].kind,
                                 samples=[round(SR * x) for x in rows[j, :2]], iou=overlap,
                                 prompt_stream=KINDS[int(rows[j, 5])]) for i, (j, overlap) in pairs.items()}
        strict.update(truth[i].kind for i, _, _ in true_ids(rec, rows, iou, typed=True))
        label_groups = {**_strata(truth), "short": [i for i, label in enumerate(truth) if label.end - label.start <= .060]}
        for name, ids in label_groups.items():
            for i in ids:
                kind = truth[i].kind
                strata[name][f"{kind}_total"] += 1
                strata[name][f"{kind}_hits"] += i in pairs
    stats["timing_and_type"] = {kind: dict(tp=strict[kind], total=stats["by_type"][kind]["total"],
                                recall=strict[kind] / stats["by_type"][kind]["total"]
                                if stats["by_type"][kind]["total"] else None) for kind in KINDS}
    stats["strata_by_type"] = {name: dict(counts) for name, counts in strata.items()}
    return stats, matches


def ceilings(population, stretches):
    ledger = {}
    for name, field in (("decoded_cut_union", "raw"), ("same_peak_suppressed", "reduced"), ("review_pool", "boxes")):
        ledger[name] = {str(iou): lightweight([(x.recording, getattr(x, field)) for x in population], iou)
                        for iou in IOUS}
    grid = []
    for item in population:
        resolution = clock(stretches[item.recording.key])
        grid.extend((x.end - x.start, resolution, x.kind) for x in item.recording.targets)
    ledger["labels_at_or_below_one_frame"] = {kind: sum(d <= r and k == kind for d, r, k in grid) for kind in KINDS}
    return ledger
