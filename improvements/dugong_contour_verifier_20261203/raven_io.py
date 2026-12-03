"""Lossless sample-clock Raven selections and joined reference ledgers."""
import csv

import numpy as np

from common import KINDS, SR, TABLES, dump
from event import intervals, match

RAVEN_FIELDS = (
    "Selection", "View", "Channel", "Begin Time (s)", "End Time (s)",
    "Low Freq (Hz)", "High Freq (Hz)", "Begin File", "File Offset (s)",
    "Rank Score", "CNN Confidence", "Estimated Type", "Estimated CNN Type",
    "CNN Head", "Candidate ID", "Begin Sample", "End Sample", "Center Sample",
)


def ordered(boxes, selected):
    indices = np.flatnonzero(selected)
    sort = np.lexsort((indices, boxes[indices, 2], boxes[indices, 0]))
    return indices[sort]


def write_table(path, source, boxes, scores, selected, subtype=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    pending = path.with_suffix(path.suffix + ".partial")
    indices = ordered(boxes, selected)
    with pending.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(RAVEN_FIELDS)
        for i, j in enumerate(indices, start=1):
            a, b, lo, hi, confidence, kind, center, head = boxes[j]
            start, end, center_sample = (round(t*SR) for t in (a, b, center))
            rank_kind = kind if subtype is None else subtype[j]
            writer.writerow((i, "Spectrogram 1", 1, f"{start/SR:.9f}", f"{end/SR:.9f}", f"{lo:.12g}",
                             f"{hi:.12g}", source, f"{start/SR:.9f}", f"{scores[j]:.17g}",
                             f"{confidence:.17g}", KINDS[int(rank_kind)], KINDS[int(kind)],
                             ("short", "long")[int(head)], int(j)+1, start, end, center_sample))
    pending.replace(path)
    return indices


def read_table(path):
    boxes, selected, scores = [], [], []
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            start, end = int(row["Begin Sample"]), int(row["End Sample"])
            offset = float(row["File Offset (s)"])
            duration = float(row["End Time (s)"]) - float(row["Begin Time (s)"])
            if (round(SR*offset), round(SR*(offset+duration))) != (start, end):
                raise ValueError(f"Raven and sample times disagree: {path}")
            if row["Channel"] != "1":
                raise ValueError(f"Unexpected Raven channel: {path}")
            boxes.append((start/SR, end/SR, float(row["Low Freq (Hz)"]), float(row["High Freq (Hz)"]),
                          float(row["CNN Confidence"]), KINDS.index(row["Estimated Type"]),
                          int(row["Center Sample"])/SR, int(row["CNN Head"] == "long")))
            selected.append(int(row["Candidate ID"])-1)
            scores.append(float(row["Rank Score"]))
    return np.asarray(boxes, dtype=np.float64).reshape(-1, 8), np.asarray(selected, dtype=int), np.asarray(scores)


def reference_ledger(path, record, boxes, candidate_ids, scores):
    annotations = record.targets
    pairs = match(intervals(annotations), boxes[:, :2], .30)
    by_selection = {i: (j, iou) for i, j, iou in pairs}
    matched = {j for _, j, _ in pairs}
    table = TABLES.get(record.path.parent.name)
    annotations_ledger = []
    for i, label in enumerate(annotations):
        j, iou = by_selection.get(i, (-1, None))
        annotations_ledger.append(dict(source_table=table, source_selection=label.selection, kind=label.kind,
                                       start_sample=round(SR*label.start), end_sample=round(SR*label.end),
                                       original_note=label.note, low_hz=label.low, high_hz=label.high,
                                       raven_selection=j+1 if j >= 0 else None,
                                       candidate_id=int(candidate_ids[j])+1 if j >= 0 else None,
                                       timing_iou=iou, disposition="matched" if j >= 0 else "missed"))
    dump(path, dict(recording=record.key, frames=record.frames, annotations=annotations_ledger,
                    detections=[dict(raven_selection=j+1, candidate_id=int(k)+1, score=float(scores[j]),
                                     disposition="matched" if j in matched else "unmatched")
                                for j, k in enumerate(candidate_ids)]))
    return len(matched), len(boxes)-len(matched), len(annotations)-len(matched)
