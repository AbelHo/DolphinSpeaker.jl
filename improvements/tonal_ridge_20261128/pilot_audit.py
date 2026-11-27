"""Diagnose coincidence and compare legacy outputs on the complete pilot."""
from collections import Counter
import csv
from dataclasses import asdict
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from event import dedup, evaluate, hand_score, intervals, iou_matrix
from labels import TARGETS, load

FOLDER = "D1_080426"
FILENAME = "20260411_020000.flac"


def paired_audit(labels, rows, threshold, time_shift, seconds):
    truth = intervals(labels)
    widths = rows[:,1] - rows[:,0]
    starts = (rows[:,0].astype(np.float64) + time_shift) % seconds
    ends = starts + widths
    sorted_idx = np.argsort(starts, kind="stable")
    starts, ends = starts[sorted_idx], ends[sorted_idx]
    times = np.column_stack((starts, ends))
    rows = rows[sorted_idx]
    ids, weights = [], []
    for i, pin in enumerate(truth):
        lo = np.searchsorted(starts, pin[0] - widths.max())
        hi = np.searchsorted(starts, pin[1])
        values = iou_matrix(truth[i:i+1], times[lo:hi])[0]
        indices = np.flatnonzero(values >= threshold)
        ids.append(indices + lo)
        weights.append(values[indices])
    cols = np.unique(np.concatenate(ids))
    time_scores = np.zeros((len(truth), len(cols)))
    band_scores = np.zeros_like(time_scores)
    for i,(idx,values) in enumerate(zip(ids,weights)):
        label = labels[i]
        ok = (rows[idx,4] >= label.low) & (rows[idx,4] <= label.high)
        cols_idx = np.searchsorted(cols, idx)
        time_scores[i,cols_idx] = len(truth) + 1 + values
        band_scores[i,cols_idx[ok]] = len(truth) + 1 + values[ok]
    out = dict(shift_s=time_shift, iou=threshold)
    for name, costs in (("time",time_scores),("time_plus_center_in_raven_band",band_scores)):
        i,j = linear_sum_assignment(costs,maximize=True)
        ok = costs[i,j] > 0
        out[name] = int(ok.sum())
        if name == "time":
            centers = rows[cols[j[ok]],4]
            out["chosen_time_only_pairs_with_center_in_band"] = sum(
                labels[k].low <= float(center) <= labels[k].high for k,center in zip(i[ok],centers))
    return out


def outcome(rows, labels, seconds, tiou):
    metrics, groups, timing, _, auxiliary = evaluate(rows, labels, seconds, tiou)
    return dict(metrics, breakdown={k:{name:v for (g,name),v in groups.items() if g==k}
                                    for k in {g for g,_ in groups}}, auxiliary=auxiliary)


def main():
    headers, labels, coverage = load(FOLDER)
    audio = headers[FILENAME]
    seconds = audio["seconds"]
    pilots = labels[FILENAME]
    targets = [row for row in pilots if row.kind in TARGETS]
    npz = Path("cache") / FOLDER / (FILENAME + ".npz")
    rows = np.load(npz, allow_pickle=False)["rows"]
    scores = hand_score(rows)
    report = dict(file=FILENAME, audio=audio, target_rows=len(targets), candidates=len(rows),
                  label_types=dict(Counter(row.kind for row in pilots)),
                  target_note_counts=dict(Counter(row.note for row in targets)),
                  label_span_sec=[min(a.start for a in targets),max(a.end for a in targets)],
                  issues=[a for a in coverage["issues"] if a.get("file")==FILENAME],
                  figures_are_raven_relative=True,
                  band_control_explanation="Candidate mean ridge-bin center inside Raven frequency extent. This is a diagnostic, not source attribution and not used for primary time scoring.")
    report["ceilings"] = {
        label:{str(t):outcome(subset,pilots,seconds,t) for t in (.3,.5)} for label,subset in
        (("short", rows[rows[:,12]==0]),("long", rows[rows[:,12]==1]),("both",rows))
    }
    report["diagnostic"] = {}
    for label, subset in (("raw",rows),("threshold13",rows[dedup(rows,scores,13,.4)]),
                          ("threshold17",rows[dedup(rows,scores,17,.4)])):
        report["diagnostic"][label] = [paired_audit(targets,subset,t,shift,seconds)
                                        for t in (.3,.5) for shift in (0,1.77,19.13,-37.89,211.71,701.33)]
    path = Path("legacy")/FOLDER/(Path(FILENAME).stem+".csv")
    report["legacy_wider_band"] = {}
    if path.exists():
        with path.open() as stream:
            table = list(csv.DictReader(stream))
        for profile in ("balanced","high_recall"):
            for combiner in ("legacy","corrected"):
                xy = np.asarray([(float(r["start_s"]),float(r["end_s"])) for r in table
                                 if r["profile"]==profile and r["combiner"]==combiner]).reshape(-1,2)
                report["legacy_wider_band"][profile+"/"+combiner] = {str(t):outcome(xy,pilots,seconds,t) for t in (.3,.5)}
    Path("pilot_audit.json").write_text(json.dumps(report,indent=2)+"\n")
    for label,result in report["diagnostic"].items():
        print(label, [(r["shift_s"],r["time"],r["time_plus_center_in_raven_band"]) for r in result[:6]])


if __name__ == "__main__":
    main()
