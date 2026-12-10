"""Score click-train labels against the truth of a synthetic scenario.

usage: python3 -I -B score_truth.py LABELS TRUTH [--json OUT.json] [--table OUT.csv]

LABELS  impulses_relabeled__audacity.txt (or a folder holding one, e.g. reading_*/): one tab-separated line
        `start  end  label` per detection, in the order of the detection label file; label `train_NNN` or
        `false` / `false <tag>`.
TRUTH   truth.csv, one row per detection in the same order, columns idx (1..n), t, kind (first / later / clutter /
        unmatched), src, train, click, order, lag_ms. A true train is (src, train), an emitted click (src, click).

Definitions (an emitted click is "detected" when it has at least one detection of kind first or later):
- every predicted train maps to the true train holding most of its first/later detections (ties: the smaller
  (src, train)); a predicted train with none maps to "none";
- right / wrong / missed: shares of detected clicks with a detection in a predicted train mapped to their own train /
  with detections in predicted trains but none mapped to their own / with no detection in any predicted train;
- arrival_first: among right clicks, the share whose detections in a predicted train mapped to their own train
  include the click's `first` detection;
- duplicates: clicks with 2+ detections in one predicted train (count);
- pair_precision / pair_recall / pair_f1: over pairs of detected clicks, "same predicted train" against "same true
  train", from contingency counts (sums of n choose 2). Each click counts once: in the predicted train it is right in
  (the earliest such detection), else in the train of its earliest labelled detection; a missed click is a singleton.
  precision is NaN when no pair shares a predicted train, recall NaN when no pair shares a true train;
  pair_f1 = 2 TP / (predicted pairs + true pairs), which is 0 when either side has pairs and none agree (e.g. all
  labels false) and NaN only when both sides have none;
- click_precision: share of train-labelled detections that are the `first` arrival of a click and sit in a predicted
  train mapped to the click's own train; any_arrival_precision: share that are first or later of any emitted click;
- false_trains: predicted trains mapped to "none"; copy_trains: predicted trains with more than half of their
  detections of kind `later`;
- fragmentation: mean number of predicted trains mapped to a true train, over true trains with a right click
  (copy trains mapped to the train count too; fragmentation_excl_copies leaves them out).
Shares are NaN when their denominator is 0.
"""
import argparse
import json
import math
import os
import re
import sys

import numpy as np
import pandas as pd

TRUTH_COLUMNS = ["idx", "t", "kind", "src", "train", "click", "order", "lag_ms"]
KINDS = {"first", "later", "clutter", "unmatched"}
_TRAIN_RE = re.compile(r"^(train_\d+)\b")


class ScoreError(ValueError):
    """Inputs that cannot be scored (length mismatch, missing columns, unknown labels)."""


def read_labels(path):
    """The label column of an Audacity label file (or of `impulses_relabeled__audacity.txt` in a folder)."""
    if os.path.isdir(path):
        path = os.path.join(path, "impulses_relabeled__audacity.txt")
    if not os.path.isfile(path):
        raise ScoreError(f"label file not found: {path}")
    with open(path) as f:
        lines = [ln.rstrip("\r\n") for ln in f]
    while lines and not lines[-1].strip():
        lines.pop()
    labels = []
    for i, ln in enumerate(lines, 1):
        parts = ln.split("\t")
        if len(parts) < 3:
            raise ScoreError(f"{path}: line {i} has {len(parts)} tab-separated fields, need `start end label`: {ln!r}")
        labels.append(parts[2].strip())
    return labels


def parse_label(lab):
    """`train_NNN...` -> 'train_NNN'; `false` / `false <tag>` -> None."""
    if lab == "false" or lab.startswith("false "):
        return None
    m = _TRAIN_RE.match(lab)
    if m is None:
        raise ScoreError(f"label {lab!r} is neither `train_NNN` nor `false` / `false <tag>`")
    return m.group(1)


def read_truth(path):
    if not os.path.isfile(path):
        raise ScoreError(f"truth file not found: {path}")
    return pd.read_csv(path)


def check_truth(truth):
    missing = [c for c in TRUTH_COLUMNS if c not in truth.columns]
    if missing:
        raise ScoreError(f"truth lacks column(s) {missing} (need {TRUTH_COLUMNS})")
    if len(truth) and not np.array_equal(truth["idx"].to_numpy(), np.arange(1, len(truth) + 1)):
        raise ScoreError("truth column idx must be 1..n in order (one row per detection)")
    bad = set(truth["kind"].astype(str)) - KINDS
    if bad:
        raise ScoreError(f"truth has unknown kind(s) {sorted(bad)} (allowed: {sorted(KINDS)})")


def _c2(n):
    n = np.asarray(n, dtype=np.int64)
    return int((n * (n - 1) // 2).sum())


def _share(a, b):
    return a / b if b else math.nan


def score(labels, truth):
    """Scores a list of labels (one per detection) against the truth DataFrame; returns a dict (see the module doc)."""
    check_truth(truth)
    labels = list(labels)
    if len(labels) != len(truth):
        raise ScoreError(f"labels have {len(labels)} lines but truth has {len(truth)} rows: not the same detections")
    pred = [parse_label(str(x)) for x in labels]
    kind = truth["kind"].astype(str).to_numpy()
    src = truth["src"].astype(int).to_numpy()
    ttrain = truth["train"].astype(int).to_numpy()
    click = truth["click"].astype(int).to_numpy()
    arrival = np.isin(kind, ["first", "later"])
    n = len(truth)

    # predicted train -> true train (src, train) or None
    members = {}
    for i, p in enumerate(pred):
        if p is not None:
            members.setdefault(p, []).append(i)
    pred_names = sorted(members)
    mapping = {}
    for p, idx in members.items():
        cnt = {}
        for i in idx:
            if arrival[i]:
                key = (int(src[i]), int(ttrain[i]))
                cnt[key] = cnt.get(key, 0) + 1
        mapping[p] = min(cnt, key=lambda k: (-cnt[k], k)) if cnt else None

    # detected emitted clicks and their detections (in detection order)
    clicks = {}
    for i in range(n):
        if arrival[i]:
            clicks.setdefault((int(src[i]), int(click[i])), []).append(i)
    status, rep, own_train = {}, {}, {}
    n_first_ok = 0
    duplicates = 0
    for ck, idx in clicks.items():
        own = (ck[0], int(ttrain[idx[0]]))
        own_train[ck] = own
        lab = [i for i in idx if pred[i] is not None]
        right_det = [i for i in lab if mapping[pred[i]] == own]
        if right_det:
            status[ck] = "right"; rep[ck] = pred[right_det[0]]
            n_first_ok += any(kind[i] == "first" for i in right_det)
        elif lab:
            status[ck] = "wrong"; rep[ck] = pred[lab[0]]
        else:
            status[ck] = "missed"; rep[ck] = None
        per_train = {}
        for i in lab:
            per_train[pred[i]] = per_train.get(pred[i], 0) + 1
        duplicates += any(v >= 2 for v in per_train.values())

    nclk = len(clicks)
    n_right = sum(s == "right" for s in status.values())
    n_wrong = sum(s == "wrong" for s in status.values())
    n_missed = sum(s == "missed" for s in status.values())

    # pair metrics from contingency counts; a missed click is its own singleton cluster
    pc, tc, cell = {}, {}, {}
    for ck in clicks:
        p = rep[ck] if rep[ck] is not None else ("__missed__", ck)
        t = own_train[ck]
        pc[p] = pc.get(p, 0) + 1
        tc[t] = tc.get(t, 0) + 1
        cell[(p, t)] = cell.get((p, t), 0) + 1
    tp, pred_pairs, true_pairs = _c2(list(cell.values())), _c2(list(pc.values())), _c2(list(tc.values()))
    pair_precision = _share(tp, pred_pairs)
    pair_recall = _share(tp, true_pairs)
    pair_f1 = _share(2 * tp, pred_pairs + true_pairs)

    # detection-level precision
    labelled = [i for i in range(n) if pred[i] is not None]
    ok_first = sum(1 for i in labelled if kind[i] == "first" and mapping[pred[i]] == (int(src[i]), int(ttrain[i])))
    ok_any = sum(1 for i in labelled if arrival[i])

    false_trains = sum(1 for p in pred_names if mapping[p] is None)
    copy = {p for p, idx in members.items() if sum(kind[i] == "later" for i in idx) > len(idx) / 2}

    # per true train
    true_trains = sorted(set(own_train.values()))
    rows = []
    for tt in true_trains:
        cks = [ck for ck in clicks if own_train[ck] == tt]
        rows.append(dict(src=tt[0], train=tt[1], n_clicks_detected=len(cks),
                         right=sum(status[c] == "right" for c in cks), wrong=sum(status[c] == "wrong" for c in cks),
                         missed=sum(status[c] == "missed" for c in cks),
                         n_pred_trains=sum(1 for p in pred_names if mapping[p] == tt),
                         n_pred_trains_excl_copies=sum(1 for p in pred_names if mapping[p] == tt and p not in copy)))
    table = pd.DataFrame(rows, columns=["src", "train", "n_clicks_detected", "right", "wrong", "missed", "n_pred_trains",
                                        "n_pred_trains_excl_copies"])
    with_right = table[table["right"] > 0]
    frag = float(with_right["n_pred_trains"].mean()) if len(with_right) else math.nan
    frag_nc = float(with_right["n_pred_trains_excl_copies"].mean()) if len(with_right) else math.nan

    return dict(
        right=_share(n_right, nclk), wrong=_share(n_wrong, nclk), missed=_share(n_missed, nclk),
        arrival_first=_share(n_first_ok, n_right), duplicates=duplicates,
        pair_precision=pair_precision, pair_recall=pair_recall, pair_f1=pair_f1,
        click_precision=_share(ok_first, len(labelled)), any_arrival_precision=_share(ok_any, len(labelled)),
        false_trains=false_trains, copy_trains=len(copy),
        fragmentation=frag, fragmentation_excl_copies=frag_nc,
        n_detections=n, n_labelled=len(labelled), n_clicks_detected=nclk, n_true_trains=len(true_trains),
        n_pred_trains=len(pred_names), n_right=n_right, n_wrong=n_wrong, n_missed=n_missed,
        mapping={p: (list(m) if m is not None else None) for p, m in mapping.items()},
        table=table,
    )


def score_files(labels_path, truth_path):
    return score(read_labels(labels_path), read_truth(truth_path))


def _fmt(x):
    return "nan" if isinstance(x, float) and math.isnan(x) else (f"{x:.3f}" if isinstance(x, float) else str(x))


def summary(res):
    k = lambda *names: "  ".join(f"{nm} {_fmt(res[nm])}" for nm in names)
    return "\n".join([
        k("n_detections", "n_labelled", "n_clicks_detected", "n_true_trains", "n_pred_trains"),
        k("right", "wrong", "missed", "arrival_first", "duplicates"),
        k("pair_precision", "pair_recall", "pair_f1"),
        k("click_precision", "any_arrival_precision"),
        k("false_trains", "copy_trains", "fragmentation", "fragmentation_excl_copies"),
    ])


def _jsonable(res):
    out = {}
    for key, v in res.items():
        if key == "table":
            continue
        if isinstance(v, float) and math.isnan(v):
            v = None
        elif isinstance(v, (np.integer,)):
            v = int(v)
        elif isinstance(v, (np.floating,)):
            v = None if math.isnan(v) else float(v)
        out[key] = v
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="Score click-train labels against synthetic truth.")
    ap.add_argument("labels", help="impulses_relabeled__audacity.txt, or a folder holding one")
    ap.add_argument("truth", help="truth.csv (one row per detection, same order)")
    ap.add_argument("--json", help="write the scores (without the table; NaN as null) to this JSON file")
    ap.add_argument("--table", help="write the per-true-train table to this CSV file")
    a = ap.parse_args(argv)
    try:
        res = score_files(a.labels, a.truth)
    except ScoreError as e:
        sys.exit(f"score_truth: {e}")
    print(summary(res))
    if a.json:
        with open(a.json, "w") as f:
            json.dump(_jsonable(res), f, indent=1)
    if a.table:
        res["table"].to_csv(a.table, index=False)
    return 0


if __name__ == "__main__":
    main()
