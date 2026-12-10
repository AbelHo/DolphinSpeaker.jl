#!/usr/bin/env python3
"""SUPERSEDED presence-window review pack (spec 6.3; replaced by review_pack_assoc.py, spec 14): writes
review/superseded_presence_windows/*.txt and HOWTO.md. Kept so the handed-out (never labelled) pack can be rebuilt.

    python3 -I review_pack.py

Audacity label TXT (start<TAB>end<TAB>label) on the audio time base, for the user's annotator with Stack import:
  00_windows_ranked__audacity.txt   one range per ranked window, "[W] <question>" (question text from lead1, final)
  10_consensus__audacity.txt        points: consensus events (votes >= 3) within each window +-1 s, "[cons] v3 T12"
                                    (votes, consensus train number; "-" when the event is in no consensus train)
  21_A ... 25_light__audacity.txt   points: each run's train clicks within each window +-1 s, "[A] t12"
  30_eszter__audacity.txt           optional: Eszter's _edited labels as ranges, "[Z] <label>"
Each file is checked after writing: every line has three tab-separated fields, two numbers with start <= end.
Reads data/windows_ranked.csv, events.csv, train_clicks.csv (compare_core.py) and the detection file.
"""
import os, re, sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import data_path, load_config, ordered_runs, out_dir, paths, read_detection_times  # noqa: E402

PAD_S = 1.0
RUN_FILES = {"A": "21_A", "C": "22_C", "D": "23_D", "E": "24_E", "light": "25_light"}

HOWTO = """# Listening set: how to label the windows

This folder holds the ranked listening windows of the click-train comparison and the labels of the five runs around
them. Labelling the windows from the top, for about an hour, gives the ground truth the runs are scored on
(spec section 6.4). Stop whenever you like: only the windows you labelled are scored.

Recording: `{audio}`
(192 kHz, 5 channels; hydrophones are ch3-5, the detector ran on ch5.)
Tool: `/home/spin/Documents/GitHub/util_many/audio_annotatorv2.html`

## Files

| File | Content |
|---|---|
| `00_windows_ranked__audacity.txt` | {n_windows} windows, one range each, `[W] W01 <category>, <time>: <question>` |
| `10_consensus__audacity.txt` | consensus clicks (3 or more of 5 runs) within each window +-1 s: `[cons] v3 T12` = 3 votes, consensus train 12 (`-` = in no consensus train) |
| `21_A` ... `25_light__audacity.txt` | each run's train clicks within each window +-1 s: `[A] t12` = run A, its train 12 |
| `30_eszter__audacity.txt` | optional: Eszter's labels (coarse; heard on the mixdown against video). They may anchor your judgement: import them only after you have labelled a window, if at all |

Categories: **burst_vs_echo** (runs disagree whether fast detections are burst pulses or echoes), **weak_train** (a
train only some runs found), **split_merge** (runs agree on the clicks but not on where trains start and end),
**two_animals** (overlapping trains joined by some runs, kept apart by others), **control_clean** /
**control_noise** (no dispute: one clean train, one stretch everyone calls false).

## Steps

1. Open the combined WAV. Show spectrograms of ch5 and ch3 and the waveform of ch5; high-pass 5,000 Hz; FFT 256 or
   512; 0-96 kHz. Listen at 0.05-0.1x speed.
2. Import `00_windows_ranked__audacity.txt` with **Stack**; the bracketed prefix becomes a coloured tag. Jump to W01,
   W02, ... in order (type `W01` in the annotation table filter); stop whenever you like. For an independent ground
   truth, label the windows **before** you look at the runs: import `10_consensus`, `21_A` ... `25_light` (one Stack
   row per file) and `30_eszter` only after you have labelled the windows of this session. They show what each run
   decided, which anchors judgement, and they hold about 140,000 points.
3. In each window, draw a **time range over every click train or burst** you can make out (overlapping ranges for
   simultaneous trains). Tag it `t` and label it `<number> <type>`, with type `e` (regular clicks), `z` (buzz,
   accelerating to fast clicks) or `b` (burst pulse), plus the animal if you know it. A window with no train gets one
   range tagged `n`. Add `?` to any label you are unsure of. **Every window you reviewed must have at least one
   range**; windows without any of your ranges count as not reviewed.
4. Export JSON and Audacity TXT to `review/user_labels_<date>.json` and `review/user_labels_<date>.txt`
   (date as YYYYMMDD). Scoring reads only your ranges tagged `t` and `n`; imported rows in the export are ignored.

Window questions are written from the runs' disagreement only; Eszter's labels played no part in choosing or
ranking the windows.
"""


def train_no(name):
    m = re.search(r"(\d+)$", str(name))
    return int(m.group(1)) if m else name


def in_windows(t, spans):
    keep = np.zeros(len(t), bool)
    for a, b in spans:
        keep |= (t >= a) & (t <= b)
    return keep


def write_txt(path, rows):
    with open(path, "w") as f:
        for a, b, lab in rows:
            f.write(f"{a:.6f}\t{b:.6f}\t{lab}\n")
    with open(path) as f:  # check: parses as Audacity label TXT
        for k, line in enumerate(f, 1):
            p = line.rstrip("\n").split("\t")
            if len(p) != 3 or float(p[0]) > float(p[1]) or not p[2]:
                sys.exit(f"{path}:{k}: not a valid Audacity label line: {line!r}")
    print(f"  {os.path.basename(path)}: {len(rows)} labels")


def main():
    cfg = dict(pad_s=PAD_S)
    cfg.update(load_config().get("review_pack", {}))
    d = out_dir("data")
    rv = out_dir("review", "superseded_presence_windows")  # superseded by review_pack_assoc.py (spec 14)
    w = pd.read_csv(os.path.join(d, "windows_ranked.csv")).sort_values("rank")
    spans = [(a - cfg["pad_s"], b + cfg["pad_s"]) for a, b in zip(w["start"], w["end"])]
    tdet = read_detection_times()

    write_txt(os.path.join(rv, "00_windows_ranked__audacity.txt"),
              [(a, b, f"[W] {q}") for a, b, q in zip(w["start"], w["end"], w["question"])])

    ev = pd.read_csv(os.path.join(d, "events.csv"), keep_default_na=False)
    ev = ev[ev["votes"] >= 3]
    t = tdet[ev["rep_idx"].to_numpy(int) - 1]  # idx is 1-based
    keep = in_windows(t, spans)
    ct = ev["consensus_train"].astype(str).to_numpy()
    rows = sorted((ti, ti, f"[cons] v{v} {'T%d' % train_no(c) if c else '-'}")
                  for ti, v, c in zip(t[keep], ev["votes"].to_numpy()[keep], ct[keep]))
    write_txt(os.path.join(rv, "10_consensus__audacity.txt"), rows)

    tc = pd.read_csv(os.path.join(d, "train_clicks.csv"))
    for run in ordered_runs(tc["run"]):
        g = tc[tc["run"] == run]
        keep = in_windows(g["t"].to_numpy(), spans)
        rows = sorted((ti, ti, f"[{run}] t{train_no(tr)}") for ti, tr in zip(g["t"][keep], g["train"][keep]))
        write_txt(os.path.join(rv, f"{RUN_FILES.get(run, run)}__audacity.txt"), rows)

    with open(data_path(paths()["eszter"])) as f:
        z = [l.rstrip("\n").split("\t") for l in f]
    write_txt(os.path.join(rv, "30_eszter__audacity.txt"),
              [(float(p[0]), float(p[1]), f"[Z] {p[2].strip()}") for p in z if p and p[0] != "\\" and len(p) >= 3])

    with open(os.path.join(rv, "HOWTO.md"), "w") as f:
        f.write(HOWTO.format(audio=data_path(paths()["audio"]), n_windows=len(w)))
    print(f"review pack -> {rv}")


if __name__ == "__main__":
    main()
