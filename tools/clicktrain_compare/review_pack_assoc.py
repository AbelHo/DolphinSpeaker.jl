#!/usr/bin/env python3
"""Association listening set (spec 14.2): review/*.txt, review/HOWTO_assoc.md and data/assoc_judge_key.csv.

    python3 -I review_pack_assoc.py

Reads data/assoc_windows.csv (lead1) and train_clicks.csv. Writes Audacity label TXT on the audio time base, for the
user's annotator with Stack import:
  00_assoc_windows__audacity.txt  one range per window, "[W] A01 overlap, <t0>-<t1> s: about N clicks" (blind)
  01_detections__audacity.txt     optional: every detection in the windows as a point "[det]"
  41_R1 ... 45_R5__audacity.txt   phase B: each run's train clicks with start <= t < end. The run behind R1-R5 is
                                  shuffled per window (numpy default_rng(seed), one permutation per window in rank
                                  order); its trains are lettered A, B, C ... by first click in the window. Line text
                                  "[A R1] R1 A": tag "A R1" (tags A, B, C, D, E+, Fk, then G, H ...: the first six get
                                  distinct hashed colours in the tool), label "R1 A".
  HOWTO_assoc.md                  the user's steps (phase A blind marking, phase B judging)
  data/assoc_judge_key.csv        window, rank, start, end, R, run: the key; the user opens it only after scoring
Every TXT is re-read after writing: three tab-separated fields, numbers with start <= end, a non-empty label.
"""
import os, string, sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import data_path, load_config, out_dir, paths, read_detection_times  # noqa: E402

DEFAULTS = {"seed": 0, "windows_file": "assoc_windows.csv"}
RUNS = ["A", "C", "D", "E", "light"]
TAG_NAMES = ["A", "B", "C", "D", "E+", "Fk"]  # then G, H, ... (spec 14.2)

HOWTO = """# Association listening set: how to label

The question: which annotation puts each click into the right train, above all where two trains overlap.
There are {n} short windows (0.05-1 s, about 50 clicks each), ranked. Work from A01 down and stop whenever you like;
only the windows you mark are scored.

Recording: `{audio}`
Tool: `/home/spin/Documents/GitHub/util_many/audio_annotatorv2.html`

## Files

| File | Content |
|---|---|
| `00_assoc_windows__audacity.txt` | the windows: `[W] A01 overlap, <t0>-<t1> s: about N clicks` |
| `01_detections__audacity.txt` | optional: every detection in the windows as a point `[det]` (where the detector fired; not every detection is a click) |
| `41_R1__audacity.txt` ... `45_R5__audacity.txt` | phase B only: five annotations under neutral names; which one is R1 changes from window to window |
| `../data/assoc_judge_key.csv` | which annotation is behind R1-R5 in each window. **Do not open it** until the scores are out |

## Setup (once)

1. Open the combined WAV. Show the spectrograms of ch5 (and ch3) and the waveform of ch5; high-pass 5,000 Hz;
   FFT 256 (128 for the shortest windows); 0-96 kHz.
2. In the Tags panel, give tags **a, b, c, d, e, f, g, h and u** clearly different colours. The tool's automatic
   colours for single letters are nearly identical.

## Phase A: mark the clicks yourself (blind)

1. Import only `00` (and, if you like, `01`) with **Stack**. **Do not import 41-45 or open the key** before you have
   finished phase A for this session.
2. Jump to A01. Zoom in until single clicks are separate, and listen at slow playback (0.05-0.1x).
3. Set **Mode = Point**. **Hold a letter and click each click of one train**: `a` for the first train, `b` for the
   second, and so on. Letters are per window: `a` in A01 has nothing to do with `a` in A02. Keep Caps Lock off (tags
   are case-sensitive) and do not hold Shift (Shift+click removes nearby marks); Ctrl+Z undoes.
   - Hold `u` for a click whose train you cannot tell.
   - Leave echoes and noise unmarked.
4. **Mark every click** you can see or hear in a window you review. A window with any a-h or u point counts as
   reviewed; a window without any is not scored.

## Phase B: judge the annotations (after phase A)

1. Import 41-45 with **Stack**. Each file shows one annotation's train clicks per window. Tag `A R1` = train A of
   R1; trains are lettered by their first click in the window.
2. Set **Mode = Time range**. For each window you reviewed, type the judgement in the **Label** box, then **hold
   `j` and drag one range over the window** (or edit the range's label afterwards in the table). For example
   `best R3 R5; R1 merge; R2 split; R4 swap`. Error words:
   - `merge`: joins two of your trains;
   - `split`: cuts one of your trains;
   - `swap`: clicks in the wrong train;
   - `miss`: misses clicks;
   - `extra`: adds an echo or noise as a click;
   - `arrival`: takes another arrival of the same click.

## Export

Export **JSON and Audacity TXT** to `review/user_assoc_<YYYYMMDD>.json` and `review/user_assoc_<YYYYMMDD>.txt`.
"""


def settings():
    c = dict(DEFAULTS)
    c.update(load_config().get("review_pack_assoc", {}))
    return c


def letter(k):
    return string.ascii_uppercase[k] if k < 26 else f"T{k + 1}"


def tag(k):
    return TAG_NAMES[k] if k < len(TAG_NAMES) else letter(k)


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
    c = settings()
    d, rv = out_dir("data"), out_dir("review")
    wp = os.path.join(d, c["windows_file"])
    if not os.path.exists(wp):
        print(f"no {wp}: association pack skipped")
        return
    w = pd.read_csv(wp).sort_values("rank").reset_index(drop=True)
    ws = w.sort_values("start")
    if (ws["start"].to_numpy()[1:] < ws["end"].to_numpy()[:-1]).any():
        sys.exit("assoc windows overlap")
    w["window"] = [f"A{r:02d}" for r in w["rank"]]
    tdet = read_detection_times()
    tc = pd.read_csv(os.path.join(d, "train_clicks.csv"))

    write_txt(os.path.join(rv, "00_assoc_windows__audacity.txt"),
              [(a, b, f"[W] {wid} {cat}, {a:.3f}-{b:.3f} s: about {n} clicks")
               for a, b, wid, cat, n in zip(w["start"], w["end"], w["window"], w["category"], w["n_consensus"])])

    det = []
    for a, b in zip(w["start"], w["end"]):
        det += [(t, t, "[det]") for t in tdet[(tdet >= a) & (tdet < b)]]
    write_txt(os.path.join(rv, "01_detections__audacity.txt"), sorted(det))

    rng = np.random.default_rng(c["seed"])
    rows = {k: [] for k in range(1, 6)}
    key = []
    for win in w.itertuples():
        perm = rng.permutation(len(RUNS))
        for k in range(1, 6):
            run = RUNS[perm[k - 1]]
            key.append(dict(window=win.window, rank=win.rank, start=win.start, end=win.end, R=f"R{k}", run=run))
            g = tc[(tc["run"] == run) & (tc["t"] >= win.start) & (tc["t"] < win.end)].sort_values("t")
            order = list(dict.fromkeys(g["train"]))  # trains by first click in the window
            lab = {tr: i for i, tr in enumerate(order)}
            rows[k] += [(t, t, f"[{tag(lab[tr])} R{k}] R{k} {letter(lab[tr])}") for t, tr in zip(g["t"], g["train"])]
    for k in range(1, 6):
        write_txt(os.path.join(rv, f"4{k}_R{k}__audacity.txt"), sorted(rows[k]))
    pd.DataFrame(key).to_csv(os.path.join(d, "assoc_judge_key.csv"), index=False)
    print(f"  assoc_judge_key.csv: {len(key)} rows ({len(w)} windows x 5)")

    with open(os.path.join(rv, "HOWTO_assoc.md"), "w") as f:
        f.write(HOWTO.format(n=len(w), audio=data_path(paths()["audio"])))
    print(f"association pack -> {rv}")


if __name__ == "__main__":
    main()
