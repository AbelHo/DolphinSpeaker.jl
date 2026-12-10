---
name: clicktrain-annotation
description: Label dolphin (odontocete) echolocation click trains in an impulse-detection file with a scripted, reproducible method. It groups detected clicks into trains, tags echoes, multipath arrivals, noise and weak chains, and writes Audacity label files, listening lists and notes. This is the "light" method, which put the most clicks into the right train in a five-annotator comparison checked against a human listener, packaged so that a small model can run it. Use this skill whenever someone wants click trains found, labelled, separated, counted or redone from detected clicks or a click feature table (e.g. combined_impulse__audacity.txt with its __features.csv), wants the overlapping trains of two animals told apart, asks which detections are echoes, or wants the light run reproduced on another recording, even if they never say "click train" ("group these impulses", "which clicks belong together", "clean up the impulse detections").
---

# Click-train annotation (the "light" method)

This skill turns a table of detected impulses into click trains. Deterministic scripts do the work: a port of the
algorithm the "light" agent wrote, which reproduces that agent's labels byte for byte. Your job is to set the scripts
up, run them, check the outputs and report. Do not write a tracker of your own, change the constants in the scripts
or edit labels by hand: the method's quality comes from constants that were calibrated together, and the exact
reproduction is how anyone can trust and compare the result.

Below, `SKILL` means this skill's folder (the base directory shown when the skill loads; it holds `scripts/`) and
`OUT` the output folder for this job.

## What you need

| Item | Notes |
|---|---|
| Click feature table (CSV) | one row per detection, from `extract_click_features` (DolphinSpeaker.jl `src/click_features.jl`). If there is none, read `references/feature_table.md`: it must be made first |
| Detection label file | the Audacity label file (`start<TAB>end<TAB>label`) the feature table was made from |
| Output folder `OUT` | a new or empty folder; everything is written there, nothing next to the inputs |
| Python 3 with numpy, pandas, numba | check: `python3 -c "import numpy, pandas, numba; print('ok')"` |
| The audio | not used by the method; only for a person who wants to listen to the review lists |

## Step 1. Settle four decisions with the requester

In the comparison, these conventions changed the results more than anything else (`references/findings.md`,
section 5). If you can talk to the requester, ask all four in one message. If you cannot (a batch run, or they said
"just do it"), use the defaults and list them in your report.

| # | Question | Default | If they answer otherwise |
|---|---|---|---|
| 1 | When one click arrives several times (direct path, reflections), which detection is "the click"? | the first consistently detected arrival | "the loudest": the scripts cannot do that. Keep the default, say so, and point to `review/06_louder_later_arrivals` |
| 2 | Do burst pulses (trains with intervals under 5 ms) count as click trains? | yes | set `"bursts_are_trains": false`: step 4 then also makes a reading with those trains as `false burst` |
| 3 | Minimum clicks per train | 5 | set `min_train_clicks` |
| 4 | A second regular sequence 0.3-1.5 ms behind a train, at a locked lag: echo, or a second animal? | `"both"`: echo in the main labels, plus a reading with them as trains | `"echo"` (main labels only) or `"train"` (the reading is their labels) |

Decision 4 matters most where two animals overlap: with copies as trains, the light labels matched the listener's
clicks 0.73 instead of 0.61, but the listener doubted two of the three cases. That is why the default delivers both.

## Step 2. Write the config

```bash
mkdir -p OUT
cp SKILL/assets/config.example.json OUT/config.json
```

Edit `OUT/config.json`:

| Field | What to put | D3 device value |
|---|---|---|
| `features_csv`, `labels_txt` | absolute paths of the two input files | |
| `out_dir` | `"."` (the folder the config is in) | `"."` |
| `sample_rate_hz` | the recording's sample rate | 192000 |
| `ref_channel` | the channel the feature table used as reference (the detection channel) | 5 |
| `tdoa_channels` | the two other hydrophones | [3, 4] |
| `max_tdoa_samples` | largest hydrophone spacing / about 1,540 m/s × sample rate | 22.4 |
| `equilateral_array` | true for an equilateral triangle with the reference at a corner, else false | true |
| `min_train_clicks` | decision 3 | 5 |
| `decisions` | `arrival` (decision 1), `bursts_are_trains` (decision 2), `close_copies`: `"echo"`, `"train"` or `"both"` (decision 4) | first, true, both |

Leave `accept_timing_threshold` at 3.0 unless step 5 says otherwise. For D3 recordings only the two paths change.

## Step 3. Check the inputs

```bash
python3 SKILL/scripts/profile_input.py --config OUT/config.json
```

- `INPUT OK`, followed by facts and perhaps `WARNING` lines: continue, and keep the warnings for your report.
- `INPUT FAIL: <reason>`: stop, and report the reason and the fix it names. Usual causes: the feature table was made
  from another label file, the channel numbers in the config are wrong, or the label file is unsorted or has
  spectral-selection lines.

## Step 4. Run the pipeline

```bash
bash SKILL/scripts/run_pipeline.sh OUT/config.json
```

- It takes about 2-3 minutes per 135,000 detections on a desktop, most of it in the first step. That is longer than
  many shell tools allow by default (Claude Code's Bash tool: 2 minutes), so give the call a 10-minute timeout
  (600000 ms), or run it in the background and wait for it to end. If a call times out, check
  `OUT/work/pipeline.log` before doing anything: the run may still be going. Never start a second copy on the same
  `OUT` while one is running.
- Success: `VALIDATION OK: ...` and, at the end, `PIPELINE OK`.
- Failure: `PIPELINE FAILED at step '<step>'`. Read the last 30 lines of `OUT/work/pipeline.log` and report the step
  and the error. Do not edit the scripts to get past it.

## Step 5. Null test: only for a new kind of recording

Do this when the device, site or species differs from recordings this method has been run on before (it was built on
the D3 device in a pool), or when the requester asks. Skip it for more recordings of the same setup.

```bash
python3 SKILL/scripts/null_test.py --config OUT/config.json
```

It takes about as long as step 4 and prints `RECOMMENDED accept_timing_threshold = X`. If X differs from the config,
set it there and rerun from stage 3: `bash SKILL/scripts/run_pipeline.sh OUT/config.json --from stage3`. If X is 5 or
more, tell the requester that chance chains are strong on this recording and that the timing-only trains
(`review/02_low_evidence_trains`) need a person to check them.

## Step 6. Alternative readings (decisions 2 and 4)

Step 4 already made them from the config's `decisions`: `close_copies` `"train"` or `"both"` gives
`OUT/reading_copies_as_trains/`, and `bursts_are_trains: false` gives a reading with burst trains as `false burst`
(both changes in one folder if both apply). Each reading folder holds both label files and a README, and was
validated. The main labels in `OUT` are never changed.

If the requester changes a decision afterwards, edit `decisions` in the config and rerun the last steps only:
`bash SKILL/scripts/run_pipeline.sh OUT/config.json --from readings`.

## Step 7. Check before you report

- Every run printed `VALIDATION OK`.
- `OUT/notes.md` exists, and its decisions table says what the requester chose.
- Sanity of the counts (`OUT/notes.md`, "Result"): in the pool recording 44 % of detections are train clicks. No
  trains at all, or nearly every detection in a train, means the config is wrong (channels, sample rate): recheck step
  2 and rerun.
- On the D3 recording `Two-way_2males_06_10_2025/New_device_short` (135,200 detections) the result must be 1,204
  trains and 59,774 train clicks. These are the original light labels; any other count there means something changed.
- Read `OUT/review/summary.md` for the review counts. Do not change labels because of them: they are for a person to
  listen to (`references/review_guide.md`).

## Step 8. Report

Reply in this shape, with the numbers from `notes.md` and `review/summary.md`:

```
Click trains for <recording>: done, validation OK.
- Labels: OUT/impulses_relabeled__audacity.txt (one line per detection), OUT/clicktrains__audacity.txt (one per train)
- <N> trains, <K> detections in trains (<p> %); false: echo <n>, noise <n>, multipath <n>, weak <n>, tonal <n>
- Decisions: arrival <...>; bursts <...>; minimum <...> clicks; close copies <...> (defaults used: <which>, if any)
- Other readings: OUT/reading_<name>/ (<N> trains), or none
- Least certain (listening lists in OUT/review/): <counts from review/summary.md, one short line each>
- Input warnings: <WARNING lines from step 3>, or none
- Details and how to redo: OUT/notes.md
```

## If the requester asks how it works or how good it is

- How the method works, its parameters, and what each `false` tag means: `references/method.md`.
- How it did against four other annotators and a human listener, and where it fails: `references/findings.md`.
- What the review lists are and how to listen to them: `references/review_guide.md`.
- Inputs, and how to make a feature table for a new recording: `references/feature_table.md`.

## Why these rules

- **Run only the scripts.** A smaller rewrite loses the parts that make the method good: global chain search with
  missed clicks, echo-family resolution, and acceptance calibrated against chance. If a step fails, stop and report
  it; an improvised fix produces labels nobody can compare.
- **Never edit the label files by hand.** The outputs must stay one line per detection with times copied unchanged
  from the label file; `validate.py` checks this. Readings are made by `make_reading.py`, in their own folders.
- **Do not judge trains yourself from the numbers.** The listener test showed that the method's errors are in places
  a table cannot settle (echo or second animal, clicks hidden under louder ones). Give the requester the review lists
  instead.
