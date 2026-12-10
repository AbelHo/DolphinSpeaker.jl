---
name: clicktrain-annotation
description: Label echolocation click trains in a table of detected impulses from any hydrophone or microphone array of 2 or more sensors (dolphins, porpoises and other odontocetes; bats), with a scripted, reproducible method. It groups detected clicks into trains by direction (TDOA), level, spectrum and timing, tags echoes, multipath arrivals, noise and weak chains, and writes Audacity label files, listening lists and notes. Use this skill whenever someone wants click trains found, labelled, separated, counted or redone from detected clicks or a click feature table (an Audacity label file of impulses with its __features.csv from extract_click_features), wants the overlapping trains of two animals told apart, asks which detections are echoes, or wants the "light" run reproduced on another recording, even if they never say "click train" ("group these impulses", "which clicks belong together", "clean up the impulse detections").
---

# Click-train annotation

This skill turns a table of detected impulses into click trains. Deterministic scripts do the work: the "light"
method, which put the most clicks into the right train in a five-annotator comparison checked against a human
listener, generalised to any array of 2 or more sensors. Your job is to describe the scenario in one parameter file,
run the scripts, check the outputs and report.

Do not write a tracker of your own, change the scripts or edit labels by hand. The method's quality comes from
constants that were set together, and a scripted run is how anyone can trust and compare the result. What changes
between recordings is the parameter file, and most of it is facts you look up, not numbers you tune.

Below, `SKILL` means this skill's folder (the base directory shown when the skill loads; it holds `scripts/`) and
`OUT` the output folder for this job.

## What you need

| Item | Notes |
|---|---|
| Click feature table (CSV, or `.csv.gz`) | one row per detection, from `extract_click_features` (DolphinSpeaker.jl `src/click_features.jl`). If there is none, stop and read `references/feature_table.md`: it must be made first, from the audio |
| Detection label file | the Audacity label file (`start<TAB>end<TAB>label`) the feature table was made from |
| The array and the scenario | sensor positions, sample rate, sound speed, species, site (step 2) |
| Output folder `OUT` | a new or empty folder; everything is written there, nothing next to the inputs |
| Python 3.11+ with numpy, pandas, numba | check: `python3 -c "import tomllib, numpy, pandas, numba; print('ok')"` |
| The audio | not used by the method; only for a person who wants to listen to the review lists |

## Step 1. Settle four decisions with the requester

In the comparison, these conventions changed the results more than anything else (`references/findings.md`,
section 5). If you can talk to the requester, ask all four in one message. If you cannot (a batch run, or they said
"just do it"), use the defaults and list them in your report.

| # | Question | Default | If they answer otherwise |
|---|---|---|---|
| 1 | When one click arrives several times (direct path, reflections), which detection is "the click"? | the first consistently detected arrival | "the loudest": the scripts cannot do that. Keep the default, say so, and point to `review/06_louder_later_arrivals` |
| 2 | Do burst pulses (trains with intervals under 5 ms) count as click trains? | yes | `decisions.bursts_are_trains = false`: the pipeline then also makes a reading with those trains as `false burst` |
| 3 | Minimum clicks per train | 5 | `species.min_train_clicks` |
| 4 | A second regular sequence 0.3-1.5 ms behind a train, at a locked lag: echo, or a second animal? | `"both"`: echo in the main labels, plus a reading with them as trains | `decisions.close_copies = "echo"` (main labels only) or `"train"` (the reading is their labels) |

Decision 4 matters most where two animals overlap: on the D3 recording, with copies as trains, the labels matched
the listener's clicks 0.73 instead of 0.61, but the listener doubted two of the three cases. That is why the default
delivers both.

## Step 2. Choose a preset and fill in the scenario facts

```bash
mkdir -p OUT
cp SKILL/assets/params.example.toml OUT/params.toml
```

**Choose the preset** (the `preset =` line):

| Preset | Use it for |
|---|---|
| `d3_dolphin_pool` | the D3 device only (3 hydrophones in an equilateral 0.18 m triangle, feature-table channels 3, 4, 5, reference 5, 192 kHz). It holds every array value and light's hand-tuned cues: set only `[inputs]` and the decisions. The result is light's method exactly |
| `odontocete_open_water` | dolphins, porpoises and other toothed whales in open water, any array of 2+ hydrophones |
| `generic` | anything else: other species, bats in air, tanks and pools with other devices |

With `generic` and `odontocete_open_water` the cue statistics are fitted to the recording and the acceptance
threshold comes from a null test (step 4): you supply facts, not tuning.

**Fill in the facts.** Every value marked REQUIRED must be set, or the check stops with a message naming it. Where
each fact comes from:

| Fact | Key | Where to get it |
|---|---|---|
| input files | `inputs.features_csv`, `inputs.labels_txt` | the requester; paths relative to `OUT/params.toml` or absolute |
| sample rate | `array.sample_rate_hz` | the recording's file header, or the requester; it is the rate the feature table was made at |
| sound speed | `array.sound_speed_m_s` | the requester (a CTD or temperature); otherwise seawater about 1500-1540, fresh water about 1480, air 343 at 20 °C. Say which value you assumed |
| reference channel | `array.ref_channel` | the `ref_channel` given to extract_click_features: the channel whose `pp_db_ch<c>` column has no `tdoa_ch<c>_smp` column next to it |
| sensors | `[[array.sensors]]`: `channel`, `position_m` | the array's drawing or the requester; one block per sensor, positions in metres in any frame (only distances matter). Channel numbers are those of the feature table's `pp_db_ch<c>` columns |
| lag search | `features.max_tdoa_ms` | the `max_tdoa_s` used for extract_click_features, in ms (default 0.15 ms); if unknown, ask |
| click intervals | `species.click_interval_ms` | the species: dolphins echolocate at about 1-250 ms (the default); porpoises and bats differ, so check |
| echo delays | `environment.echo_delay_ms` | the site: open water about 2 × depth / sound speed for the surface echo; a pool up to the longest wall path (about 30 ms) |
| minimum train size | `species.min_train_clicks` | decision 3 |
| decisions | `[decisions]` | step 1 |

Leave every other key at its preset value. `references/parameters.md` explains every key, if the requester asks or
a fact does not fit. Then check the file:

```bash
python3 SKILL/scripts/params.py OUT/params.toml
```

`PARAMS OK` means the file is complete and every value has the right type. `PARAMS FAIL` names each problem: fix
them and check again. Never invent array facts the requester did not give: if positions or channels are unknown,
ask, or stop and report what is missing.

## Step 3. Check the inputs

```bash
python3 SKILL/scripts/profile_input.py --params OUT/params.toml
```

- `INPUT OK`, followed by facts and perhaps `WARNING` lines: continue, and keep the warnings for your report.
- A warning that the physical TDOA limit and the observed TDOAs disagree means a wrong position, channel number,
  sample rate or sound speed. Recheck step 2 before running; the warning suggests what to look at.
- `INPUT FAIL: <reason>`: stop, and report the reason and the fix it names. Usual causes: the feature table was made
  from another label file, a channel in the parameter file has no column in the table, or the label file is
  unsorted or has spectral-selection lines.

## Step 4. Calibration and the null test

With the `generic` and `odontocete_open_water` presets the pipeline (step 5) runs two extra steps on its own:

- **calibrate**: fits the cue statistics (how steady direction, level and spectrum are inside a train against
  chance) to this recording, on pairs it picks by timing alone or by direction alone. Read
  `OUT/work/calibration.md` after the run. A cue listed under *Fallbacks* had too few anchors and kept the preset
  value, which is normal for a recording under a minute. A value under *Clipped* hit its bounds: say so in the report.
  If every cue fell back, the recording is too short or too sparse to calibrate. The trains are then labelled with
  the preset's values, as on the pool recording they were built on.
- **nulltest**: shifts every detection time at random, reruns the tracker, and sets the timing threshold that
  accepts a train without direction support.

**Your one calibration choice: the timing spreads** (`calibration.fit_timing_spread`, off by default). The
calibration always measures how regular this recording's click intervals are, as a factor on the preset's timing
spreads, and reports it in `calibration.md`. Applying it is your decision, from the input data:

- **Turn it on** when the clicks are clearly less regular than the model: `calibration.md` shows a `TIMING HINT`
  (measured factor 1.5 or more), or the requester or the species says the intervals change fast (porpoise and bat
  buzzes, approach phases). Then the fit widens the spreads, so that real trains are not cut into pieces.
- **Keep it off** when the factor is below 1.5, and always when it is below 1 (clicks steadier than the model).
  Narrowing the spreads hurt on the recording the method was built on (factor 0.39): the null-test threshold rose
  from 3.0 to 5.5 and fewer clicks landed in the right train.
- To turn it on after a run: add `[calibration]` with `fit_timing_spread = true` to `OUT/params.toml` and run
  `bash SKILL/scripts/run_pipeline.sh OUT/params.toml --from calibrate`. Say in the report that you did, and why.

You do not run them separately. The calibration takes seconds; the null test takes about as long as the tracker
again (about 6 minutes per 135,000 detections). The notes (`OUT/notes.md`) say where the values came from.
If the null test recommends a threshold of 5 or more, chance chains are strong on this recording: tell the requester
that the timing-only trains (`review/02_low_evidence_trains`) need a person to check them. The D3 preset uses light's
values and skips both steps.

## Step 5. Run the pipeline

```bash
bash SKILL/scripts/run_pipeline.sh OUT/params.toml
```

- It takes about 2-3 minutes per 135,000 detections on a desktop, and about 9 with the null test (the generic and
  open-water presets). That is longer than many shell tools allow by default (Claude Code's Bash tool: 2 minutes):
  run it in the background and wait for it to end, or, for a small table, give the call a 10-minute timeout
  (600000 ms). If a call times out, check
  `OUT/work/pipeline.log` before doing anything: the run may still be going. Never start a second copy on the same
  `OUT` while one is running.
- Success: `VALIDATION OK: ...` and, at the end, `PIPELINE OK`.
- Failure: `PIPELINE FAILED at step '<step>'`. Read the last 30 lines of `OUT/work/pipeline.log` and report the step
  and the error. Do not edit the scripts to get past it.

## Step 6. Alternative readings (decisions 2 and 4)

Step 5 already made them from `[decisions]`: `close_copies` `"train"` or `"both"` gives
`OUT/reading_copies_as_trains/`, and `bursts_are_trains = false` gives a reading with burst trains as `false burst`
(both changes in one folder if both apply). Each reading folder holds both label files and a README, and was
validated. The main labels in `OUT` are never changed. If no close copies were found, the reading has nothing to
change; say so.

If the requester changes a decision afterwards, edit `[decisions]` and rerun the last steps only:
`bash SKILL/scripts/run_pipeline.sh OUT/params.toml --from readings`.

## Step 7. Check before you report

- Every run printed `VALIDATION OK` (`python3 SKILL/scripts/validate.py --params OUT/params.toml` repeats the check;
  `--dir OUT/reading_<name>` checks a reading).
- `OUT/notes.md` exists, and its decisions table says what the requester chose.
- Sanity of the counts (`OUT/notes.md`, "Result"). No trains at all means the parameter file is wrong (channels,
  positions, sample rate): recheck step 2 and rerun. The share of detections in trains depends on how many echoes
  and how much noise the detector picked up: 44 % on the D3 pool recording, full of echoes, but 78-97 % on clean
  recordings with few echoes. A high share is not a fault by itself; the input warnings of step 3 are the check.
- With the D3 preset on the recording the method was built on (`references/findings.md`, 135,200 detections) the
  result must be 1,204 trains and 59,774 train clicks: the original light labels. Any other count there means
  something changed.
- Read `OUT/review/summary.md` for the review counts. Do not change labels because of them: they are for a person to
  listen to (`references/review_guide.md`).

## Step 8. Report

Reply in this shape, with the numbers from `notes.md` and `review/summary.md`:

```
Click trains for <recording>: done, validation OK.
- Labels: OUT/impulses_relabeled__audacity.txt (one line per detection), OUT/clicktrains__audacity.txt (one per train)
- <N> trains, <K> detections in trains (<p> %); false: echo <n>, noise <n>, multipath <n>, weak <n>, tonal <n>
- Decisions: arrival <...>; bursts <...>; minimum <...> clicks; close copies <...> (defaults used: <which>, if any)
- Scenario: preset <...>; <N> sensors, reference ch<r>, <rate> Hz, sound speed <c> m/s (assumed: <which facts>)
- Cues and threshold: <from notes.md: calibrated / preset; null test X / fixed; any cue that fell back or was clipped>
- Other readings: OUT/reading_<name>/ (<N> trains), or none
- Least certain (listening lists in OUT/review/): <counts from review/summary.md, one short line each>
- Input warnings: <WARNING lines from step 3>, or none
- Details and how to redo: OUT/notes.md
```

## If the requester asks how it works or how good it is

- How the method works, and what each `false` tag means: `references/method.md`.
- Every parameter, what it means and when to change it: `references/parameters.md`.
- How it did against four other annotators and a human listener, on synthetic arrays, and where it fails:
  `references/findings.md`.
- What the review lists are and how to listen to them: `references/review_guide.md`.
- Inputs, and how to make a feature table for a new recording: `references/feature_table.md`.

## Why these rules

- **Run only the scripts.** A smaller rewrite loses the parts that make the method good: global chain search with
  missed clicks, echo-family resolution, and acceptance calibrated against chance. If a step fails, stop and report
  it; an improvised fix produces labels nobody can compare.
- **Facts, not tuning.** The parameter file describes the recording. The advanced keys are the method's structural
  constants; changing one to make a result look better makes the labels incomparable with every other run.
- **Never edit the label files by hand.** The outputs must stay one line per detection with times copied unchanged
  from the label file; `validate.py` checks this. Readings are made by the pipeline, in their own folders.
- **Do not judge trains yourself from the numbers.** The listener test showed that the method's errors are in places
  a table cannot settle (echo or second animal, clicks hidden under louder ones). Give the requester the review lists
  instead.
