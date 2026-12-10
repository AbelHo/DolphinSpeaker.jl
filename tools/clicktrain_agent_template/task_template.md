# Task: group detected impulses into dolphin click trains by hand

Your agent name: `{{AGENT}}`. Work folder (write everything here): `W = {{W}}`

## Inputs

- Feature table (one row per detected impulse, {{N_ROWS}} rows, {{N_COLS}} columns):
  `{{FEATURES}}`
- The detections, as an Audacity label file (`start<TAB>end<TAB>label`, same row order as the CSV; `idx` = line number):
  `{{LABELS}}`
{{AUDIO_INPUT}}- The CSV was made by `extract_click_features` in `{{REPO}}/src/click_features.jl` (its docstring defines every
  column). Do not modify that file or any other repository file.

## Recording facts

{{FACTS}}

## What to do

1. Decide the click trains yourself. A click train is a sequence of clicks from one animal whose ICI changes smoothly
   (echolocation trains typically 10–200 ms, terminal buzzes down to ~2 ms) and whose amplitude, spectrum
   (peak/centroid frequency, band powers) and direction (TDOA pair) drift slowly from click to click. Burst-pulse
   packets can be their own trains; record the type.
   `bout_id` splits the detections at gaps > 1 s ({{N_BOUTS}} bouts). Work bout by bout and cover every bout.
{{REVIEW_RULES}}
   Base-environment Python has numpy, pandas and matplotlib, but `scipy.signal` is broken there; Julia is available
   as `julia --project={{REPO}}`.
2. Give every detection exactly one primary status: either it belongs to a train (`train_NNN`) or it is `false`
   (not a click of any train: noise, echo/multipath arrival, isolated or unexplained transient). You may add one
   secondary tag after a space, e.g. `false echo`, `false noise`, `false isolated`, `train_012 uncertain`.
3. Number trains chronologically by first click (`train_001`, `train_002`, ...; use 4 digits if there are more
   than 999). A train needs at least 5 clicks; smaller groups are `false isolated` unless you note why.
4. Checkpoint as you go: after each bout, update `W/clicktrain_assignments.csv` (columns: `idx, t_start, status,
   train_id, tag, confidence (high/medium/low), note`) so a crash does not lose work, and keep per-bout notes in
   `W/notes.md`.
5. Keep `W/review_log.csv` (one row per bout: `bout_id, n_detections, how_reviewed, what_was_read, changed, note`),
   stating exactly what you looked at for that bout (e.g. "all 412 rows printed", "rows 1-300 + per-track summary",
   "summary table only"). Be exact: the parent checks it against your session transcript, and an overstated review
   is sent back.

## Outputs (in W)

- `clicktrains__audacity.txt`: one line per train, `start<TAB>end<TAB>label`, start = first click `t_start`,
  end = last click `t_start`, label like `train_007 n=85 ici_med=42.1ms type=echolocation` (types: echolocation,
  buzz, burst_pulse, mixed, unknown; `mixed` = a train that changes type, e.g. echolocation ending in a buzz).
- `impulses_relabeled__audacity.txt`: exactly {{N_ROWS}} lines in the input order. Copy columns 1–2 from the label
  file verbatim (same text, so the labels line up in Audacity), and set column 3 to the new label
  (`train_NNN[ tag]` or `false[ tag]`).
- `clicktrain_assignments.csv`, `notes.md` (method, per-bout decisions, uncertain stretches, summary counts: trains,
  clicks in trains, false detections by tag) and `review_log.csv` (above).
- Before reporting DONE, validate: the relabeled file has {{N_ROWS}} lines with columns 1–2 byte-identical to the
  label file; every `train_NNN` in it appears in `clicktrains__audacity.txt` with the right `n`; trains are numbered
  by start time.

## Data access (required)

{{DATA_RULES}}

## Independence (required)

{{INDEPENDENCE}}

## Error logging (required: this is a long task)

- Run every script that can fail through `W/tools/run_logged.sh {{AGENT}} "<operation>" <command> [args...]`.
  It appends a JSON record to `{{REPO}}/docs/error.log` on a non-zero exit and returns the original exit status.
- When you catch an error and continue (a fallback or retry), also record it:
  `python3 -I W/tools/log_error.py --worker {{AGENT}} --operation "..." --exception-type T --message "..." [--traceback-file F] [--context '{...}']`.
- Do not edit or delete existing entries in `docs/error.log`.
- If the data drive stops responding (Input/output error), stop, log it once the repository is reachable, and
  message the parent instead of moving your work elsewhere.

## Write-up (after the annotation)

### METHODS.md: how the annotation was made, written so someone else can reproduce it
- Overview of the workflow from inputs to the outputs, in order, with the reasoning for each stage.
- Environment: language/interpreter versions, packages, env vars (e.g. hash seeds), run times.
- Every script used for the final result: what it does, inputs and outputs, and the exact command lines in order.
  Mark exploratory or superseded scripts as such.
- Every rule, threshold and parameter value used, with its unit, where it is set, and why that value was chosen
  (which bouts it was tuned or checked on).
- How manual decisions are stored (decision files, edits, overrides) and how they are re-applied.
- How the bouts were reviewed (consistent with `review_log.csv`). Say honestly which parts were rule-driven and which
  were your own judgement.
- Who did the work: which model/agent did which bouts or steps, including any sub-agents you spawned.
- A **reproduction recipe**: commands that rebuild all outputs from the inputs into a fresh directory. Run it into
  `W/repro_check/` and confirm the rebuilt outputs are byte-identical to the delivered ones. Report the result and
  any remaining nondeterminism.

### LESSONS.md: what you learned, for whoever builds click-train association next (human or automatic)
- How to associate clicks into trains: the cues that worked (ICI continuity, amplitude, spectrum, TDOA, …), how
  reliable each was, and when each failed.
- How to reject false detections: echoes/multipath, reverberation, noise transients, isolated clicks. Give concrete
  criteria and thresholds, with example bouts and times for each case.
- How to tell burst pulses or buzzes from multipath echo chains, and two animals from one animal whose dominant
  arrival path changes.
- What to do, and what to avoid or beware of: pitfalls you hit, mistakes you made and corrected, what you would do
  differently.
- Limits of the feature CSV and the detector, and the extra features or tools that would have helped.
- Recommendations for an automatic method, and how to evaluate one against a manual annotation.
- Your honest estimate of where your annotation is most likely wrong and how big that error might be.

## Reporting

Message the parent only for blockers or decisions you cannot make from this brief. When the annotation, the
validation, METHODS.md, LESSONS.md and the reproduction check are all finished, send one message that starts with
`DONE:` and gives the output paths, the number of trains, clicks in trains, false detections by tag, how the bouts
were reviewed, and the stretches you are least sure about.
