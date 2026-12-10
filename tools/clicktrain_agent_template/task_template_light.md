# Task: find the dolphin click trains in a table of detected impulses

Your agent name: `{{AGENT}}`. Work folder (write everything here): `{{W}}`

## Data

- `{{FEATURES}}`
  One row per detected impulse ({{N_ROWS}} rows, {{N_COLS}} columns), in time order. `idx` is the row's line number in
  the label file below. The columns are defined in the docstring of `extract_click_features` in
  `{{REPO}}/src/click_features.jl` (read only; do not modify it or any other repository file).
- `{{LABELS}}`
  The same detections as an Audacity label file (`start<TAB>end<TAB>label`, same order as the table).

Recording facts:

{{FACTS}}

## Goal

Work out which detections are clicks of a click train, which train each one belongs to, and which detections are not
clicks of any train (noise, echoes or other multipath arrivals, isolated transients). A click train is a sequence of
clicks from one animal with a smoothly changing inter-click interval and a slowly changing level, spectrum and
direction; a train needs at least 5 clicks. How you get there is up to you. The table is large, so you will probably
want to explore and apply your own rules with scripts and read numbers where you need to judge.

## Output (in `{{W}}`)

- `clicktrains__audacity.txt`: one line per train, `start<TAB>end<TAB>label`. Start is the first click's time, end is
  the last click's time, label like `train_007 n=85`.
- `impulses_relabeled__audacity.txt`: one line per detection, in the label file's order. Columns 1-2 are copied
  unchanged from the label file (so the labels line up in Audacity); column 3 is `train_NNN` or `false`, optionally
  followed by a space and a short tag (for example `false echo`).
- `notes.md`, kept short: what you did (keep your scripts in your work folder so someone could redo it), the counts
  (trains, clicks in trains, false detections by tag), what you are least sure about, and what you would warn the next
  person about.

Number the trains by start time (`train_001`, `train_002`, ...). Before you finish, check that the relabeled file has
exactly as many lines as the label file, with columns 1-2 identical to it, and that every train in it appears in
`clicktrains__audacity.txt` with the right `n`.

## Rules

- Use only the feature table. Read the label file only to copy its times. Do not open the audio or any other data
  file, and do not make plots or look at images: work from the numbers.
- Independence. Other agents are doing (or did) the same task, and their results must not influence yours. Do not
  read, list or open anything in any `{{PREFIX}}*` folder except your own `{{FOLDER}}/`, or in
  {{PROTECTED}}; do not use `hagent read` or `hagent list` on other agents; do not read other agents' records in
  `{{REPO}}/docs/error.log`; do not look at recently modified files outside your folder that you did not write. Do not
  read the earlier automatic train outputs in the data folder: {{EARLIER}}.
- Errors. Run scripts that can fail through `{{W}}/tools/run_logged.sh {{AGENT}} "<what it does>" <command> [args...]`,
  which appends a record to `{{REPO}}/docs/error.log` on a non-zero exit and returns the original exit status. Do not
  edit or delete existing entries in that log. If the drive stops responding (Input/output error), stop and message
  the parent instead of moving your work elsewhere.

## Reporting

When you are done, send one message that starts with `DONE:` and gives the output paths, the counts, and two
sentences on how you did it. Message the parent before that only if you are blocked.
