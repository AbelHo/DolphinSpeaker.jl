# Task: group detected impulses into dolphin click trains by eye, from the numbers, without writing analysis code

Your agent name: `{{AGENT}}`. Work folder (write everything here): `{{W}}`

## Data

- Feature table, one row per detected impulse ({{N_ROWS}} rows), in time order. `idx` is the row's line number in the
  label file. You will see it through the viewer described below; the columns it shows are explained in its first
  lines and in the "Reading the rows" section. (Full table, if you need a column the viewer does not show:
  `{{FEATURES}}`; its columns are defined in `extract_click_features` in `{{REPO}}/src/click_features.jl`, read only.)
- Label file (`start<TAB>end<TAB>label`, same order): `{{LABELS}}`. You do not need to open it; the build helper reads it.

Recording facts:

{{FACTS}}

## How to do this task (important)

You do this assignment yourself, by reading the numbers and deciding. **Do not write or run code to do the
assignment**: no scripts, one-liners or notebooks that compute intervals, statistics, tracks, clusters, thresholds or
rules, and nothing that assigns detections to trains automatically. Do not make plots or look at images either.

The only code you run is the two helpers in `{{W}}/tools/`:

1. `python3 -I tools/manual_view_rows.py START [COUNT]` prints rows `START ...` as text (default 400 rows).
2. `python3 -I tools/manual_build_outputs.py` turns your `decisions.txt` into the output files and checks them
   (`--status` only reports how far your decisions go).

(Run them from `{{W}}`, through `tools/run_logged.sh {{AGENT}} "<what it does>" <command>` if you want failures logged.)
Writing your decisions into `decisions.txt` with your file-editing tool is of course fine.

**Decide right away.** Look at a chunk of rows, decide what you see as you read it, and write the decisions down
immediately (append to `decisions.txt`) before you print the next chunk. Make one pass through the table in time order.
Do not make a first rough pass and then refine, and do not go back over earlier chunks, except to carry on a train that
is still running (use the same train name). A quick judgement at reading speed is what is wanted here, not a careful
analysis. Do not stop before the end of your range. If your context is cleared, run `manual_build_outputs.py --status`:
it tells you the highest row already decided, and you continue after it.

{{RANGE_NOTE}}

## Reading the rows

A click train is a sequence of clicks from one animal: the inter-click interval (`ici`) changes smoothly, and the level
(`pp`), spectrum (`cen`) and direction (`td3`/`td4`, trustworthy when `xc3`/`xc4` are high) change slowly from click to
click; a train needs at least 5 clicks. Many detections are not separate clicks but echoes or other arrivals of the same
click, noise or isolated transients; those are `false`. Use your own judgement.

## Decisions file

`decisions.txt`, one decision per line (blank lines and `#` comments are ignored):

```
train A 1204,1206-1208,1215        # detections 1204, 1206..1208 and 1215 are one train, which you call A
train A 1230-1244                  # the same name again continues train A
false echo 1205,1209               # optional: say why a detection is false (one word: echo, noise, isolated, ...)
```

Names are yours to choose (they are renumbered `train_001`, `train_002`, ... by start time). A detection may appear on
one line only; any row of your range that you do not list is `false`. A group with fewer than 5 detections is demoted to
`false isolated` automatically.

## Output (in `{{W}}`)

Run `python3 -I tools/manual_build_outputs.py` when you are done. It writes `clicktrains__audacity.txt` (one line per
train: first click time, last click time, `train_NNN n=<clicks>`) and `impulses_relabeled__audacity.txt` (every
detection in the label file's order, columns 1-2 unchanged, column 3 `train_NNN` or `false[ tag]`), and checks the line
count, columns 1-2 and every train's `n`. Also write a short `notes.md`: what you did, the counts the helper printed,
what you were least sure about, and what you would warn the next person about.

## Rules

- Use only the viewer's output (and, if needed, the feature table). Do not open the audio or any other data file.
- Independence. Other agents are doing (or did) the same task, and their results must not influence yours. Do not
  read, list or open anything in any `{{PREFIX}}*` folder except your own `{{FOLDER}}/`, or in
  {{PROTECTED}}; do not use `hagent read` or `hagent list` on other agents; do not read other agents' records in
  `{{REPO}}/docs/error.log`; do not look at recently modified files outside your folder that you did not write. Do not
  read the earlier automatic train outputs in the data folder: {{EARLIER}}.
- If the drive stops responding (Input/output error), stop and message the parent instead of moving your work elsewhere.
- Do not edit repository files or existing entries in `docs/error.log`.

## Reporting

When you are done, send one message that starts with `DONE:` and gives the output paths, the counts, and two
sentences on how you did it. Message the parent before that only if you are blocked.
