# Click-train annotation agent template

Sets up one more independent agent (Claude or Codex) to group the detected impulses into click trains, the same task
the `manual_clicktrains_20261108*` agents did. Each agent gets its own work folder, a brief (`TASK.md`) and the
error-logging helpers, and is told not to look at any other agent's folder.

## Files

| File | What it is |
|---|---|
| `new_clicktrain_agent.py` | makes the work folder, writes `TASK.md` and `spawn_command.sh`, and spawns the agent with `--spawn` |
| `task_template.md` | the brief, with `{{PLACEHOLDERS}}` filled by the script |
| `profiles/<name>.json` | one recording: base folder, feature CSV, label file, audio, folder prefix, protected folders, earlier automatic outputs not to read |
| `profiles/<name>.facts.md` | recording facts pasted into the brief (array geometry, detector channel, echo statistics) |
| `tools/log_error.py`, `tools/run_logged.sh` | copied into each work folder; append failures to `docs/error.log` |

## Use

Run from the repo root, in a Herdr pane. Once per pane, register a name for yourself (names are reserved forever, so
pick a new one):

```bash
hagent init clicktrain-me-1110a
```

Prepare the folder and check the brief, then spawn:

```bash
python3 -I tools/clicktrain_agent_template/new_clicktrain_agent.py \
    --name clicktrain-me-1110b --folder 20261110_me --mode numbers --kind claude --model opus --effort xhigh
# read <work folder>/TASK.md, edit it if you want, then:
bash <work folder>/spawn_command.sh
```

Add `--spawn` to do both in one step. `--folder` gets the profile's prefix, so `20261110_me` becomes
`manual_clicktrains_20261110_me` next to the data. The script refuses to reuse a non-empty folder.

| Option | Values |
|---|---|
| `--mode` | `audio`: plots and tables, may check waveforms or spectrograms in the audio file. `csv`: plots and tables, feature CSV only. `numbers`: no plots or images, decisions from the printed numbers of the feature CSV only |
| `--kind` | `claude` (default) or `codex` |
| `--model`, `--effort` | passed to `hagent spawn`, e.g. `--model fable --effort max`, `--model sonnet --effort high` |
| `--profile` | profile name in `profiles/` (default `D3_two_males_20251006`) |

The spawn command adds `--add-dir <base folder>`, so the agent can read and write next to the data without a
permission prompt for every file.

## What the agent delivers (in its work folder)

`clicktrains__audacity.txt`, `impulses_relabeled__audacity.txt`, `clicktrain_assignments.csv`, `notes.md`,
`review_log.csv` (what was read or viewed for each bout), `METHODS.md` (reproducible method), `LESSONS.md`
(what worked and what to avoid), and `repro_check/` with a byte-identical rebuild. It ends with one `DONE:` message
to the pane that spawned it.

## Checking a delivery

`python3 -I tools/clicktrain_agent_template/tools/check_outputs.py <work folder>` runs the first three checks below and
prints the counts and md5 of the delivered files (`--json` for one JSON line).

- The relabelled file has as many lines as the label file, and its columns 1-2 are byte-identical to it.
- Every `train_NNN` appears in `clicktrains__audacity.txt` with the right `n=`, numbered by start time.
- The four outputs in `repro_check/` match the delivered ones (`cmp`).
- `review_log.csv` matches the session transcript (`~/.claude/projects/<project>/<session-id>.jsonl` for Claude,
  `~/.codex/sessions/.../rollout-*-<session-id>.jsonl` for Codex; the session id is in `hagent list`). Agents have
  overstated their reviews before, so count the plots they opened or the rows they printed.
- In `csv` and `numbers` mode, check that no tool call touched the audio, and that no agent opened another agent's folder.

## Another recording

Make the feature CSV with `extract_click_features` (`src/click_features.jl`), then copy a profile pair in
`profiles/`, change the paths, and rewrite the facts for that recording: array geometry, the channel the detector ran
on, and known echo behaviour.

## Light version (`new_clicktrain_agent_light.py`)

A much shorter brief (`task_template_light.md`, about 800 words) for an agent that should just read the feature CSV and
write the labels. It states the data, the goal, the outputs and the rules, and leaves the method to the agent: no plots
or images, no audio, no bout-by-bout review, no review log, no METHODS/LESSONS or reproduction run, only a short
`notes.md`. The script never spawns: it prepares `<work folder>/TASK.md` and `spawn_command.sh`, you read the brief, then
run `bash <work folder>/spawn_command.sh`. Add `--model` / `--effort` when preparing (without them the spawn command
uses the CLI defaults).

```bash
python3 -I tools/clicktrain_agent_template/new_clicktrain_agent_light.py --name clicktrain-light-1112a --folder 20261112_light
```

## Manual version (`new_clicktrain_agent_manual.py`)

For an agent that must decide **by eye, from the numbers, without writing analysis code**. The brief
(`task_template_manual.md`) forbids scripts that compute intervals, statistics, tracks, clusters or rules, and asks for
one pass in time order, deciding right away and writing the decisions down after each chunk. The only code the agent
runs is two helpers copied into its folder: `tools/manual_view_rows.py` (prints rows as compact text) and
`tools/manual_build_outputs.py` (turns `decisions.txt`, lines like `train A 1204,1206-1208` and `false echo 1205`, into
the two Audacity files and checks them). Reading every row is about 2 M tokens; `--idx-from` / `--idx-to` give the agent
only part of the table (other rows are labelled `unreviewed`). Like the light version it never spawns: it prepares the
folder and `spawn_command.sh` for you to review and run.

```bash
python3 -I tools/clicktrain_agent_template/new_clicktrain_agent_manual.py --name clicktrain-eyes-1112a --folder 20261112_eyes
```
