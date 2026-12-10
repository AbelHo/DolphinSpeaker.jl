# Click-train annotation skill: the "light" method, for any array

`clicktrain-annotation/` is an agent skill (SKILL.md + scripts + reference documents) that labels echolocation click
trains in an impulse-detection file. It started as the method of the "light" agent, which put the most clicks into
the right train in the December 2026 comparison of five annotations of the D3 recording
`Two-way_2males_06_10_2025/New_device_short`, checked against a human listener. It is now generalised to any array of
2 or more hydrophones or microphones, with every number in one parameter file, and tested on synthetic audio with
known truth. The algorithm is in scripts: the agent's job is to describe the scenario, run, check and report, so a
small model can do it.

## What the skill does

- **Input**: a detection label file (Audacity format) and the click feature table made from it
  (`extract_click_features`, `src/click_features.jl`), plus the array's geometry and a few scenario facts.
- **Method** (`clicktrain-annotation/references/method.md`): pairwise "same path vs chance" evidence from direction
  (TDOA on every channel), level, channel pattern and spectrum; chains by dynamic programming with missed clicks; echo
  families and the first-arrival rule; acceptance against a time-jitter null test; gap filling.
- **Output**: one label per detection (`train_NNN` or `false <tag>`), one label per train, alternative readings for
  the requester's decisions, six listening lists for the least certain places, and `notes.md`.

## Where it comes from

- The run: `manual_clicktrains_20261112_light/` in the D3 data folder, by the agent `clicktrain-light-1112a`
  (Claude Code, Fable, max effort), 2026-11-12. It worked from the click feature table only and wrote its own
  algorithm: pairwise evidence, chains by dynamic programming, echo families, acceptance calibrated with a null test.
- The comparison: `reviews/plans/clicktrain-comparison_2026-12-10.md` (repository), and the comparison's `REPORT.md`
  and `GUIDELINE.md` in the D3 data folder.
- The generalisation: `reviews/plans/clicktrain-skill-generic-array_2026-12-11.md`.

## What changed from the light run

| Change | Why |
|---|---|
| One TOML parameter file per job (`params.toml`), with presets: `d3_dolphin_pool` (light, exact), `generic`, `odontocete_open_water`. Unknown keys and wrong types stop the job; `references/parameters.md` documents every key | light's scripts had the D3 paths, channels and constants written in |
| Any number of sensors: per-channel TDOA evidence weighted by the array's rank, a pairwise plausibility check, majority rules for splits, joins and direction support (each reduces to light's rule with 3 sensors), baseline scaling of the direction thresholds | the method only worked for an equilateral 3-hydrophone triangle |
| Cue statistics fitted per recording (`calibrate.py`) and the timing threshold from the null test, both run by the pipeline with the auto presets | light tuned them by hand on one recording |
| `profile_input.py`: an input and parameter check that stops on mismatched files, compares the array geometry with the observed TDOAs, and reports where direction is unusable | light found by exploration that two channels were 20-45 dB down before ~300 s on D3 |
| Four decisions settled with the requester before labelling (arrival, bursts, minimum size, close copies), and readings for the alternatives (`make_reading.py`) | conventions changed the results more than anything else in the comparison |
| `review.py`: six listening lists; `report.py`: notes.md from the outputs | light's remaining errors sit where a table cannot decide; a small model should not compose counts by hand |
| A synthetic audio regression (`regression/`) and a truth scorer (`scripts/score_truth.py`) | a generic method needs a test that does not depend on one recording |

## Validation

- **Exactness** (Level C, D3 recording, paths given as arguments): with the `d3_dolphin_pool` preset the pipeline
  writes `clicktrains__audacity.txt` and `impulses_relabeled__audacity.txt` byte-identical to the light run (md5
  `7f04107b...`, `4d144526...`), and the null test reproduces light's numbers (1,200 chance chains without direction
  support, maximum 3.27, threshold 3.0).
- **Synthetic scenarios** (Level A, about 10 s): 10 cached scenarios, arrays of 2, 3, 4 and 8 sensors, pool and open
  water, 96 kHz, close copies, a masked burst, interleaved trains, clutter only. Scores against truth are in
  `clicktrain-annotation/references/findings.md`, section 7; the floors in `regression/golden.json`. In preset mode
  the D3-layout scenarios give the same md5s as the scripts before the generalisation (commit 3e4f7eb).
- **Regeneration** (Level B): the scenarios are regenerated from the Julia simulator (`src/pool_sim.jl`) and compared
  statistically with the cache.
- **Against the listener's marks** (D3, 12 windows, 713 clicks): the main labels score exactly like light in the
  comparison (0.61 of clicks in the right train); the copies-as-trains reading 0.73 (optimistic: measured on the
  windows that showed the problem).
- **Small-model runs**: `clicktrain-annotation-eval.md`.

See `regression/README.md` for how to run each level.

## Using it

- As a Claude Code skill: link or copy `clicktrain-annotation/` into `~/.claude/skills/` (or a project's
  `.claude/skills/`). It triggers on requests to find, label or separate click trains.
- Without an agent: copy `clicktrain-annotation/assets/params.example.toml` to an output folder, fill it in
  (SKILL.md step 2), then `bash clicktrain-annotation/scripts/run_pipeline.sh <out>/params.toml`.
- Needs Python 3.11+ with numpy, pandas and numba.
- The test cases are in `clicktrain-annotation/evals/` (the format of `claude plugin eval`). They carry their own
  input files, copied from the synthetic scenarios, so they run anywhere.

## Folder

```
clicktrain-annotation/          the skill
├── SKILL.md                    the procedure an agent follows (8 steps)
├── scripts/                    the pipeline (run_pipeline.sh), its steps, params.py, score_truth.py
├── references/                 method.md, parameters.md, findings.md, review_guide.md, feature_table.md
├── assets/                     params.example.toml, presets/
└── evals/                      four test cases with their input files
regression/                     synthetic audio regression: runner, golden values, scenarios, material, tests
clicktrain-annotation-eval.md   small-model test runs
```

Tests: `python3 -I -B -m pytest -q regression/tests` from this folder (Level A, the scorer, the parameter file and the
check that every parameter is documented).
