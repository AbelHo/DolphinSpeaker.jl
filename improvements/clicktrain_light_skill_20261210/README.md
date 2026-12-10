# Click-train annotation skill: the "light" method, for any array

`clicktrain-annotation/` is an agent skill (SKILL.md + scripts + reference documents) that labels echolocation click
trains in an impulse-detection file. It started as the method of the "light" agent, which put the most clicks into
the right train in the December 2026 comparison of five annotations of the D3 recording
`Two-way_2males_06_10_2025/New_device_short`, checked against a human listener. It is now generalised to any array of
2 or more hydrophones or microphones, with every number in one parameter file, and tested on synthetic audio with
known truth. The algorithm is in scripts: the agent's job is to describe the scenario, run, check and report, so a
small model can do it.

## In one minute: what is fixed, and what the agent still decides

**The labelling is deterministic.** `run_pipeline.sh params.toml` runs scripts only:
1. input check;
2. cue calibration;
3. tracker;
4. slow pass;
5. null test;
6. acceptance and echo tagging;
7. validation;
8. review lists;
9. readings;
10. notes.

The same inputs and parameter file always give byte-identical labels. The agent writes no algorithm, sets no
weights and edits no labels. The method's numbers are either:
- fitted per recording (cue statistics: `calibrate.py`; acceptance threshold: the null test);
- derived from the array geometry (TDOA limits, baseline scaling);
- fixed structural constants.

**What the agent still does** is fill in one parameter file and make a few choices that a script cannot know:

| Choice | Source | Default if nobody answers |
|---|---|---|
| Array and scenario facts: sensor positions, channels, reference, sample rate, sound speed, lag search, species interval range, echo delays | the requester, the device, the recording's header | none for geometry: it asks or stops; the others have documented defaults |
| Preset: `d3_dolphin_pool` (light's values exactly), `odontocete_open_water` or `generic` | the device and the site | `generic` |
| Four labelling conventions: which arrival is "the click", whether bursts are trains, minimum train size, whether close copies are echoes or a second animal | the requester | first arrival, yes, 5, both readings delivered |
| Whether to apply the fitted timing spreads (`calibration.fit_timing_spread`) | `calibration.md` (a TIMING HINT at a factor of 1.5 or more) or a species with fast-changing intervals | off |

After that, the agent runs the pipeline, checks the validation and the calibration report, and reports in a fixed
template, with the counts and the listening lists for the places a table cannot decide. These choices change the
parameter file, never the algorithm. So two agents given the same facts and answers produce the same labels: the
Haiku test runs reproduced the reference md5s.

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
- In the full-dataset runner (2026-12-11): `run_contiguous_folders_multitdoa_2(folder; res_dir, click_trains=true)`
  or `julia --project=. --threads=auto src/run_multitdoa_3.jl A --folder <recording folder> <results folder> --click-trains`
  makes the feature table and runs this pipeline on every result folder, then writes Raven tables next to the Audacity
  labels (`src/clicktrain_runner.jl`). The runner uses a copy of `scripts/` and `assets/` in `src/python/clicktrain/`:
  change the skill first, then copy; `regression/tests/test_runner_copy.py` fails while the two differ. On the D3
  reference labels the runner reproduces the light run's two label files byte for byte. From the raw recording, whose
  detection times are now exact to the sample (up to 0.4 µs off the old reference), it gives 1,203 of light's 1,204
  trains, all others with the same clicks (`docs/clicker_calibration_v2_handoff.md` §13). Options and outputs:
  `docs/clicker_calibration_v2_quickstart.md` ("Click features and click trains").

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

Tests: `python3 -I -B -m pytest -q regression/tests` from this folder (Level A, the scorer, the parameter file, the
check that every parameter is documented, and the check that the runner's copy in `src/python/clicktrain/` is identical).
