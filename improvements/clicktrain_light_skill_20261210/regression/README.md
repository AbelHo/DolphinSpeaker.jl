# Regression of the click-train skill

The regression checks that the click-train method (`../clicktrain-annotation/scripts`) still labels synthetic
scenarios with known truth correctly. In preset mode it must also give the same labels as before. Optionally it
checks the real D3 recording too.

| file | role |
|---|---|
| `run_regression.py` | The runner: Levels A, B and C (below). |
| `golden.json` | Reference values: preset-mode md5s, auto-mode metric floors and ceilings, Level C null-test values. |
| `make_golden.py` | Writes `golden.json`. Run by a person only, never by the runner. |
| `tests/test_regression.py` | Level A as a pytest test, about 10 s. |
| `tests/test_score_truth.py`, `tests/test_params.py` | Unit tests of the scorer and of the parameter file. |
| `tests/test_runner_copy.py` | The runner's copy `src/python/clicktrain/` (scripts, presets, example parameter file) is byte-identical to the skill's. |
| `scenarios/` | The cached synthetic scenarios: features, detections, truth and job files. See [scenarios/README.md](scenarios/README.md). |
| `material/` | The real templates, noise spectrum and statistics the scenarios are built from. See [material/README.md](material/README.md). |
| `make_scenarios.jl`, `build_material.jl`, `regression_common.jl` | The Julia generators. |
| `compare_labels.py` | Agreement of two labellings (click and pair F1). |

Run everything from `improvements/clicktrain_light_skill_20261210/` with Python 3.11+ (numpy, pandas, numba), as
`python3 -I -B ...`. The runner copies every scenario to a temporary folder before running it, so the cached folders
are never written to. Add `--keep DIR` to keep the runs, `--report OUT.md` / `--json OUT.json` for the results, and
`--jobs N` for the number of parallel scenarios (default 8). The exit code is 0 when every check passes.

## Level A: cached scenarios (Python only, about 10 s)

```
python3 -I -B regression/run_regression.py                  # or: python3 -I -B -m pytest -q regression/tests
```

Every scenario is run to `stage3` and scored against its truth with `score_truth.py`:

- **auto mode**, `params.toml`, every scenario: the generic preset, with cues fitted and the timing threshold from the
  null test.
  - `right`, `pair_f1`, `click_precision` and `arrival_first` must reach the floors in `golden.json`.
  - `false_trains` and `fragmentation` must not exceed the ceilings.
  - A metric without a value (e.g. `clutter_only`, which has no click) must stay without one.
- **preset mode**, `params_d3.toml`, the 3 D3-layout scenarios (`d3like_n3_d3`, `close_copies`, `interleaved`): the
  `d3_dolphin_pool` preset, run through every step (review, readings and report too, so that a failure there shows). The md5s of `clicktrains__audacity.txt` and `impulses_relabeled__audacity.txt` must equal
  `golden.json`. Those md5s come from the scripts of commit 3e4f7eb, from before the TOML job file and the generic
  array: old = new without the D3 recording.

The report is a table per scenario and mode (metrics, md5, PASS/FAIL per check, seconds) ending with
`LEVEL A: PASS` or `LEVEL A: FAIL (n checks)`.

## Level B: regenerate and compare (Julia + Python, about 1.5 min)

```
python3 -I -B regression/run_regression.py --level B
```

Level B reruns `make_scenarios.jl` into a temporary folder (the WAV files, about 0.5 GB, are deleted afterwards) and
compares the new set with the cache statistically:
- detections within 10 %;
- shares of first / later / clutter within 0.05;
- every scenario gate passes;
- the D3 statistics within their tolerances of the cached values.

Then it runs Level A's scoring on both sets: every metric must agree within 0.05, false trains within 1. Bytes are
not compared, because RNG and FFTW streams change across Julia versions. Run Level B after changing `src/pool_sim.jl`,
the detector, `extract_click_features`, the material or the generators.

## Level C: real D3 data (optional, about 2 min; +6 min with the null test)

```
python3 -I -B regression/run_regression.py --level C --features <combined_impulse__audacity__features.csv> \
    --labels <combined_impulse__audacity.txt> --light-dir <light run folder> [--null-test]
```

Level C runs the `d3_dolphin_pool` preset on the D3 feature table and its detection labels. Both label files must
have the same md5 as the light run's files in `--light-dir`. With `--null-test` it also runs `null_test.py`, and the
null test must give the values in `golden.json["level_c"]`: 1200 chance chains without direction support, a maximum
timing sum of 3.27, recommended threshold 3.0. The paths are arguments only; never write them into a file here.

## Updating the golden values

`golden.json` changes only when a change of results is intended. Run `make_golden.py`, review the printed metrics,
and commit `golden.json` with the change that caused it, saying why in the commit message.

```
python3 -I -B regression/make_golden.py                    # md5s (old = new check) and auto floors
python3 -I -B regression/make_golden.py --part auto        # only the auto floors, keeping the md5s
python3 -I -B regression/make_golden.py --part auto --final --margin 0.02   # final floors (after calibration)
```

- **Preset md5s.** `make_golden.py` checks old = new first: the 3e4f7eb scripts against the current ones. If they
  differ it writes nothing. A preset-mode change is then a regression to report, not a value to update.
- **Auto floors and ceilings.** Floors are the measured value minus the margin; ceilings are the measured value.
  The current floors were set with `--final` on 2026-12-11, after the calibration step (calibrate.py) was added.
  Without `--final`, make_golden.py marks new floors `provisional`.
- **New or regenerated scenarios.** After a scenario is added or regenerated, update the golden values in the same
  commit.

## Known limits

- **SNR.** The synthetic SNR is about 9 dB above the real recording's, because its background noise is the quiet
  stretches' (about 7 dB below the real in-block noise). The real noise level would leave no echo detectable at the
  real click levels.
- **Echoes.** Real detections are dense echoes (79 % of the intervals are 0.4-2.5 ms). The synthetic ones have fewer
  dense echoes; their intervals peak at 0.4-0.6 ms and 2.5-6 ms.
- **Open water.** `open_water` has no later detections: the beam keeps surface and bottom echoes about 30 dB down. It
  tests the open-water job, not echo handling.
- **Scattering.** Hydrophone scattering is 0.5, not round 4's 0.7, so that the reliable-xcorr share matches the
  real one.
- **Same device per array.** The scattering responses belong to the array (one seed per array), so the scenarios
  of one array share them.
- **Scores near 1.** The auto-mode metrics are close to 1 on most scenarios, so the floors catch large regressions
  first. `interleaved` (pair F1 0.82) and `close_copies` (arrival first 0.64) are the discriminating cases.
