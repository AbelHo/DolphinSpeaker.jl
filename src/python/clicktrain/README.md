# Click-train association (Python), used by the full-dataset runner

This folder is a copy of the scripts of the `clicktrain-annotation` skill
(`improvements/clicktrain_light_skill_20261210/clicktrain-annotation/`), for `src/clicktrain_runner.jl`, which
`run_contiguous_folders_multitdoa_2(...; click_trains=true)` calls. It is static code: the "light" method, which groups
detected clicks into trains by direction (TDOA), level, spectrum and timing, tags echoes and noise, and writes
Audacity label files. The same inputs and parameter file always give the same labels.

- `scripts/run_pipeline.sh <out>/params.toml` runs every step (input check, calibration, tracker, slow pass, null
  test, acceptance, validation, review lists, readings, notes).
- `assets/presets/`: `d3_dolphin_pool` (the D3 array: light's values exactly), `generic` and
  `odontocete_open_water` (cue values fitted per recording).
- Needs Python 3.11+ with numpy, pandas and numba.

The method, every parameter and the validation are documented in the skill: `references/method.md`,
`references/parameters.md`, `references/findings.md`; the regression is in
`improvements/clicktrain_light_skill_20261210/regression/`.

**Keep the two copies identical.** Change the skill first, then copy `scripts/` and `assets/` here;
`regression/tests/test_runner_copy.py` (in the improvements folder) fails while they differ.
