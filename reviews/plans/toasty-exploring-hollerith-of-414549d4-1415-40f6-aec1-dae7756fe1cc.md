# Plan: a generic click-train skill (any array of 2+ sensors, auto-tuned, synthetic audio regression)

## Context

The `clicktrain-annotation` skill (`improvements/clicktrain_light_skill_20261210/`, commits 716925d and 3e4f7eb)
packages the "light" method: on the D3 recording it reproduces light's labels byte for byte, and two Claude Haiku agents
ran it correctly. But it only works for that setup:

- exactly 3 sensors in an equilateral triangle;
- constants hand-tuned by light on one pool recording;
- D3 paths in SKILL.md, the documents and the test cases.

The user wants a skill and instruction set for **any new data**: any array with more than one hydrophone or
microphone, no dataset paths, every tunable number in one parameter file the agent sets from its scenario, automatic
tuning where possible, and synthetic data as the regression test.

Decided with the user (2026-12-10/11):
- any number of sensors (2 or more) now;
- **audio-level** synthetic regression (simulate multichannel audio, run the real detector and `extract_click_features`);
- presets **D3 dolphin pool** (light, exact), **generic template**, **odontocete open water** (synthetic validation);
- lead (Opus) for the core, design and all reviews, plus one fresh Sonnet herdr agent for implementation work.

A Plan-agent review checked the draft against the code (findings folded in below).

### Answers to the user's four questions

1. **3 channels or any number?** Any number, now. The channel-specific code sits in a few places (pair evidence, data
   preparation, direction-jump split, fragment joins, direction support at acceptance, profile/review). With 2-D
   arrays they generalise cleanly, and doing it once avoids a second refactor and a second validation. Only the D3
   path must stay byte-identical; the generic rules are designed for any N on their own terms. The extra work is
   modest: a geometry check for any array, weighting the direction evidence for many sensors, and a 2-sensor fallback.
2. **Does every dataset need tuning?** Mostly automatic.
   - **Scenario facts**: geometry, sample rate, sound speed, species interval range, echo delays, band edges, minimum
     train size, the four decisions. The agent sets these from its scenario; the input check validates them and
     suggests values.
   - **Derived values**: per-channel TDOA limits, baseline-scaled direction thresholds, relative follower windows.
     Computed by code from the scenario facts.
   - **Cue statistics**: how steady direction, level, spectrum and timing are inside a train against chance.
     Auto-calibrated per dataset by `calibrate.py`, which automates what light did by hand.
   - **Acceptance threshold**: auto, via the existing null test.
   - **Structural constants** (log-likelihood units): fixed, exposed as "advanced".
3. **All variables as parameters**: one commented **TOML** file per job (section A). Python reads it with the built-in
   `tomllib`, so there is no new dependency, and its types are strict. YAML was rejected because PyYAML reads `1e-3` as
   text, which was checked.
4. **Synthetic regression**: audio-level scenarios with known truth, cached so the routine check runs in Python only
   (section D).

## A. Parameters (`params.toml`)

- **Groups**: `[inputs]`, `[array]` (sample rate, sound speed, ref channel, `[[array.sensors]]` channel + position in
  metres, check mode, lag-search edge), `[species]` (click/slow interval ranges, burst limit, min train clicks, tonal
  duration), `[environment]` (echo delays and drift, follower windows, duplicate ratio), `[features]` (band edges in
  use), `[cues]` (mode `preset` | `auto` and the cue numbers), `[tracker]`, `[slowpass]`, `[cleanup]`, `[families]`,
  `[acceptance]` (timing threshold `"auto"` or a number), `[finishing]`, `[review]`, `[calibration]`, `[null_test]`,
  `[decisions]`.
- **Loader** (`common.load_params`):
  - merges preset and defaults, then **rejects unknown keys and wrong types**;
  - checks the channels against the feature-table columns;
  - derives the per-array values (item B4) and writes `work/params_resolved.json`.
- **Presets** (`assets/presets/`):
  - `d3_dolphin_pool.toml`: cues `preset`, triangle check, **literal** D3 limits (22.4 and 28.9, not derived);
  - `generic.toml`: cues `auto`, scenario fields REQUIRED with guidance;
  - `odontocete_open_water.toml`: cues `auto`.

  Preset cue numbers are valid only for D3-like 3-sensor arrays; other arrays always use `auto`.
- **Documentation**: `references/parameters.md` describes every key (meaning, unit, default, when to change, how it is
  derived or calibrated). A test fails on any key that is not documented.

## B. Any number of sensors (lead)

1. **Data model.**
   - Levels `LV[n, N]`, ordered **[TDOA channels in config order, then the reference]**, summed left to right.
     Light's `(L3 + L4 + L5)/3` order matters: putting the reference first changes `Lm` in 22 % of rows.
   - TDOA and xcorr `TD[n, K]`, `XE[n, K]`, with K = N − 1.
2. **Constants become parameters without rewriting formulas.**
   - Keep every expression's form: `crate*tol/tol0`, `max(0, dt − knee)/growth`.
   - `_ps` becomes a bin-edge table with the same `<` comparisons.
   - No unit conversion on the D3 path. Rewritten forms (`x*0.025` instead of `x/40`) change the bits.
   - `EDGE` in `tracker.py` and the literal 28.9 in `profile_input.py` come from params.
3. **Direction evidence.**
   - Weight the sum of per-channel TDOA terms by `min(1, rank/K)`, with rank the dimension spanned by the sensor
     baselines. Otherwise a planar 8-sensor ring counts one match about 3.5×. D3: rank 2 = K, weight 1.
   - **Plausibility check, generic mode**: pairwise bounds `|td_k| ≤ M_k + 1` sample and `|td_k − td_j| ≤ M_kj + 1`.
     This works near-field and with 2 sensors. Only failing channels are capped.
   - **D3 path**: light's triangle formula, unchanged.
4. **Baseline scaling (generic mode).**
   - Thresholds for a change of direction scale with M_k/22.4: tolerance growth and cap, jump 3, confirmation 2,
     join growth. Noise terms do not scale.
   - The chance rate scales with 22.4/M_k.
   - Follower-echo windows become relative to the median detection level, instead of light's absolute −75 to −50 dB.
   - Band columns that are empty (−Inf, as happens when sampling below 160 kHz) are dropped.
5. **Rules.**
   - **Split**: a jump must be confirmed by a majority of the comparable other channels. With none comparable, the
     xcorr ≥ 0.7 rule applies.
   - **Join**: refuse when `ncomp > 0 and nmatch < ⌈ncomp/2⌉`. Keep light's `ncomp == 0` branch and its `nmatch == 0
     and lr > 0.4` test.
   - **Direction support**: at least `max(1, ⌈reliable/2⌉)` matching channels.

   All three reduce exactly to light's rules with 2 TDOA channels.
6. **Species and site constants from params**: interval ranges, slow pass, echo delays, burst limit, tonal duration,
   duplicate, fill and cut ratios.
7. **Files**: `tracker.py`, `slowpass.py`, `chainstats.py`, `stage3.py`, `families.py`, `review.py`,
   `profile_input.py`, `report.py`, `make_reading.py`, `common.py`, `run_pipeline.sh`. The runner gets `calibrate`
   and `null_test` steps for auto presets. The input check stops clearly below a minimum number of detections.
8. **Exactness gate (before anything else lands).** With the D3 preset:
   - md5s `7f04107b…` and `4d144526…`;
   - an identical null test (1,200 chance chains, maximum 3.27, threshold 3.0);
   - `np.array_equal` against the 3e4f7eb scripts on `Lm`, `xe`, `q`, `lam`, `efeat`, `blocked` and both pickles,
     which pinpoints any drift.

## C. Auto-calibration (`calibrate.py`, lead)

This is the minimal robust version: light's shapes, clips and structural constants are kept, and only these are
fitted:
- per channel, the TDOA tolerance base and the chance rate;
- P(match | xcorr), pooled over channels and non-decreasing;
- the level scale;
- the pattern and spectrum zero points (a logistic fit of anchor pairs against chance pairs, which gives light's
  linear form);
- one factor on light's timing spreads.

Method:
1. **Chance pairs** at least 1 s apart. Pairs 10-100 ms apart often belong to the same train. Report how sensitive the
   fit is to the separation.
2. **Direction anchors, selected by timing only.** Remove followers first (by level, not by direction). Then take runs
   of 4 or more consecutive intervals inside `click_interval_ms`, with interval ratios within ±5 %. Contamination is
   estimated by running the same run-finder on the null test's time-jittered table, which avoids circularity. Fit the
   gap slope only if the anchors span 50 ms or more; otherwise use the baseline-scaled fallback.
3. **Level, spectrum and timing anchors, selected by direction only**: pairs reliable on all channels and matched on
   every channel.
4. **Bounds per parameter** around the baseline-scaled fallbacks; probabilities in [0.05, 0.995] and monotone. Below
   the minimum number of anchors, fall back per cue. Write `work/calibration.json` and `work/calibration.md`.
5. The null test then sets the acceptance threshold.

## D. Synthetic audio regression (scenario design: lead; implementation: Sonnet)

1. **`src/pool_sim.jl`, backward-compatible extensions.**
   - First record a **realism-on N = 3 fingerprint**: the existing fingerprint covers only the default path.
   - Then add:
     - any N (`rx` 3×N, N-column output; the D3 5-column layout by keyword);
     - a `sources=` keyword for scripted sources, which reproduces `random_source` when not given;
     - a train index per click;
     - an impulsive **clutter** process (random transients, directions and levels; off by default and drawing no
       random numbers when off);
     - full-scale units.
   - Open water = `Pool(refl_wall=0)`; no new environment type is needed.
2. **Realism material** (`regression/material/`), built once by a script that takes the source WAV and the feature
   table as arguments, with no stored paths:
   - about 100 real click templates, of which about 10 are used per scenario (memory: about 120 MB at N = 8 with all
     of them);
   - a per-channel noise spectrum;
   - **D3 feature-table statistics**: xcorr per channel, usable share, followers, detections per second, level
     quartiles, interval histogram, `false noise` share. T4 is gated on these.
3. **`regression/make_scenarios.jl`**:
   - **simulate**: fixed seed;
   - **detect**: `detect_impulse` with explicit `ref_channel`, `dist=77`, `band_pass`, `threshold=nothing`, ratio 9,
     `return_datafilt=false`, `res_dir=nothing`, then write the labels with `audacity_label`. No device globals are
     needed;
   - **features**: `extract_click_features` on all channels, with `max_tdoa_s` ≥ aperture / c and band edges
     suited to the sample rate;
   - **truth**: match the feature `peak_time_s` to the arrivals, each shifted by the reference sensor's dominant
     scattering tap (`sim.responses`), because ±0.1 ms fails otherwise; clutter gets its own label;
   - **output**: `features.csv.gz`, `detections__audacity.txt`, `truth.csv`, `params.toml`. Record the Julia version.
4. **Scenarios** (fixed seeds, scripted sources, **one source script reused for N = 2, 3, 4, 8**, so that the
   comparison by sensor count compares arrays, not scenes):
   - D3-like two animals;
   - close copies 0.5-0.8 ms (array depth 1.5 m, source depth 1 m, range 3 m, slow motion);
   - a masked burst at least 15 dB below a loud slow train;
   - interleaved trains with TDOAs at least 3 samples apart (the A04 situation);
   - open water;
   - clutter only;
   - plus 2-3 scenarios of 60 s or more, generated on demand, for calibration (short ones would test only the
     fallbacks).
5. **Scorer** (`scripts/score_truth.py`, wave 2):
   - right / wrong / missed per emitted click;
   - arrival choice;
   - pair F1;
   - click precision;
   - false trains on clutter only;
   - unit tests on toy labellings.
6. **Runner** (`regression/run_regression.py` with a pytest wrapper):
   - **Level A** (Python, cached): every scenario; preset mode on 3-sensor scenarios against golden md5s made with the
     3e4f7eb scripts (old = new without D3 data); auto mode against golden metric floors, set only after T6.
   - **Level B** (Julia): regenerate the scenarios and compare **statistically** with the cache (RNG and FFTW streams
     are not stable across versions).
   - **Level C** (real data, optional): the D3 exactness gate (B8), with paths given as arguments.
7. **Evals** rebuilt on cached scenarios: the scaffold copies the files, and no paths are stored. Cases: a generic
   4-sensor open-water job, the copies-as-trains decision, and a missing feature table.

## E. Skill and documents (Sonnet drafts, lead finalises SKILL.md)

- `SKILL.md`, a scenario-driven procedure:
  1. decisions;
  2. choose a preset and fill the scenario facts (checklist: where each one comes from);
  3. input check;
  4. calibrate and run the null test (auto presets);
  5. run;
  6. readings;
  7. check;
  8. report.
- `references/method.md` and `references/feature_table.md` generalised (any channels, `max_tdoa_s`, band edges, the
  detector). New `references/parameters.md` and `regression/README.md`. `findings.md` keeps D3 as provenance, by name
  only.
- The outer `README.md` and `clicktrain-annotation-eval.md` are updated. **No dataset paths anywhere.**

## Work split and waves

| Wave | Lead (Opus) | Sonnet agent (high) |
|---|---|---|
| W1 | T1: params schema (TOML) + any-N pipeline + exactness gate (A, B) | T3: `pool_sim.jl` extensions + fingerprints + tests (D1) |
| W2 | T2: scenario scripts (design spec, D4); start T6 by counting anchors on D3 | T4: material + `make_scenarios.jl` + truth (D2-D3); T5: scorer + unit tests (D5) |
| W3 | T6: `calibrate.py` + validation (C) | T7: runner Levels A-C (D6); auto golden values after T6 |
| W4 | finalise SKILL.md; review | T8: documents, parameter-key test, evals (D7, E) |
| W5 | T9: Haiku runs + viewer (skill-creator) | – |

The lead reviews every `DONE:` and makes all commits (explicit paths, small; never the pending `docs/error.log`,
`.CondaPkg/meta`, `src/run_hydromoth.jl`, `src/run_syncVid.jl`, `.gitignore` or untracked `scripts/*`). After approval,
this plan is copied to `reviews/plans/` (plus `_v0` = the first draft) before the first edit.

## Acceptance criteria

- **T1**:
  - the exactness gate passes: md5s, null test and intermediate arrays;
  - in generic mode, permuting the non-reference channels keeps click F1 ≥ 0.99;
  - the loader rejects unknown keys and wrong types.
- **T3**:
  - existing tests and the new realism-on fingerprint pass;
  - at N = 2, 4 and 8, the measured TDOAs are within 0.2 samples of the geometry (realism off);
  - `sources=` reproduces `random_source`;
  - clutter off draws no random numbers.
- **T4**:
  - at least 95 % of detections matched to an arrival or to clutter;
  - copy lags of 0.5-0.8 ms on at least 80 % of copy clicks;
  - the masked burst at least 15 dB down;
  - interleaved TDOAs at least 3 samples apart;
  - D3-like statistics within tolerance of the material;
  - cache ≤ 10 MB, generation ≤ 30 min.
- **T5**: perfect labels score 1; fragmentation and arrival swaps are reported correctly.
- **T6**:
  - fitted values within ±25 % of statistics computed from the synthetic truth;
  - a perturbed scenario (TDOA noise ×2, timing jitter ×2) moves the parameters the right way;
  - **auto mode on D3 against light: click and pair F1 ≥ 0.9**, with the listener share reported with a paired
    bootstrap (it cannot separate 0.58 from 0.61);
  - auto ≥ preset − 0.02 on D3-like scenarios.
- **T7**: Level A runs in ≤ 5 min, and Level B is statistically consistent.
- **T8**:
  - `rg '/media|/home|anas2'` finds nothing in the improvements folder;
  - every parameter key is documented;
  - skill-creator `quick_validate` passes.
- **T9**: Haiku runs pass the eval assertions.

## Verification (end to end)

1. Level C on D3, with paths as arguments: byte-identical labels and the same null test.
2. Level A: the scenario table by sensor count (2, 3, 4, 8) and environment, with right train / wrong / missed /
   false trains, preset against auto.
3. The calibration report on D3, set against light's hand values, and on the long synthetic scenarios, set against the
   truth statistics.
4. `julia --project=. test/test_pool_sim.jl` passes.
5. Haiku eval runs on the synthetic cases, with the review page.

## Risks

- **Byte drift**: operation order, literals and the intermediate-array gate (B2, B8).
- **Too few or contaminated anchors**: removing followers, the jittered-null contamination estimate, per-cue
  fallbacks, long scenarios.
- **Synthetic realism**: real templates, the D3 statistics gate and the clutter process.
- **2-sensor arrays**: one TDOA leaves a cone of ambiguity; accuracy is reported as measured.
- **Julia reproducibility across versions**: Level B is statistical, and the cache is the reference.
