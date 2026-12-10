# Plan: a generic click-train skill (any array of 2+ sensors, auto-tuned, synthetic audio regression)

## Context

The `clicktrain-annotation` skill (`improvements/clicktrain_light_skill_20261210/`, commits 716925d and 3e4f7eb)
packages the "light" method: on the D3 recording it reproduces light's labels byte for byte, and two Claude Haiku agents
ran it correctly. But it only works for that setup:

- exactly 3 sensors (a reference plus two TDOA channels) and an equilateral-triangle array;
- constants hand-tuned by light on one pool recording (direction, level and spectrum statistics, timing spreads, the
  1-250 ms interval range, 0.3-30 ms echo delays);
- D3 paths in SKILL.md, the documents and the test cases.

The user wants a skill and instruction set for **any new data**: any array with more than one hydrophone or
microphone, no dataset paths, every tunable number exposed so the agent can set it from its scenario, automatic
tuning where possible, and synthetic data as the regression test.

Decided with the user (2026-12-10/11):
- support any number of sensors (2 or more) now, not 3 only;
- synthetic regression data at **audio level**: simulate multichannel audio, run the real detector and
  `extract_click_features`;
- presets: **D3 dolphin pool** (light, exact), **generic template**, **odontocete open water** (synthetic validation
  only);
- staffing: lead (Opus) for the core and all reviews, plus a fresh Sonnet herdr agent for the routine parts.

### Answers to the user's four questions

1. **3 channels or any number?** Go straight to any number. The channel-specific code sits in six places (pair
   evidence, data preparation, the direction-jump split, fragment joins, direction support at acceptance, and the
   review/profile scripts). With 2-D arrays (detections × channels), each "both channels" rule becomes "a majority of
   the reliable channels". For two TDOA channels that reduces exactly to light's rule, so D3 stays byte-identical
   (checked by the regression). Doing 3 channels first would mean a second refactor and a second validation later.
   The extra work for any N is a geometry check for arbitrary arrays, a fallback for 2-sensor arrays (one TDOA, so no
   second channel to confirm a jump), and tests at N = 2, 3, 4, 8.
2. **Does every dataset need tuning?** Three kinds of numbers:
   - **scenario facts**: geometry, sample rate, sound speed, species interval range, echo-delay range, burst limit,
     minimum train size, and the four decisions. The agent sets these from its scenario (preset + checklist);
     `profile_input.py` checks them against the data and suggests values;
   - **cue statistics**: how steady direction, level, spectrum and timing are inside a train compared with chance.
     These are **auto-calibrated by code** from each dataset (`calibrate.py`), automating what light did by hand
     (`explore07/08`);
   - **acceptance threshold**: auto, by the existing null test.

   The structural constants (in log-likelihood units: pruning, blocking, link minimum, extraction score, missed-click
   penalties) stay fixed but are exposed as "advanced". So nothing needs manual tuning beyond the scenario facts.
3. **All variables as parameters**: one commented `params.yaml` per job, copied from a preset (section A).
4. **Synthetic regression**: audio-level scenarios with known truth, cached so that the check runs in Python only
   (section D).

## A. Parameters (`params.yaml`, YAML with comments; PyYAML is the one new dependency)

Groups (defaults = light's values):
- `inputs`: features_csv, labels_txt, out_dir, audio (optional).
- `array`: sample_rate_hz, sound_speed_m_s, ref_channel, sensors (channel → position in metres), check
  (`plane_wave` | `equilateral_triangle` (D3, exact) | `none`), tdoa_search_edge (lag range of the feature extraction).
  The per-channel physical TDOA limit is derived from positions × sound speed × rate.
- `species`: click_interval_ms [1, 250], slow_interval_ms [30, 500], burst_max_interval_ms 5, min_train_clicks 5,
  tonal_min_duration_us 300.
- `environment`: echo_delay_ms [0.3, 30], echo_drift_ms_per_s 6, follower-echo windows (3 ms after −75 dB … 30 ms
  after −50 dB; 2 ms after a ≥ 3 dB louder detection), duplicate_arrival_ratio 0.4.
- `cues`: mode `preset` | `auto`; the preset numbers (TDOA tolerance base/slope/cap, P(match | xcorr) table, chance
  rate, level scale and gap growth, pattern and spectrum slopes, timing spreads, missed-click gates and penalties).
- `tracker`, `slowpass`, `cleanup` (jump size, confirmation, join gaps and tolerances), `families`
  (residual, coverage 0.6, earlier-path share 0.5), `acceptance` (timing threshold `auto` or a number; family,
  direction and regular rules), `finishing` (fill range, tolerance, level window, cut gap, rounds), `review`
  (close-copy lags and levels), `calibration` (anchor rules, minimum anchors, clamps), `null_test` (jitter, seed, share).
- `decisions`: arrival, bursts_are_trains, close_copies.

TDOA tolerances keep light's unit (samples at 192 kHz; comments give µs). For other rates the code rescales the TDOAs,
so the D3 values convert exactly. The loader (`common.load_params`) merges preset + defaults, validates (required
fields, ranges, channels present in the feature table) and writes `work/params_resolved.json`.

Presets (`assets/presets/`): `d3_dolphin_pool.yaml` (cues `preset`, triangle check: light byte-identical),
`generic.yaml` (cues `auto`, scenario fields marked REQUIRED with guidance), `odontocete_open_water.yaml` (cues
`auto`, wider echo delays, sparser followers; synthetic validation only). New `references/parameters.md`: every
parameter with meaning, unit, default, when to change, and how it is calibrated.

## B. Any number of sensors (lead)

- Data model: levels `LV[n, N]` and TDOA/xcorr `TD[n, K]`, `XE[n, K]` (K = N − 1, in the `array.sensors` order). The
  operation order of light's sums is kept, so the D3 floating-point results are identical.
- `tracker.feat_llr`: direction = the sum over K channels of the per-channel TDOA term (per-channel parameters);
  level and channel pattern over N channels; spectrum unchanged. Parameters are passed to numba as arrays.
- Geometry plausibility: per-channel limit and lag-search edge; with positions for 3+ sensors, a least-squares
  plane-wave fit (`|slowness| · c ≤ 1.3`, as light's ellipse); the triangle formula stays for D3 exactness.
- Rules generalised so that K = 2 gives light's rule exactly:
  - split at a jump on channel k confirmed by any other channel (K = 1: the high-xcorr rule);
  - join when direction agrees on at least max(1, ⌈comparable/2⌉) channels;
  - a link is direction-supported when at least max(1, ⌈reliable/2⌉) channels match.
- Constants that were species- or site-bound come from params (intervals, slow pass, echo delays, burst, tonal,
  followers, duplicate and fill/cut ratios).
- Scripts touched: `tracker.py`, `slowpass.py`, `chainstats.py`, `stage3.py`, `families.py` (delay range only),
  `review.py`, `profile_input.py`, `report.py`, `common.py`, `run_pipeline.sh` (new `calibrate` and `null_test` steps
  when `cues: auto` / threshold `auto`).
- Gate: the D3 preset reproduces light's two files byte for byte (Level C below) before anything else lands.

## C. Auto-calibration (`calibrate.py`, lead)

This automates light's `explore07/08` with **cross-cue anchors**: each cue is measured on pairs selected by the
other cues, to avoid circularity.
1. **Chance**: random pairs 5-50 detections apart → per-channel P(|ΔTDOA| ≤ tol), |ΔL|, pattern and spectrum change.
2. **Direction anchors (selected by timing only)**: runs of ≥ 4 consecutive intervals inside `click_interval_ms`
   with interval ratios within ±5 % → per channel and xcorr bin, P(|ΔTDOA| ≤ tol), corrected for chance
   contamination (mixture with the measured chance rate); tolerance growth with gap from pairs 1-4 clicks apart.
3. **Level, spectrum and timing anchors (selected by direction only)**: detections reliable on all channels
   (xcorr ≥ 0.6) linked to the next one matching within 0.5 samples on every channel → |ΔL| by gap (level scale),
   pattern and spectrum change (slopes), interval-ratio spread by interval (timing σ).
4. Fit **light's functional forms** (parametric, so the forms validated on D3 are kept); clamp each value to 0.5-3×
   its D3 value; fall back per cue to the preset value below a minimum number of anchors (e.g. 300). Write
   `work/calibration.json` and `work/calibration.md` (fitted against D3 values, anchor counts, fallbacks, warnings).
5. Then `null_test.py` sets the acceptance threshold (existing rule).

Calibrator check: run on D3, the fitted values should land near light's hand values; report the table. Auto-mode labels
on D3 are compared with light (click F1) and with the user's marks (right-train share; light: 0.61).

## D. Synthetic audio regression (Sonnet agent, lead reviews)

1. **`src/pool_sim.jl`, backward-compatible extensions** (edit in place; defaults reproduce today's output;
   `test/test_pool_sim.jl` fingerprint must pass): any number of sensors (`rx` 3×N, generic N-column output; D3
   5-column layout by keyword); an `OpenWater` environment (surface and bottom only); a train index per click.
2. **Realism material** (built once by a script that takes the source WAV and feature table as arguments; no stored
   paths): about 100 real click templates (101 samples) and a per-channel noise spectrum, saved in the skill's
   `regression/material/`. Noise = spectrum-shaped Gaussian plus the simulator's reverberation and scattering
   (round-4 calibration: A0 6000, hyd_scatter 0.7, reverb 0.1).
3. **`regression/make_scenarios.jl`**: per scenario, simulate (fixed seed) → `detect_impulse` on the reference
   channel (automatic threshold, device globals set for the simulated array) → `extract_click_features` (all
   channels; `max_tdoa_s` ≥ aperture / c) → truth by matching detections to the simulated arrivals at the reference
   sensor (within ±0.1 ms; the strongest arrival wins) → `features.csv.gz`, `detections__audacity.txt`,
   `truth.csv` (source, click, arrival order, train, kind), `scenario_params.yaml`.
4. **Scenarios** (8-15 s each, fixed seeds): D3 triangle two animals; D3 close copies (sources near the surface:
   0.3-1.5 ms surface echoes); D3 masked burst (a loud slow train over a weak burst); 2-sensor pair; 4-sensor
   tetrahedron; 8-sensor ring; open water with two animals; noise only.
5. **Scorer** (`scripts/score_truth.py`, Python, in the skill): per detection, against the truth:
   - right train, wrong train or missed, counted per emitted click (one credit per click, whichever arrival);
   - arrival choice reported separately;
   - pair F1 and click precision;
   - false trains in the noise-only scenario.
6. **Runner** (`regression/run_regression.py`; pytest wrapper):
   - Level A (Python only): pipeline on every cached scenario, in preset and auto mode; scores against
     `regression/golden.json` (floors = golden − tolerance), plus an md5 drift report;
   - Level B (Julia): regenerate the scenarios and compare with the cache (`--update` after review);
   - Level C (real data, optional): D3 byte-exact reproduction and null test 3.0, paths given as arguments.
7. **Evals** (skill-creator cases) rebuilt on cached scenarios (the scaffold copies the files; no paths): a generic
   4-sensor open-water job, the copies-as-trains decision, the missing feature table.

## E. Skill and documents

- `SKILL.md` as a scenario-driven procedure:
  1. decisions;
  2. choose a preset and fill the scenario facts (checklist: where to find each one);
  3. check the inputs (the profile validates and suggests);
  4. calibrate and run the null test (auto presets);
  5. run;
  6. readings;
  7. check;
  8. report.
- No dataset paths anywhere in the skill. `findings.md` keeps the D3 comparison as provenance (names, not paths).
- `references/method.md` and `references/feature_table.md` generalised (any channels; `max_tdoa_s` ≥ aperture / c;
  the detector). New `references/parameters.md`; `regression/README.md`.
- The outer `README.md` and `clicktrain-annotation-eval.md` updated.

## Work split and waves

| Task | Who (model, effort) | Needs | Delivers |
|---|---|---|---|
| T1 params, loader, presets | lead (Opus) | – | `params.yaml` presets, `common.load_params`, D3 preset |
| T2 any-N pipeline | lead (Opus) | T1 | B; Level C byte-exact |
| T3 `pool_sim.jl` any N, open water, train index | Sonnet (high) | – | back-compatible extensions + tests |
| T4 realism material + `make_scenarios.jl` + truth | Sonnet (high) | T3 | cached scenarios |
| T5 scorer + runner + golden | Sonnet (high) | T2, T4 | Level A/B/C runner |
| T6 `calibrate.py` + profile suggestions | lead (Opus) | T2, T4 | C, validated on synthetic and D3 |
| T7 SKILL.md, references, evals, README, path removal | Sonnet drafts, lead finalises | T1-T6 | E |
| T8 small-model runs (Haiku) and viewer | lead | T7 | iteration-2 results |

Waves: W1 {T1, T3} → W2 {T2, T4} → W3 {T5, T6} → W4 {T7} → W5 {T8}. The lead reviews every `DONE:` and does all commits
(explicit paths, small commits; never the pending `docs/error.log`, `.CondaPkg/meta`, `src/run_hydromoth.jl`,
`src/run_syncVid.jl`, `.gitignore` or untracked `scripts/*`).

## Verification

- **Level C**: with paths as arguments, the D3 preset reproduces light's md5s (`7f04107b…`, `4d144526…`) and the null
  test gives 3.0.
- **Level A**: every synthetic scenario passes its golden floors; a table of accuracy by sensor count (N = 2, 3, 4, 8)
  and environment, preset against auto.
- **Auto mode on D3**: the calibrated values sit near light's; right-train share against the user's 12 windows is at
  least 0.58 (light 0.61). If not, the D3 preset stays the recommendation for D3-like data and the gap is reported.
- `test/test_pool_sim.jl` passes (fingerprint unchanged).
- `rg -n '/media|/home' improvements/clicktrain_light_skill_20261210` finds nothing.
- skill-creator `quick_validate`; Haiku runs on the new eval cases, with the viewer.
- After approval: copy this plan to `reviews/plans/` (plus `_v0` if it changed) before the first edit.

## Risks

- **Byte-exactness after generalising**: keep the operation order, and run Level C first (T2 gate).
- **Calibration contamination in dense clutter**: chance correction, clamps, per-cue fallback, synthetic truth check.
- **Synthetic realism**: real templates, calibrated round-4 realism, and a comparison of feature statistics
  (followers %, xcorr, TDOA scatter) with D3.
- **2-sensor arrays**: one TDOA leaves a cone of ambiguity and more chance matches; the accuracy is reported, not
  hidden.
- **Generation runtime** (Julia compile, detection, features: minutes per scenario): cached; Level A runs in
  about 1-2 minutes.
