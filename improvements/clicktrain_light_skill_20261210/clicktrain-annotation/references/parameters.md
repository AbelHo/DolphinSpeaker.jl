# Parameters: every key of the job file

One TOML file per job (`params.toml`) holds every number the method uses. Read this file when you set up a job for a
new device, site or species, or when the requester asks what a number means. `scripts/params.py` is the source of
truth: its `SCHEMA` lists every key with its type, default and a one-line meaning, and a test fails if a key there is
missing here.

## Contents

1. How a job file is read
2. One table per section, `[inputs]` to `[decisions]`, then `[calibration]`
3. Derived values
4. The "auto" values

## How a job file is read

```toml
preset = "generic"        # generic | odontocete_open_water | d3_dolphin_pool
[inputs]
features_csv = "detections__audacity__features.csv"
...
```

- Values come from three layers, each overriding the one before: the built-in defaults (the tables below), the preset
  (`assets/presets/<name>.toml`), the job file. The top-level key `preset` names the preset (default `generic`).
- An unknown section or key, a wrong type, or a `REQUIRED` value still missing stops the job with `PARAMS FAIL` and
  a message naming the key. This is on purpose: a misspelt key would otherwise be ignored silently.
- `python3 scripts/params.py <params.toml>` checks a file and writes every value used to `work/params_resolved.json`
  (`PARAMS OK`). `python3 scripts/params.py --template` prints every key with its default.
- Types: `float` (a number), `int`, `bool`, `str`, `floats` / `ints` (a list), `float|auto` (a number or `"auto"`),
  `floats|auto`, `choice:a|b` (one of the words), `sensors` (the `[[array.sensors]]` blocks).
- Units: times in ms unless the key says `_s` or `_us`; levels in dB as in the feature table; TDOAs in samples. Inside
  the method every TDOA is in samples at 192 kHz, the scale light built its tolerances in; `[array]` keys are at the
  recording's own rate and are converted.

**Which keys to set.** A new job sets the inputs and the scenario facts (marked "scenario fact" below; SKILL.md step 2
says where each comes from) and the decisions. With `cues.mode = "auto"` and `acceptance.timing_threshold = "auto"`
the cue values and the threshold are fitted to the recording. The rest are the method's structural constants:
leave them (marked "advanced: leave it"). They were set together on one recording, and changing one to fix a result
makes the labels incomparable with every other run.

**The presets.**

| Preset | For | What it sets |
|---|---|---|
| `generic` | any array of 2 or more sensors, any species and site | array facts REQUIRED; `cues.mode = "auto"`; `acceptance.timing_threshold = "auto"`; pairwise check; baseline scaling |
| `odontocete_open_water` | toothed whales in open water, compact array of 2+ hydrophones | as generic, plus sound speed 1500 m/s and echo delays 0.3-20 ms (surface and bottom only) |
| `d3_dolphin_pool` | the D3 device only (equilateral 0.18 m triangle, channels 3, 4, 5, reference 5, 192 kHz) | light's values, literally: positions, triangle check, limits 22.4 and 28.9, `cues.mode = "preset"`, threshold 3.0, follower level −75 dB. Reproduces light's labels byte for byte |

The preset cue values are valid only for D3-like 3-sensor arrays. Any other array uses `cues.mode = "auto"`.

## [inputs]

The two input files and where the outputs go. Set these in every job file.

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `features_csv` | `str` | REQUIRED | path | click feature table (one row per detection; references/feature_table.md) | every job | relative paths are relative to the parameter file | - |
| `labels_txt` | `str` | REQUIRED | path | the detection label file the feature table was made from (Audacity format) | every job | as above; profile_input.py checks that it lines up with the feature table | - |
| `out_dir` | `str` | "." | path | output folder (relative paths are relative to the parameter file) | rarely: keep the parameter file in the output folder and leave `.` | as above | - |
| `audio` | `str` | "" | path | the recording, only named in the notes (optional) | optional, for the notes only | the method never reads audio | - |
| `min_detections` | `int` | 200 | detections | the input check stops below this many detections (too few to calibrate or train) | lower it only to try a very short file; below a few hundred detections the calibration and the null test have too little to work with | - | - |

## [array]

The recording device. Every value here is a scenario fact the job file sets (the D3 preset fixes them for that device). TDOA values in this section are in samples at the recording's own rate.

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `sample_rate_hz` | `float` | REQUIRED | Hz | sample rate of the recording the feature table was made from | every new device: the rate of the file the feature table was made from | scenario fact | d3_dolphin_pool: 192000.0; generic: REQUIRED; odontocete_open_water: REQUIRED |
| `sound_speed_m_s` | `float` | REQUIRED | m/s | speed of sound (about 1480-1540 in water, 343 in air) | every new site: water 1480-1540 (from temperature and salinity, or a CTD), air 343 at 20 °C | scenario fact | d3_dolphin_pool: 1540.0; generic: REQUIRED; odontocete_open_water: 1500.0 |
| `ref_channel` | `int` | REQUIRED | channel | the feature table's reference channel (TDOAs are measured against it) | every new device: the `ref_channel` given to extract_click_features (usually the channel the detector ran on) | scenario fact | d3_dolphin_pool: 5; generic: REQUIRED; odontocete_open_water: REQUIRED |
| `sensors` | `sensors` | REQUIRED | channel, m | [[array.sensors]] channel = <number in the feature table>, position_m = [x, y, z]; at least 2 sensors, the reference among them | every new device: one block per sensor, its channel number in the feature table and its position; only distances between sensors matter, so any frame will do | scenario fact; the TDOA limits, the baseline rank and the direction weight are derived from it | d3_dolphin_pool: per device; generic: REQUIRED; odontocete_open_water: REQUIRED |
| `check` | `choice:pairwise\|triangle\|none` | "pairwise" | choice | TDOA plausibility check: pairwise physical limits (any array), triangle (light's rule for an equilateral 3-sensor array), none | `triangle` only for an equilateral 3-sensor array with the reference at a corner (the D3 device); `none` only to diagnose | - | d3_dolphin_pool: "triangle"; generic: "pairwise"; odontocete_open_water: "pairwise" |
| `max_tdoa_samples` | `floats\|auto` | "auto" | samples at the recording's rate | largest physical \|TDOA\| per TDOA channel in samples at the recording's rate; auto = from the positions and the sound speed | leave `auto`; give numbers only to reproduce a run that used other limits | auto: baseline length / sound speed x 192 kHz per TDOA channel (see Derived values) | d3_dolphin_pool: 22.4; generic: "auto"; odontocete_open_water: "auto" |
| `tdoa_slack_samples` | `float` | 1.0 | samples at the recording's rate | pairwise check: allowance beyond the physical limit (samples at the recording's rate) | raise it (2-3) if the input check reports many implausible TDOAs although the positions are right (sensor positions known only roughly) | - | - |
| `lag_search_edge_samples` | `float\|auto` | "auto" | samples at the recording's rate | \|TDOA\| at the edge of the feature extractor's lag search (a failed estimate); auto = ceil(features.max_tdoa_ms x rate) - 0.1 | leave `auto` when features.max_tdoa_ms is right | auto: ceil(features.max_tdoa_ms x rate) - 0.1 (see Derived values) | d3_dolphin_pool: 28.9; generic: "auto"; odontocete_open_water: "auto" |
| `scale_by_baseline` | `bool` | true | - | scale direction-change tolerances and chance rates by each channel's baseline (max TDOA) relative to the 22.4-sample array the values were built on | leave `true` for any array but the one the cue values were built on (the D3 preset sets `false`) | f_k = M_k / 22.4 per TDOA channel (see Derived values) | d3_dolphin_pool: false; generic: true; odontocete_open_water: true |

## [species]

Facts about the animal. The defaults suit dolphins (odontocetes) echolocating at 1-250 ms intervals.

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `click_interval_ms` | `floats` | [1.0, 250.0] | ms | shortest and longest interval between consecutive clicks of a train | per species: the shortest and longest interval inside one train (porpoises and bats: check the literature for the species and behaviour) | scenario fact; also the pair-search range of the tracker | odontocete_open_water: [1.0, 250.0] |
| `slow_pass` | `bool` | true | - | look for slow / irregular trains among the unchained detections | turn it off when slow, irregular clicking is not of interest | - | - |
| `slow_interval_ms` | `floats` | [30.0, 500.0] | ms | interval range of the slow pass | per species, when its slow clicking is slower than 250 ms | scenario fact | - |
| `min_train_clicks` | `int` | 5 | clicks | minimum clicks per train | decision 3 (the requester's minimum train size) | decision | - |
| `interval_classes_ms` | `floats` | [5.0, 100.0] | ms | report classes: burst below the first, slow above the second; the first is also the burst limit of the bursts-as-false reading | per species: where a burst ends and slow clicking starts | scenario fact; the first value is also the burst limit of the bursts-as-false reading | - |
| `tonal_min_duration_us` | `float` | 300.0 | µs | trains whose median 10-dB duration reaches this are tonal sounds, not clicks | only when the species' clicks are long (narrow-band porpoise clicks are about 100-150 µs, still below 300) | - | - |

## [environment]

Facts about the site: how long after a click its reflections arrive.

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `echo_delay_ms` | `floats` | [0.3, 30.0] | ms | shortest and longest delay of a later arrival (echo) after its click | per site: the shortest and longest delay of a reflection; open water about 2 x depth / sound speed for the surface echo, a pool up to the longest wall path (about 30 ms in a 20 m pool) | scenario fact | odontocete_open_water: [0.3, 20.0] |
| `echo_delay_step_ms` | `float` | 0.25 | ms | largest click-to-click change of an echo delay (2 % of the interval if smaller) | advanced: leave it | - | - |
| `echo_delay_drift_ms_per_s` | `float` | 6.0 | ms/s | largest drift of an echo delay along a train | raise it for fast animals near a reflector (the delay changes quickly) | - | - |
| `follower_window_ms` | `floats` | [3.0, 30.0] | ms | unchained detections this long after a train click are tagged echo: shortest window (quiet clicks) and longest (loud clicks) | per site: the longest echo tail after a loud click | - | - |
| `follower_ms_per_db` | `float` | 1.1 | ms/dB | growth of the follower window per dB of the click's reference level | advanced: leave it | - | - |
| `follower_level_db` | `float\|auto` | "auto" | dB (feature-table level) | reference level where the follower window is shortest; auto = median reference-channel level of all detections | leave `auto` | auto: median reference-channel level of all detections (light used -75 dB, close to that median on D3) | d3_dolphin_pool: -75.0 |
| `follower_louder_db` | `float` | 3.0 | dB | an unchained detection after a louder one (by this much) ... | advanced: leave it | - | - |
| `follower_louder_window_ms` | `float` | 2.0 | ms | ... within this time is tagged echo | raise it if the detector splits one click into several detections more than 2 ms apart | - | - |

## [features]

How the feature-table columns are read.

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `reliable_xcorr` | `float` | 0.6 | xcorr (0-1) | a channel's TDOA is reliable at or above this xcorr (splits, joins, input check) | advanced: leave it | - | - |
| `support_xcorr` | `float` | 0.5 | xcorr (0-1) | xcorr needed for a channel to count as direction support at acceptance | advanced: leave it | - | - |
| `implausible_xcorr_cap` | `float` | 0.35 | xcorr (0-1) | xcorr is capped at this when the TDOA fails the plausibility check | advanced: leave it | - | - |
| `skip_first_bands` | `int` | 1 | bands | band-power columns (bp_*) left out of the spectrum cue, lowest first | raise it when the lowest bands hold mostly noise (low-frequency flow or boat noise) | - | - |
| `spectrum_floor_db` | `float` | -25.0 | dB | band powers are taken relative to the strongest band and floored here | advanced: leave it | - | - |
| `max_tdoa_ms` | `float` | 0.15 | ms | lag-search range the feature extractor used (max_tdoa_s, in ms) | every new feature table: the `max_tdoa_s` given to extract_click_features, in ms | scenario fact; sets the lag-search edge (array.lag_search_edge_samples) | - |

## [cues]

How much each cue says about "same path" against chance. TDOA values in this section are in samples at 192 kHz (the scale the values were built in), whatever the recording's rate. With `mode = "auto"` the values marked calibrated are fitted to the recording; the values here are then the fallback for any cue with too few anchors. Keys marked advanced are structural constants of the method: change them only to study the method, never to make one recording look better.

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `mode` | `choice:preset\|auto` | "auto" | choice | preset = use the values below; auto = fit them to this recording (calibrate.py; the values below are the fallback for any cue with too few anchors) | `preset` only with the D3 preset (its values were built on that array); any other array: `auto` | auto: calibrate.py fits the cue values marked 'calibrated' below | d3_dolphin_pool: "preset"; generic: "auto"; odontocete_open_water: "auto" |
| `tdoa_tol_base` | `float` | 0.6 | samples at 192 kHz | TDOA tolerance between consecutive clicks (samples at 192 kHz) | let calibration set it | calibrated per TDOA channel (auto); fallback: this value | - |
| `tdoa_tol_growth_per_ms` | `float` | 0.015 | samples at 192 kHz per ms | growth of the TDOA tolerance per ms of interval (the animal moves) | advanced: leave it | scaled by f_k per channel when array.scale_by_baseline | - |
| `tdoa_tol_cap` | `float` | 2.5 | samples at 192 kHz | largest TDOA tolerance | advanced: leave it | scaled: max(tol base, cap x f_k) | - |
| `tdoa_chance_rate` | `float` | 0.04 | probability | chance that an unrelated detection matches within the base tolerance | let calibration set it | calibrated per TDOA channel (auto); fallback: this value / f_k | - |
| `tdoa_mismatch_floor` | `float` | -3.5 | log-likelihood | lowest log-likelihood of a TDOA mismatch (advanced) | advanced: leave it | - | - |
| `xcorr_edges` | `floats` | [0.3, 0.4, 0.5, 0.6, 0.7, 0.8] | xcorr (0-1) | xcorr bin edges of the match probability | advanced: leave it | - | - |
| `xcorr_match_prob` | `floats` | [0.3, 0.45, 0.68, 0.82, 0.92, 0.97, 0.99] | probability per xcorr bin | probability that the same path matches in TDOA, per xcorr bin (one more than the edges) | let calibration set it | calibrated (auto): pooled over channels, non-decreasing | - |
| `level_knee_ms` | `float` | 16.0 | ms | level and pattern tolerances start growing after this interval (advanced) | advanced: leave it | - | - |
| `level_growth_ms` | `float` | 40.0 | ms | ... by a factor 1 + (interval - knee) / this (advanced) | advanced: leave it | - | - |
| `level_growth_max` | `float` | 3.0 | factor | ... up to this factor (advanced) | advanced: leave it | - | - |
| `level_scale_db` | `float` | 0.8 | dB | typical change of the mean level between consecutive clicks of a train | let calibration set it | calibrated (auto) | - |
| `level_chance_db` | `float` | 12.0 | dB | width of the chance distribution of level changes | advanced: leave it | - | - |
| `level_llr_range` | `floats` | [-4.0, 2.0] | log-likelihood | clip of the level log-likelihood (advanced) | advanced: leave it | - | - |
| `pattern_zero` | `float` | 1.5 | log-likelihood | channel-pattern log-likelihood at no change | let calibration set it | calibrated (auto) | - |
| `pattern_slope` | `float` | 1.5 | log-likelihood per dB | its drop per dB of RMS pattern change | advanced: leave it | - | - |
| `pattern_llr_range` | `floats` | [-2.5, 1.2] | log-likelihood | clip of the pattern log-likelihood (advanced) | advanced: leave it | - | - |
| `spectrum_zero` | `float` | 1.55 | log-likelihood | band-spectrum log-likelihood at no change | let calibration set it | calibrated (auto) | - |
| `spectrum_slope` | `float` | 0.55 | log-likelihood per dB | its drop per dB of RMS band change | advanced: leave it | - | - |
| `spectrum_llr_range` | `floats` | [-2.5, 1.2] | log-likelihood | clip of the spectrum log-likelihood (advanced) | advanced: leave it | - | - |
| `timing_sigma_knots_ms` | `floats` | [5.0, 20.0, 50.0] | ms | interval knots of the timing spread | advanced: leave it | - | - |
| `timing_sigma` | `floats` | [0.04, 0.08, 0.12] | log(interval ratio) | spread of log(interval ratio) at the knots (linear between) | advanced: leave it | multiplied by timing_spread_factor | - |
| `timing_spread_factor` | `float` | 1.0 | factor | factor on the timing spreads | leave it | measured by the calibration and reported; applied only with calibration.fit_timing_spread = true | - |
| `missed_click_penalty` | `floats` | [1.6, 3.2] | log-likelihood | log-likelihood cost of one and of two missed clicks (advanced) | advanced: leave it | - | - |

## [tracker]

Stage 1: chains by dynamic programming (method.md sections 3-4).

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `prune_llr` | `float` | -2.0 | log-likelihood | pairs with a feature log-likelihood below this are dropped | advanced: leave it | - | - |
| `min_chain_score` | `float` | 8.0 | log-likelihood | chains are extracted while the best chain score is at least this | advanced: leave it | - | - |
| `block_llr` | `float` | 4.5 | log-likelihood | a pair is blocked when a detection between them matches both ends this well | advanced: leave it | - | - |
| `link_min_llr` | `float` | 0.0 | log-likelihood | a chain only grows by links whose own log-likelihood is at least this | advanced: leave it | - | - |
| `rate_half_window_ms` | `float` | 50.0 | ms | chance rate: detections within +- this ... | advanced: leave it | - | - |
| `rate_margin_db` | `float` | 3.0 | dB | ... that are at most this much quieter than the click | advanced: leave it | - | - |
| `direction_weight` | `float\|auto` | "auto" | factor | weight of the summed TDOA evidence; auto = min(1, rank of the sensor baselines / number of TDOA channels), so many sensors do not overcount direction | leave `auto` | auto: min(1, baseline rank / K) (see Derived values) | - |

## [slowpass]

Stage 1b: slow, irregular clicking among the unchained detections (method.md section 5).

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `prune_llr` | `float` | 1.0 | log-likelihood | only pairs with at least this feature evidence (in practice: matching direction) | advanced: leave it | - | - |
| `timing_sigma` | `float` | 0.3 | log(interval ratio) | spread of log(interval ratio) | advanced: leave it | - | - |
| `timing_gate` | `float` | 0.75 | log(interval ratio) | largest \|log(interval ratio)\| | advanced: leave it | - | - |
| `min_chain_score` | `float` | 8.0 | log-likelihood | chains are extracted while the best chain score is at least this | advanced: leave it | - | - |

## [cleanup]

Stage 3: splits at direction jumps and joins of fragments (method.md section 6). TDOA values in samples at 192 kHz.

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `split_window` | `int` | 5 | clicks | direction-jump split: reliable clicks compared on each side | advanced: leave it | - | - |
| `split_jump` | `float` | 3.0 | samples at 192 kHz | median TDOA jump that suggests a new direction (samples at 192 kHz) | advanced: leave it | scaled: max(jump x f_k, 2.5 x tol base) per channel | - |
| `split_confirm` | `float` | 2.0 | samples at 192 kHz | jump the other channels must confirm | advanced: leave it | scaled: max(confirm x f_k, 1.5 x tol base) per channel | - |
| `split_max_spread` | `float` | 1.0 | samples at 192 kHz | both sides must be tight: median absolute deviation at most this | advanced: leave it | - | - |
| `split_solo_xcorr` | `float` | 0.7 | xcorr (0-1) | without comparable other channels the jumping channel needs this xcorr | advanced: leave it | - | - |
| `merge_max_gap_ici` | `float` | 6.5 | intervals | fragments are joined across gaps of up to this many intervals | raise it if trains are cut by long pauses (fragmentation in the notes) | - | - |
| `merge_tol_base` | `float` | 1.2 | samples at 192 kHz | TDOA tolerance at a junction | advanced: leave it | - | - |
| `merge_tol_growth_per_ms` | `float` | 0.015 | samples at 192 kHz per ms | its growth per ms of gap | advanced: leave it | scaled by f_k per channel | - |
| `merge_tol_cap` | `float` | 3.0 | samples at 192 kHz | its largest value | advanced: leave it | scaled: max(merge tol base, cap x f_k) | - |
| `merge_max_level_diff_db` | `float` | 6.0 | dB | largest level difference at a junction | advanced: leave it | - | - |
| `merge_max_log_ici_ratio` | `float` | 0.4 | log(interval ratio) | largest \|log(interval ratio)\| at a junction | advanced: leave it | - | - |

## [families]

Stage 3: echo families (method.md section 7).

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `min_matched` | `int` | 4 | clicks | an echo relation needs at least this many matched clicks | advanced: leave it | - | - |
| `min_coverage` | `float` | 0.6 | share | ... covering at least this share of the overlapping clicks | advanced: leave it | - | - |
| `main_path_coverage` | `float` | 0.5 | share | an earlier path is the train when it accompanies this share of the later one | advanced: leave it | - | - |
| `family_min_matched` | `int` | 5 | clicks | relations with this many matched clicks mark a family (acceptance support) | advanced: leave it | - | - |
| `join_gap_ici` | `float` | 3.5 | intervals | parts of a family closer than this many intervals (+ delay) are joined | advanced: leave it | - | - |
| `rounds` | `int` | 5 | rounds | rounds of echo resolution and joining | advanced: leave it | - | - |

## [acceptance]

Stage 3: which chains become trains (method.md section 8).

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `timing_threshold` | `float\|auto` | "auto" | log-likelihood | timing-evidence sum that accepts a train without direction or family support; auto = the null test's recommendation (null_test.py) | leave `auto` on a new kind of recording; a number skips the null test (the D3 preset: 3.0) | auto: the null test's recommendation (see the auto values) | d3_dolphin_pool: 3.0; generic: "auto"; odontocete_open_water: "auto" |
| `direction_support_share` | `float` | 0.5 | share | share of a train's intervals with direction support for 'direction' | advanced: leave it | - | - |
| `family_min_clicks` | `int` | 5 | clicks | clicks in an echo family needed for 'family' ... | advanced: leave it | - | - |
| `family_min_share` | `float` | 0.3 | share | ... or this share of the train, whichever is larger | advanced: leave it | - | - |
| `regular_min_clicks` | `ints` | [8, 12] | clicks | 'regular': trains of at least these sizes ... | advanced: leave it | - | - |
| `regular_min_share` | `floats` | [0.85, 0.7] | share | ... with at least these shares of regular intervals | advanced: leave it | - | - |
| `even_max_log_ratio` | `float` | 0.04 | log(interval ratio) | 'regular' also: 90 % of interval ratios within this (5 clicks: half of it) | advanced: leave it | - | - |

## [finishing]

Stage 3: filling missed clicks, tidying and cutting (method.md section 9).

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `fill_max_missing` | `int` | 5 | clicks | missed clicks are filled in gaps of up to this many missing clicks | advanced: leave it | - | - |
| `fill_time_tol` | `float` | 0.12 | share of the interval | a filled detection lies within this share of the interval of the expected time | advanced: leave it | - | - |
| `fill_max_level_diff_db` | `float` | 8.0 | dB | ... within this level of its neighbours | advanced: leave it | - | - |
| `fill_min_llr` | `float` | -4.5 | log-likelihood | ... and matches at least one neighbour at least this well | advanced: leave it | - | - |
| `duplicate_ici_ratio` | `float` | 0.4 | share of the interval | two train clicks closer than this share of the interval: one is a duplicate arrival | advanced: leave it | - | - |
| `cut_gap_ici` | `float` | 7.0 | intervals | trains are cut at gaps longer than this many intervals | raise it if trains are cut by long pauses | - | - |
| `rounds` | `int` | 4 | rounds | rounds of filling, joining and echo resolution after acceptance | advanced: leave it | - | - |

## [review]

The close-copies list (review/01 and 06) and the copies-as-trains reading.

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `copy_lag_ms` | `floats` | [0.3, 1.5] | ms | close copies: lag range of a second sequence next to a train | per site and question: the lag range the requester means by 'close copies' (decision 4) | - | - |
| `copy_max_level_drop_db` | `float` | 8.0 | dB | close copies: at most this much quieter than the train | advanced: leave it | - | - |
| `copy_max_level_gain_db` | `float` | 6.0 | dB | close copies louder than this are listed as louder later arrivals | advanced: leave it | - | - |
| `copy_max_lag_iqr_ms` | `float` | 0.15 | ms | close copies: the lag must stay locked (IQR) | advanced: leave it | - | - |
| `copy_min_share` | `float` | 0.5 | share | close copies: share of the train's clicks with a copy | advanced: leave it | - | - |
| `copy_min_clicks` | `int` | 5 | clicks | close copies: at least this many copied clicks | advanced: leave it | - | - |

## [null_test]

The time-jitter null test that sets acceptance.timing_threshold when it is "auto" (method.md section 8).

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `jitter_ms` | `float` | 20.0 | ms | detection times are shifted by U(-jitter, +jitter) | keep it well above the longest click interval of a train's regular part and below the spacing of independent events; 20 ms suits 1-250 ms intervals | - | - |
| `seed` | `int` | 0 | - | random seed | never (results must be reproducible) | - | - |
| `base` | `float` | 3.0 | log-likelihood | smallest threshold recommended | advanced: leave it | also the fallback threshold when the null test has not run | - |
| `step` | `float` | 0.5 | log-likelihood | threshold step | advanced: leave it | - | - |
| `max_share` | `float` | 0.002 | share | share of chance chains (without direction support) allowed to reach the threshold | advanced: leave it | - | - |

## [decisions]

The four decisions settled with the requester (SKILL.md step 1). Decision 3 is species.min_train_clicks.

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `arrival` | `choice:first` | "first" | choice | which arrival of a click is labelled: the first one | only `first` exists (decision 1) | decision | - |
| `bursts_are_trains` | `bool` | true | - | burst pulses count as trains (false: a second reading labels them false burst) | decision 2 | decision | - |
| `close_copies` | `choice:echo\|train\|both` | "both" | choice | close copies: echo (default labels only), train (reading with copies as trains), both | decision 4 | decision | - |

## [calibration]

How `calibrate.py` fits the cue values when `cues.mode = "auto"` (the `calibrate` step of `run_pipeline.sh`, before
the tracker; method.md section 12). It writes `work/calibration.json`, which every later step reads, and
`work/calibration.md`, which lists the fitted values, the fallbacks and the values clipped to the bounds. The keys
below are advanced: the defaults were checked on the D3 pool recording and on the synthetic scenarios.

| Key | Type | Default | Unit | Meaning | When to change | Derived or calibrated | Presets |
|---|---|---|---|---|---|---|---|
| `min_separation_s` | `float` | 1.0 | s | chance pairs are detections at least this far apart (closer pairs often belong to one train) | advanced: leave it; calibration.md shows the chance rate at 1x and 10x this separation, and they should agree | - | - |
| `chance_pairs` | `int` | 300000 | pairs | number of random chance pairs drawn | advanced: leave it | - | - |
| `seed` | `int` | 0 | - | random seed of the chance pairs and the jittered table | never (results must be reproducible) | - | - |
| `run_ratio_tol` | `float` | 0.05 | ratio | timing anchors: consecutive intervals within this ratio of each other (0.05 = 5 %) | advanced: raise it a little for a species with very irregular intervals if calibration.md reports too few timing anchors | - | - |
| `run_min_intervals` | `int` | 4 | intervals | timing anchors: runs of at least this many regular intervals | advanced: leave it | - | - |
| `tol_per_median` | `float` | 10.0 | factor | TDOA tolerance base = this x the median TDOA change of reliable anchors (10 gives light's 0.6 on the recording the method was built on) | advanced: leave it | - | - |
| `min_anchors` | `int` | 200 | pairs | fewer anchors than this: the cue keeps its fallback value | advanced: leave it | - | - |
| `min_bin_anchors` | `int` | 50 | pairs | xcorr bins (and TDOA channels) with fewer anchors keep the fallback value | advanced: leave it | - | - |
| `bounds_factor` | `floats` | [0.25, 4.0] | factor | a fitted value is clipped to this factor range around its fallback | advanced: leave it; a clipped value is listed in calibration.md | - | - |
| `fit_timing_spread` | `bool` | false | - | also apply the fitted factor on the timing spreads (measured and reported either way) | off by default. Turn it on when the clicks are less regular than the timing model: calibration.md measures a factor of at least `timing_hint_factor` (it then prints a TIMING HINT), or the species or the requester says the intervals change fast (buzzes, approach phases). Keep it off when the measured factor is below 1: on the D3 recording (0.39) applying it raised the null-test threshold from 3.0 to 5.5 and lowered the listener's right-train share from 0.61 to 0.58. Rerun with `--from calibrate` after changing it, and say so in the report | - | - |
| `timing_hint_factor` | `float` | 1.5 | factor | calibration.md suggests turning fit_timing_spread on when the measured timing-spread factor is at least this | advanced: leave it | - | - |
| `prob_range` | `floats` | [0.05, 0.995] | probability | range of the fitted match probabilities | advanced: leave it | - | - |
| `max_contamination` | `float` | 0.3 | share | anchor sets estimated to hold more chance pairs than this are not used | advanced: leave it | - | - |

## Derived values

`params._derive` computes these from the scenario facts. They are in `work/params_resolved.json`, under `_d`, and
`notes.md` repeats the main ones ("Array" line). Below, K is the number of TDOA channels (sensors minus 1), M_k the
largest physical |TDOA| of channel k, f_k = M_k / 22.4 its baseline factor.

| Value (`_d`) | How it is computed | Used for |
|---|---|---|
| `tdoa_channels`, `K`, `N` | the sensors in the order given, without the reference; K = N − 1 | every per-channel array; column names (`common.columns`) |
| `tdoa_scale` | 192000 / sample_rate_hz | converts the feature table's TDOAs (samples at the recording's rate) to samples at 192 kHz |
| `max_tdoa_geometry` | per TDOA channel: distance to the reference / sound speed × 192000 | M_k when `array.max_tdoa_samples = "auto"` |
| `max_tdoa` | M_k: the geometry value, or `array.max_tdoa_samples` × tdoa_scale | plausibility check, baseline scaling, profile |
| `max_tdoa_pair` | per pair of TDOA channels: their distance / sound speed × 192000 | pairwise check of TDOA differences |
| `baseline_rank` | the number of independent directions the baselines span (1 for a line, 2 for a plane, 3 for a volume) | direction weight |
| `direction_weight` | min(1, rank / K), or `tracker.direction_weight` | weight of the summed TDOA evidence |
| `edge` | `array.lag_search_edge_samples` (or its auto value) × tdoa_scale | a TDOA at or beyond it is a failed estimate (xcorr set to 0) |
| `slack` | `array.tdoa_slack_samples` × tdoa_scale | pairwise check allowance |
| `triangle_maxt` | M_1 (triangle check only) | light's ellipse test |
| `ch_tol0`, `ch_grow`, `ch_cap`, `ch_crate` | per channel, from the `[cues]` TDOA values; with baseline scaling: growth × f_k, cap max(base, cap × f_k), chance rate / f_k | TDOA term of the pair evidence |
| `ch_jump`, `ch_conf` | with baseline scaling: max(split_jump × f_k, 2.5 × tol base), max(split_confirm × f_k, 1.5 × tol base) | direction-jump split |
| `ch_mgrow`, `ch_mcap` | with baseline scaling: merge growth × f_k, max(merge base, merge cap × f_k) | fragment joins |
| `dmin_s`, `dmax_s`, `slow_dmin_s`, `slow_dmax_s`, `echo_dmin_s`, `echo_dmax_s`, `echo_step_s`, `rate_half_s`, `louder_window_s`, `echo_drift` | the ms values in seconds (decimal-exact, so 0.3 ms is the same double as 0.0003) | stage code |
| `sig_knots`, `sig_vals`, `sig_steps` | the timing spreads and the steps between them | timing term |
| `cues_source`, `timing_threshold_source` | where the cue values and the threshold came from | notes.md |

**Why baseline scaling.** The direction thresholds were built on a 0.18 m array, where the largest TDOA is 22.4
samples at 192 kHz. On a larger array the same movement of the animal changes the TDOA more, and a chance detection
is spread over a wider TDOA range, so tolerances that measure "the direction moved" grow with f_k and the chance rate
shrinks with it. Noise terms (the tolerance base, the spreads of a still animal) do not scale: they are set by the
TDOA estimate's precision, not by the array.

## The "auto" values

| Key | Auto means | Why |
|---|---|---|
| `array.max_tdoa_samples` | M_k from the positions and the sound speed | one less number to get wrong; the input check compares it with the observed 99th percentile of reliable TDOAs and warns when they disagree |
| `array.lag_search_edge_samples` | ceil(features.max_tdoa_ms / 1000 × sample rate) − 0.1 | extract_click_features searches lags up to ±max_tdoa_s; a peak at the last lag means the correlation found no peak inside the range. On D3 (0.15 ms at 192 kHz) this gives 28.9, light's value |
| `environment.follower_level_db` | the median reference-channel level of all detections | the follower window is shortest at a typical level and grows for louder clicks; light's absolute −75 dB was the median of its recording (−75.6), and levels depend on gain and device |
| `tracker.direction_weight` | min(1, baseline rank / K) | with many sensors the TDOA terms of one direction are not independent: a planar ring of 8 sensors measures only 2 directions with 7 channels, and without the weight one match would count about 3.5 times |
| `acceptance.timing_threshold` | the null test's recommendation (`work/null_test.json`); before the null test has run, `null_test.base` | chance chains differ between recordings: their strength depends on detection density and how regular the clutter is. The null test shifts every detection by up to ±`null_test.jitter_ms`, reruns the tracker, and takes the smallest `base + k × step` that at most `max_share` of the chance chains without direction support reach |
| `cues.mode = "auto"` | cue values fitted per recording (calibrate.py); fallback per cue: the value in `[cues]`, baseline-scaled | see `[calibration]` |
