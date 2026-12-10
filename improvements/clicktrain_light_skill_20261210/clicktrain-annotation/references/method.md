# Method: how the scripts label click trains

Read this file when you need to explain how a label was made, or to judge whether the method suits a new
recording. You do not need it to run the pipeline. Every number below is a key of the job file
(`references/parameters.md`); the key is given in brackets where it matters.

**Where it comes from.** The "light" method was written by a Claude Fable agent (`clicktrain-light-1112a`,
2026-11-12) from the feature table alone, for the D3 recording `Two-way_2males_06_10_2025/New_device_short` (135,200
detections, three hydrophones in an equilateral 0.18 m triangle, a pool with strong multipath). The scripts in
`scripts/` are that agent's code, generalised to any array of 2 or more sensors and driven by one parameter file.
With the `d3_dolphin_pool` preset they reproduce its two label files byte for byte. The D3 numbers quoted below are
that recording's: they show what the cues look like, not what to expect elsewhere.

## Contents

1. The idea
2. What it uses from the feature table
3. Stage 1: evidence that two detections are the same path
4. Stage 1: chains by dynamic programming
5. Stage 1b: slow pass
6. Stage 3: splits and joins
7. Stage 3: echo families
8. Stage 3: acceptance, and the null test
9. Stage 3: finishing
10. Labels and tags
11. Any number of sensors: what changes and what reduces to light
12. Calibration
13. What was tuned on D3, and what to check elsewhere

## 1. The idea

A click train is one animal's clicks arriving by one path: regular in time, steady in direction, level and spectrum.
The method scores every pair of detections for "same path versus chance", finds the best-scoring regular chains
globally (dynamic programming that allows missed clicks), then sorts out which chains are delayed copies (echoes) of
others, accepts the chains whose evidence beats what chance produces, and fills small gaps. Direction (TDOA) is the
strongest cue; timing alone carries trains only when it is better than anything a time-jitter null test produced.

## 2. What it uses from the feature table

The array has N sensors: a reference channel (`array.ref_channel`) and K = N − 1 TDOA channels, in the order of
`[[array.sensors]]`. Per detection the method reads:

- `peak_time_s`, the click time;
- the peak-to-peak level of every sensor, `pp_db_ch<c>`. The level array is ordered [TDOA channels in the order
  given, then the reference] and summed left to right. The order matters for the last bit of the mean level: light
  summed `(L3 + L4 + L5)/3` with the reference last, and putting it first changes the mean in 22 % of D3 rows;
- per TDOA channel, the TDOA against the reference and its correlation, `tdoa_ch<c>_smp` and `xcorr_ch<c>`;
- the band powers `bp_*` (spectrum shape); `dur_10db_us` (tonal test); `centroid_khz` (fragment joins); `pp_db`
  (review lists).

TDOAs are converted to samples at 192 kHz, the scale the tolerances were set in. `references/feature_table.md` lists
the columns and how to make the table.

**Unreliable TDOAs.** A TDOA at the edge of the lag search (`array.lag_search_edge_samples`; 28.9 samples for D3's
±0.15 ms at 192 kHz) is a failed correlation: its xcorr is set to 0. A TDOA that is physically impossible gets its
xcorr capped at 0.35 (`features.implausible_xcorr_cap`). Which TDOAs are impossible depends on `array.check`:

- **pairwise** (generic, any array, near field too): |td_k| ≤ M_k + slack, and for every pair of TDOA channels
  |td_k − td_j| ≤ M_kj + slack, where M_k and M_kj are the largest physical delays (distance / sound speed) and the
  slack is one sample (`array.tdoa_slack_samples`). When a pair fails, only the less reliable of the two channels
  (lower xcorr) is capped. With 2 sensors only the first bound exists.
- **triangle** (light's rule, D3 only): for an equilateral triangle with the reference at a corner, the pair
  (td_a, td_b) must lie inside the ellipse (td_a² − td_a·td_b + td_b²)/(0.75·M²) ≤ 1.3; otherwise both channels are
  capped.

## 3. Stage 1: evidence that two detections are the same path (`tracker.feat_llr`)

Every ordered pair of detections within `species.click_interval_ms` (1-250 ms) gets a log-likelihood ratio (LLR),
the sum of four terms. The D3 columns show the statistics light calibrated the values on (direction-matched
consecutive detections of that recording):

| Cue | Inside one train (D3) | Random pairs (D3) | LLR term |
|---|---|---|---|
| Direction, per TDOA channel | 0.1-0.3 samples from click to click when xcorr ≥ 0.6 (96-100 % within 0.6) | 2-5 % within 0.6 samples per channel | tolerance tol = 0.6 + 0.015·gap_ms samples (≤ 2.5); P(match \| same path) from the pair's lower xcorr (0.30 below 0.3 ... 0.99 above 0.8); chance 0.04·tol/0.6. Within tol: log(P/chance); beyond 2·tol: log((1−P)/(1−chance)), floor −3.5; linear in between. The K channel terms are summed and the sum multiplied by the direction weight (section 11) |
| Level (mean of all N channels) | median change 0.6-0.7 dB up to 16 ms gaps, 1.2 dB at 40-60 ms | 1.4 dB and more | Laplace mixture with scale 0.8·f dB, f growing from 1 (gaps ≤ 16 ms) to 3; clipped to [−4, 2] |
| Channel level pattern (each channel minus the mean) | 0.5 dB | 1.4 dB | 1.5 − 1.5·pattern/√f, clipped to [−2.5, 1.2] |
| Band-spectrum shape (bands normalised to their maximum, −25 dB floor, lowest band dropped) | 1.4 dB rms | 4.6 dB rms | 1.55 − 0.55·rms/√f, clipped to [−2.5, 1.2] |

The numbers in the last column are the `[cues]` defaults (light's values). In generic mode the direction tolerances
and chance rate are scaled by each channel's baseline (section 11), and with `cues.mode = "auto"` the main ones are
fitted to the recording (section 12). Band columns that are empty in every row (bands above the Nyquist frequency,
which happens below 160 kHz sampling) are dropped.

Pairs with a total below −2 are dropped. A pair i→j is **blocked** when a detection between them has an LLR of at
least 4.5 with both i and j: a chain may not skip a click that clearly belongs to it (this stops chains locking onto
every second click).

## 4. Stage 1: chains by dynamic programming (`tracker.run_dp`)

A chain's score is the sum of its pair LLRs plus a timing LLR for every pair of consecutive intervals:

- the next interval d2 is compared with the base interval (the previous one divided by its number of missed clicks):
  ρ = log(d2 / ((m+1)·base)), with m = 0, 1 or 2 missed clicks;
- gates |ρ| ≤ 0.4, 0.2, 0.15 for m = 0, 1, 2, and penalties 0, 1.6, 3.2;
- spread σ = 0.04 for intervals up to 5 ms, rising to 0.08 at 20 ms and 0.12 from 50 ms (×1.2 with missed clicks,
  × `cues.timing_spread_factor`); density 0.9·N(0, σ) + 0.1·N(0, 3σ);
- the chance term is the local rate λ of detections within ±50 ms that are at least as loud (own level − 3 dB):
  timing LLR = log(density / (λ·d2)) − penalty. Dense, loud passages therefore need more evidence per link.

A link is only taken when its own LLR (pair + timing) is ≥ 0: a chain may not bridge two trains through one junk
detection. The best chain of a segment (segments are split at gaps longer than the longest click interval) is
extracted while its score is ≥ 8, its detections are removed, and the search is repeated.

## 5. Stage 1b: slow pass (`slowpass.py`)

The same search on the detections left unchained, for intervals of `species.slow_interval_ms` (30-500 ms), with only
positive-evidence pairs (pair LLR ≥ 1, which in practice means matching direction), loose timing (σ = 0.3, gate
|ρ| ≤ 0.75) and no missed-click states. It finds slow, irregular clicking.

## 6. Stage 3: splits and joins (`stage3.py`)

- **Split at direction jumps.** The DP compares neighbours only, so it can hop between two overlapping trains through
  one or two clicks with corrupted TDOA. A chain is cut where, on one channel, the median TDOA of 5 reliable clicks
  (xcorr ≥ 0.6) before and after jumps by ≥ 3 samples (scaled by the baseline in generic mode), both sides tight
  (median absolute deviation ≤ 1), **and a majority of the other channels confirm**: of the other channels with
  reliable values on both sides (comparable), at least ⌈comparable/2⌉ move by ≥ 2 samples. With no comparable
  channel, the jumping channel needs xcorr ≥ 0.7 on both sides. A jump on one channel alone is a cross-correlation
  cycle slip, not a new direction (cutting on one channel cut a clean 450-click burst on D3 into five).
- **Join fragments.** Chain B continues chain A when the gap is between half an interval and 6.5 intervals, the
  intervals match (ratio within e^0.4, or a factor 2 off where one end lost every other click), levels within 6 dB,
  and **direction agrees on a majority**: of the channels with reliable values at both ends (comparable), at least
  ⌈comparable/2⌉ match (tolerance 1.2 + 0.015·gap_ms samples, ≤ 3, scaled by the baseline in generic mode). When no
  channel matches, the intervals must also match without the factor-2 allowance. Without usable direction (no
  comparable channel) the rule is stricter: interval within e^0.2, level within 4 dB, at most ~4.5 missed clicks.
  Among candidates the one falling on the train's own click grid wins.

## 7. Stage 3: echo families (`families.py`, `stage3.resolve`)

Chain B is a **delayed copy** of chain A when B's clicks follow A's clicks (the k-th preceding one, k ≤ 8, so the
delay may exceed the interval) by a delay within `environment.echo_delay_ms` (0.3-30 ms) that changes smoothly: runs
of ≥ 4 consecutive clicks whose delay steps stay under min(0.25 ms, 2 % of the interval) plus a drift of 6 ms/s,
covering ≥ 60 % of the clicks in the common span (either way). Unrelated trains (another animal, another interval) do
not keep a smooth delay.

Which chain is the early one: more matched clicks (by 2+), else the smaller delay residual, else the one ≥ 2 dB
louder, else the one giving the smaller delay. Then:

- if the earlier paths together accompany ≥ 50 % of the later chain's clicks, the **earlier path is the train** and
  the later chain's clicks in its span become `false echo`;
- otherwise the later chain is the complete path and the train; the earlier, sparse arrivals become
  `false multipath`.

This is the **first-arrival rule**: in a cluster of arrivals the first consistently detected one is the click, even
when a later one is louder (by up to ~18 dB on D3). Rounds repeat (up to 5) because joined chains reveal new
relations. Chains linked as family members are recorded; that is the strongest acceptance evidence.

## 8. Stage 3: acceptance, and the null test

Each candidate (after removing echo/multipath clicks; at least `species.min_train_clicks`, default 5) is accepted on
the first of these that holds, recorded in `work/trains_debug.csv`, column `why`:

1. `family`: at least max(5, 30 %) of its clicks are in an echo family with ≥ 5 matched clicks;
2. `direction`: direction support on ≥ 50 % of its intervals. An interval (two consecutive clicks) is supported when
   at least max(1, ⌈reliable/2⌉) TDOA channels support it, where a channel is reliable there when both clicks have
   xcorr ≥ 0.5, and supports when it is reliable and its TDOA changed by at most the tolerance. With 2 TDOA channels
   this is light's rule: either channel supports;
3. `timing`: the timing-evidence sum (DP score minus the pair-feature part) ≥ `acceptance.timing_threshold`;
4. `regular`: n ≥ 8 with 85 % regular intervals, or n ≥ 12 with 70 %, or very even spacing (90 % of interval ratios
   within 4 % with 6+ clicks, all within 2 % with 5).

An accepted chain whose median `dur_10db_us` is ≥ 300 µs is `false tonal` (a narrowband sound, not an impulse). A
chain that fails all four is `false weak`.

**The null test** (`null_test.py`) sets the timing threshold when it is `"auto"`. It shifts every detection time by
a random U(−20, +20) ms (features kept, so real trains are destroyed but the detection density and features stay),
reruns the stage-1 tracker, and looks at the chance chains of `min_train_clicks` or more clicks that have no
direction support. The threshold is the smallest 3.0 + k × 0.5 that at most 0.2 % of those chance chains reach. On
D3 it gave 1,200 chance chains; 2 of them reached 3.0 (maximum 3.27, 99th percentile 0.91), so the threshold is 3.0,
light's value. A recommendation of 5 or more means chance chains are strong on that recording: timing-only trains
(`review/02_low_evidence_trains`) then need a person to check them.

## 9. Stage 3: finishing

- **Fill missed clicks** (up to 4 rounds, with joins and echo rounds in between): for gaps of 1.6-6 local intervals,
  take a free detection (not a train click, echo or multipath) within ±12 % of the expected time, within 8 dB of the
  neighbours, not contradicting both neighbours (pair LLR ≥ −4.5 with at least one). 2,113 clicks were added on D3.
- **Tidy**: two train clicks closer than 0.4 of the local interval are two arrivals of one click; drop the one whose
  removal leaves the more regular spacing (`false echo`; 150 on D3). Cut at gaps longer than 7 local intervals;
  pieces under the minimum size become `false weak`.
- **Unchained followers**: an unchained detection within a window after a train click is `false echo`. The window is
  3 ms after a click at the reference level and grows by 1.1 ms per dB louder, up to 30 ms:
  3 + 1.1·(level − reference level) ms. The reference level is the median reference-channel level of all detections
  (`environment.follower_level_db = "auto"`); light used −75 dB, the median of D3. An unchained detection within 2 ms
  after any detection at least 3 dB louder is `false echo` too. This is a proximity rule, not proof.
- **Numbering**: trains are numbered by start time, `train_001`, `train_002`, ...

## 10. Labels and tags

| Label | Meaning |
|---|---|
| `train_NNN` | a click of train NNN (numbered by start time) |
| `false echo` | a later arrival of a click a train already has (member of a delayed copy, a duplicate arrival inside a train, or an unchained follower of a louder detection) |
| `false multipath` | an early, sparse arrival preceding a train's clicks by a constant delay |
| `false weak` | part of a regular-looking chain of 5+ detections that did not pass acceptance, or a piece shorter than the minimum after a cut |
| `false tonal` | part of a chain of long (≥ 300 µs), narrowband events |
| `false noise` | everything else: unchained, isolated, reverberation clutter |
| `false burst` | (bursts-as-false reading only) a click of a train with a median interval under 5 ms (`species.interval_classes_ms[0]`) |

## 11. Any number of sensors: what changes and what reduces to light

Light's code was written for two TDOA channels. The generalisation keeps every formula's form and changes only what
depends on the number of channels. Each rule reduces exactly to light's with K = 2, and the D3 preset reproduces
light's labels byte for byte.

| Part | Generic rule (K TDOA channels) | With K = 2 (light) |
|---|---|---|
| Levels | mean over all N channels, ordered [TDOA channels, reference] | (L3 + L4 + L5)/3 |
| Direction evidence | sum of the K channel terms × min(1, rank/K), rank = dimensions spanned by the baselines (1 line, 2 plane, 3 volume) | rank 2, K 2: weight 1 |
| Plausibility | pairwise bounds (`check = "pairwise"`) | the triangle ellipse (`check = "triangle"`, D3 preset) |
| Split confirmation | ⌈comparable/2⌉ of the other channels move | the one other channel moves |
| Join | ⌈comparable/2⌉ channels match | one channel matches |
| Direction support | max(1, ⌈reliable/2⌉) channels support | either channel supports |
| Baseline scaling | direction-change thresholds × M_k/22.4; chance rate × 22.4/M_k | off in the D3 preset (the values were built there) |
| Follower window | relative to the median detection level | −75 dB absolute |

**Why the direction weight.** The K TDOAs of one click are not independent pieces of evidence: they measure one
direction, which has at most 3 dimensions (2 for a planar array). A planar ring of 8 sensors has 7 TDOA channels and
rank 2; without the weight, one direction match would count about 3.5 times and swamp level, spectrum and timing.

**Why baseline scaling.** The tolerances measure how far the TDOA may move between clicks of one train. On a larger
array the same movement of the animal moves the TDOA more, and a chance detection is spread over a wider TDOA range.
So the direction-change thresholds (tolerance growth and cap, split jump and confirmation, join growth and cap) grow
with M_k/22.4, and the chance rate shrinks with it. The terms set by the TDOA estimate's noise (the tolerance base,
the spread of a still animal) do not scale.

**Two sensors.** One TDOA leaves a cone of directions: two animals on the same cone cannot be told apart by
direction. The method still runs (rank 1, weight 1); trains then rest more on level, spectrum and timing.

## 12. Calibration

With `cues.mode = "auto"`, `calibrate.py` (the `calibrate` step of `run_pipeline.sh`, before the tracker) measures
the cue statistics on the recording at hand. It automates what light did by hand on D3. Light's shapes, clips and
structural constants stay; only these are fitted:

| Value | Fitted from | D3 (light's hand value) |
|---|---|---|
| `tdoa_tol_base`, per TDOA channel | `tol_per_median` (10) x the median TDOA change of reliable timing anchors | 0.59, 0.58 (0.6) |
| `tdoa_chance_rate`, per TDOA channel | share of chance pairs (both xcorr >= `support_xcorr`) within that tolerance | 0.039, 0.031 (0.04) |
| `xcorr_match_prob` | match share of the timing anchors per xcorr bin, pooled over channels, non-decreasing | 0.27 ... 0.995 (0.30 ... 0.99) |
| `level_scale_db` | maximum likelihood of light's level-change density on direction anchors | 0.56 (0.8) |
| `pattern_zero`, `spectrum_zero` | logistic fit, slope fixed, of direction anchors against chance pairs | 1.41, 2.11 (1.5, 1.55) |

Each cue is fitted on pairs chosen without that cue, so the fit does not confirm itself:

1. **Followers** (a quieter detection within the follower window after a louder one: echoes) are set aside, by
   level only.
2. **Timing anchors.** Among the remaining detections, consecutive pairs inside runs of at least 4 intervals within
   `click_interval_ms` whose ratios agree within 5 %. They fit the direction cues. The same run-finder on a
   time-jittered copy (the null test's jitter) estimates how many are chance: on D3 4 of 26,722; on the synthetic
   scenarios 98 % are true consecutive clicks.
3. **Direction anchors.** Each detection paired with the next one that matches it on every TDOA channel where both
   are reliable (both channels with 2 TDOA channels, at least half and at least 2 with more). They fit level,
   pattern and spectrum. Pairing each detection with the detections a few seconds later estimates how many are
   chance (D3: 0.3 %).
4. **Chance pairs.** Random pairs at least `min_separation_s` apart. calibration.md shows the chance rate at 1 s and
   10 s; on D3 they agree within 2 %.

The growth of the TDOA tolerance with the interval and its cap are not fitted: within a regular run the TDOA change
does not grow with the interval (D3: a median of about 0.04 samples from 5 to 40 ms), so the anchors say nothing about
the movement light's growth allows for over long gaps.

A cue keeps its fallback (the `[cues]` value, baseline-scaled) when it has fewer than `min_anchors` anchors (a
channel or xcorr bin: `min_bin_anchors`) or an anchor set more than 30 % chance. A fitted value is clipped to
`bounds_factor` around the fallback. `work/calibration.md` lists both.

**The timing spreads are measured but not applied.** The same direction anchors give a factor on light's timing
spreads; on D3 it came out at 0.39 (2.5x narrower). Applied, it raised the null-test threshold from 3.0 to 5.5 and
lowered both the agreement with light (click F1 0.91) and the share of clicks a listener put in the right train (0.58
against 0.61, paired bootstrap P = 0.95). On the synthetic scenarios the estimate was 1.2-2x off the truth. So
`calibration.fit_timing_spread` is off by default and the factor is only reported. It is meant for the opposite
case: clicks less regular than light's model (a measured factor of 1.5 or more, which calibration.md flags with a
TIMING HINT, or a species with fast-changing intervals). There a fit widens the spreads, so that real trains are not
cut, and the agent may turn it on (SKILL.md step 4).

**Validation.**
- *D3, auto mode against light:* click F1 0.936, pair F1 0.977, 1,255 trains against 1,204; threshold 3.0. The
  listener's right-train share (713 marked clicks, 12 windows) is 0.592 against light's 0.606 and the uncalibrated
  generic run's 0.590 (paired difference to light 0.014, 95 % interval -0.013 to 0.053): not separable.
- *Synthetic truth (the three 60 s scenarios, with feature-level noise added):* the same estimators on true
  consecutive clicks. Every applied value is within 25 % of the truth, except a channel with too few reliable
  anchors (its tolerance comes from the other channels) and the level scale at the floor of the fit's range on the
  jitter-free scenarios.
- *Perturbation:* doubling the TDOA, time and level noise roughly doubles the fitted tolerance base and level scale.
- *Regression scenarios:* auto mode stays within 0.007 of the preset on every D3-layout scenario.

**Limits.**
- On a recording with one or two animals (most synthetic scenarios), chance pairs at least 1 s apart are often
  clicks of the same animal, so the chance rate comes out high and is often clipped. With few sources, direction
  separates less, and that is true.
- On a short recording (under about a minute) the cues fall back. Check calibration.md before trusting a fit.

## 13. What was tuned on D3, and what to check elsewhere

Tuned on D3 (192 kHz, ch5 reference, ch3/ch4 in a 0.18 m equilateral triangle, a pool with strong multipath): the LLR
constants of section 3, the timing spreads of section 4, and the acceptance threshold. On another recording:

- **Same device and setting** (more D3 recordings): the `d3_dolphin_pool` preset, as is.
- **Another array**: the `generic` or `odontocete_open_water` preset with the array's positions; the TDOA limits,
  direction weight and baseline scaling follow from them, and calibration and the null test adapt the cues and the
  threshold. Read the input check's warnings: a disagreement between the physical TDOA limit and the observed TDOAs
  means a wrong position, channel, sample rate or sound speed.
- **Another sample rate**: set `array.sample_rate_hz` and `features.max_tdoa_ms`; TDOAs are rescaled automatically,
  and empty high bands are dropped.
- **Another species or site**: set the interval ranges and echo delays (SKILL.md step 2). If the null test
  recommends a threshold well above 3 (say 5 or more), chance chains are stronger there: report it, and have a person
  check a sample of the timing-only trains by ear before relying on them.
