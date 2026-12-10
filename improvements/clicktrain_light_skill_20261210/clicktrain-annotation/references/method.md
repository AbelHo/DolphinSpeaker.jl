# Method: how the scripts label click trains

The "light" method, written by a Claude Fable agent (`clicktrain-light-1112a`, 2026-11-12) from the feature table
alone, for the D3 recording `Two-way_2males_06_10_2025/New_device_short` (135,200 detections). The scripts in
`scripts/` are that agent's code, made config-driven; on that recording they reproduce its two label files byte for
byte. Read this file when you need to explain how a label was made, or to judge whether the method suits a new
recording. You do not need it to run the pipeline.

## Contents

1. The idea
2. What it uses from the feature table
3. Stage 1: evidence that two detections are the same path
4. Stage 1: chains by dynamic programming
5. Stage 1b: slow pass
6. Stage 3: splits and joins
7. Stage 3: echo families
8. Stage 3: acceptance
9. Stage 3: finishing
10. Labels and tags
11. Parameters
12. What was tuned on the D3 recording, and what to check elsewhere

## 1. The idea

A click train is one animal's clicks arriving by one path: regular in time, steady in direction, level and spectrum.
The method scores every pair of detections for "same path versus chance", finds the best-scoring regular chains
globally (dynamic programming that allows missed clicks), then sorts out which chains are delayed copies (echoes) of
others, accepts the chains whose evidence beats what chance produces, and fills small gaps. Direction (TDOA) is the
strongest cue; timing alone carries trains only when it is better than anything a time-jitter null test produced.

## 2. What it uses from the feature table

Per detection: `peak_time_s`; the peak-to-peak level on the reference channel and the two TDOA channels
(`pp_db_ch<ref>`, `pp_db_ch<a>`, `pp_db_ch<b>`); the TDOA and correlation of the two channels against the reference
(`tdoa_ch<a>_smp`, `xcorr_ch<a>`, ...); the band powers `bp_*` (spectrum shape); `dur_10db_us` (tonal test);
`centroid_khz` (fragment joins); `pp_db` (review lists). Internally the reference is called "5" and the TDOA channels
"3" and "4", as on the D3 device. TDOAs are converted to samples at 192 kHz, the scale the tolerances were set in.

A TDOA is treated as unreliable when it sits at the edge of the ±0.15 ms lag search (|TDOA| ≥ 28.9 samples: the
correlation failed), or, on an equilateral array, when the pair (td3, td4) lies outside the physically possible
ellipse (td3² − td3·td4 + td4²)/(0.75·maxT²) > 1.3. Its xcorr is then capped at 0.35 (or set to 0 at the edge).

## 3. Stage 1: evidence that two detections are the same path (`tracker.feat_llr`)

Every ordered pair of detections 1-250 ms apart gets a log-likelihood ratio (LLR), the sum of four terms. The
numbers were calibrated on direction-matched consecutive detections of the D3 recording (light's `explore07.py`,
`explore08.py`):

| Cue | Inside one train | Random pairs | LLR term |
|---|---|---|---|
| Direction, per TDOA channel | 0.1-0.3 samples from click to click when xcorr ≥ 0.6 (96-100 % within 0.6) | 2-5 % within 0.6 samples per channel | tolerance 0.6 + 0.015·gap_ms samples (≤ 2.5); P(match \| same path) from the pair's lower xcorr (0.30 below 0.3 ... 0.99 above 0.8); chance 0.04·tol/0.6. Within tol: log(P/chance); beyond 2·tol: log((1−P)/(1−chance)), floor −3.5; linear in between |
| Level (mean of the three channels) | median change 0.6-0.7 dB up to 16 ms gaps, 1.2 dB at 40-60 ms | 1.4 dB and more | Laplace mixture with scale 0.8·f dB, f growing from 1 (gaps ≤ 16 ms) to 3; clipped to [−4, 2] |
| Channel level pattern (each channel minus the mean) | 0.5 dB | 1.4 dB | 1.5 − 1.5·pattern/√f, clipped to [−2.5, 1.2] |
| Band-spectrum shape (bands normalised to their maximum, −25 dB floor, lowest band dropped) | 1.4 dB rms | 4.6 dB rms | 1.55 − 0.55·rms/√f, clipped to [−2.5, 1.2] |

Pairs with a total below −2 are dropped. A pair i→j is **blocked** when a detection between them has an LLR of at
least 4.5 with both i and j: a chain may not skip a click that clearly belongs to it (this stops chains locking onto
every second click).

## 4. Stage 1: chains by dynamic programming (`tracker.run_dp`)

A chain's score is the sum of its pair LLRs plus a timing LLR for every pair of consecutive intervals:

- the next interval d2 is compared with the base interval (the previous one divided by its number of missed clicks):
  ρ = log(d2 / ((m+1)·base)), with m = 0, 1 or 2 missed clicks;
- gates |ρ| ≤ 0.4, 0.2, 0.15 for m = 0, 1, 2, and penalties 0, 1.6, 3.2;
- spread σ = 0.04 for intervals up to 5 ms, rising to 0.08 at 20 ms and 0.12 from 50 ms (×1.2 with missed clicks);
  density 0.9·N(0, σ) + 0.1·N(0, 3σ);
- the chance term is the local rate λ of detections within ±50 ms that are at least as loud (own level − 3 dB):
  timing LLR = log(density / (λ·d2)) − penalty. Dense, loud passages therefore need more evidence per link.

A link is only taken when its own LLR (pair + timing) is ≥ 0: a chain may not bridge two trains through one junk
detection. The best chain of a segment (segments are split at gaps > 250 ms) is extracted while its score is ≥ 8, its
detections are removed, and the search is repeated.

## 5. Stage 1b: slow pass (`slowpass.py`)

The same search on the detections left unchained, for intervals of 30-500 ms, with only positive-evidence pairs
(pair LLR ≥ 1, which in practice means matching direction), loose timing (σ = 0.3, gate |ρ| ≤ 0.75) and no
missed-click states. It finds slow, irregular clicking.

## 6. Stage 3: splits and joins (`stage3.py`)

- **Split at direction jumps.** The DP compares neighbours only, so it can hop between two overlapping trains through
  one or two clicks with corrupted TDOA. A chain is cut where the median TDOA of 5 reliable clicks (xcorr ≥ 0.6)
  before and after jumps by ≥ 3 samples, both sides tight, **and** the other channel confirms (moves ≥ 2 samples, or
  has no reliable values and the jumping channel has xcorr ≥ 0.7). A jump on one channel alone is a cross-correlation
  cycle slip, not a new direction (cutting on one channel cut a clean 450-click burst into five).
- **Join fragments.** Chain B continues chain A when the gap is between half an interval and 6.5 intervals, the
  intervals match (ratio within e^0.4, or a factor 2 off where one end lost every other click), levels within 6 dB,
  and direction agrees on at least one channel (tolerance 1.2 + 0.015·gap_ms samples, ≤ 3). Without usable direction
  the rule is stricter (interval within e^0.2, level within 4 dB, at most ~4.5 missed clicks). Among candidates the
  one falling on the train's own click grid wins.

## 7. Stage 3: echo families (`families.py`, `stage3.resolve`)

Chain B is a **delayed copy** of chain A when B's clicks follow A's clicks (the k-th preceding one, k ≤ 8, so the
delay may exceed the interval) by a delay of 0.3-30 ms that changes smoothly: runs of ≥ 4 consecutive clicks whose
delay steps stay under min(0.25 ms, 2 % of the interval) plus a drift of 6 ms/s, covering ≥ 60 % of the clicks in the
common span (either way). Unrelated trains (another animal, another interval) do not keep a smooth delay.

Which chain is the early one: more matched clicks (by 2+), else the smaller delay residual, else the one ≥ 2 dB
louder, else the one giving the smaller delay. Then:

- if the earlier paths together accompany ≥ 50 % of the later chain's clicks, the **earlier path is the train** and
  the later chain's clicks in its span become `false echo`;
- otherwise the later chain is the complete path and the train; the earlier, sparse arrivals become
  `false multipath`.

This is the **first-arrival rule**: in a cluster of arrivals the first consistently detected one is the click, even
when a later one is louder (by up to ~18 dB on D3). Rounds repeat (up to 5) because joined chains reveal new
relations. Chains linked as family members are recorded; that is the strongest acceptance evidence.

## 8. Stage 3: acceptance

Each candidate (after removing echo/multipath clicks; at least `min_train_clicks`, default 5) is accepted on the first
of these that holds, recorded in `work/trains_debug.csv`, column `why`:

1. `family`: at least max(5, 30 %) of its clicks are in an echo family with ≥ 5 matched clicks;
2. `direction`: direction support on ≥ 50 % of its links (|ΔTDOA| within tolerance on a channel whose pair xcorr is
   ≥ 0.5);
3. `timing`: the timing-evidence sum (DP score minus the pair-feature part) ≥ `accept_timing_threshold` (3.0). On D3
   a null test (all times jittered by ±20 ms, the tracker rerun) gave 1,200 chance chains of 5+ clicks without
   direction support; 2 of them reached 3.0 (maximum 3.27, 99th percentile 0.91);
4. `regular`: n ≥ 8 with 85 % regular intervals, or n ≥ 12 with 70 %, or very even spacing (90 % of interval ratios
   within 4 % with 6+ clicks, all within 2 % with 5).

An accepted chain whose median `dur_10db_us` is ≥ 300 µs is `false tonal` (a narrowband sound, not an impulse).
A chain that fails all four is `false weak`.

## 9. Stage 3: finishing

- **Fill missed clicks** (up to 4 rounds, with joins and echo rounds in between): for gaps of 1.6-6 local intervals,
  take a free detection (not a train click, echo or multipath) within ±12 % of the expected time, within 8 dB of the
  neighbours, not contradicting both neighbours (pair LLR ≥ −4.5 with at least one). 2,113 clicks were added on D3.
- **Tidy**: two train clicks closer than 0.4 of the local interval are two arrivals of one click; drop the one whose
  removal leaves the more regular spacing (`false echo`; 150 on D3). Cut at gaps longer than 7 local intervals;
  pieces under the minimum size become `false weak`.
- **Unchained followers**: an unchained detection within 3 ms after a −75 dB train click (growing to 30 ms after a
  −50 dB one: 3 + 1.1·(level + 75) ms), or within 2 ms after any detection at least 3 dB louder, is `false echo`.
  This is a proximity rule, not proof.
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
| `false burst` | (reading_bursts_as_false only) a click of a train with a median interval under 5 ms |

## 11. Parameters

| Parameter | Value | Where | Role |
|---|---|---|---|
| intervals considered | 1-250 ms | tracker `DMIN`, `DMAX` | pair search range; segments split at gaps > 250 ms |
| pair prune | −2 | `F_PRUNE` | drop pairs with less evidence |
| block threshold | 4.5 | `B_THR` | no skipping a click that matches both neighbours |
| link minimum | 0 | `LINK_MIN` | every link needs positive evidence |
| chain minimum score | 8 | `T_MIN` | extraction stops below this |
| slow pass | 30-500 ms, pair LLR ≥ 1, σ 0.3, gate 0.75 | slowpass | slow clicking |
| echo delay | 0.3-30 ms, step ≤ min(0.25 ms, 2 % ICI) + 6 ms/s | families | delayed-copy test |
| earlier path is the train if it covers | ≥ 50 % | stage3 `COV_MAIN` | first-arrival rule |
| minimum train size | 5 | config `min_train_clicks` | |
| timing acceptance | 3.0 | config `accept_timing_threshold` | from the null test |
| tonal | median dur_10db ≥ 300 µs | stage3 | |
| fill | gaps 1.6-6 intervals, ±12 %, ±8 dB | stage3 `fill_missing` | |
| cut | gaps > 7 local intervals | stage3 `clean_train` | |
| physical TDOA limit | 22.4 samples at 192 kHz (0.18 m triangle) | config `max_tdoa_samples` | ellipse test |

Do not change the constants in the scripts: they were set together, and the reproduction of the original labels is
the check that the pipeline is intact. Only the config values above are meant to change between recordings.

## 12. What was tuned on the D3 recording, and what to check elsewhere

Tuned on D3 (192 kHz, ch5 reference, ch3/ch4 in a 0.18 m equilateral triangle, a pool with strong multipath): the LLR
constants of section 3, the timing spreads of section 4, and the acceptance threshold. On another recording:

- **Same device and setting** (more D3 recordings): use as is.
- **Other sample rate**: set `sample_rate_hz`; TDOAs are rescaled automatically. The band-power columns may differ
  in number, which the spectrum term tolerates.
- **Other array**: set `max_tdoa_samples` (spacing / sound speed × sample rate) and, unless it is an equilateral
  triangle with the reference at a corner, `"equilateral_array": false`. The method needs exactly two TDOA channels.
- **Other species or site**: run `null_test.py`. If it recommends a threshold well above 3 (say 5 or more), chance
  chains are stronger there, which means the cue statistics differ from D3: report it, and have a person check a
  sample of trains by ear before relying on the timing-only trains.
