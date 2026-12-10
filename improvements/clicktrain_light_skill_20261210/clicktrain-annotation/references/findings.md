# What the comparison showed about this method

Two sources of evidence, read together:

- **One real recording, checked by ear** (sections 1-6). The comparison of five click-train annotations of the D3
  recording `Two-way_2males_06_10_2025/New_device_short` (135,200 detections, three hydrophones, a pool), December
  2026, with a human listener's marks in 12 windows (the comparison's `REPORT.md` and `GUIDELINE.md`, and
  `reviews/plans/clicktrain-comparison_2026-12-10.md` in the DolphinSpeaker.jl repository). These numbers are
  provenance: they come from one recording, one array and one listener, and they are what to quote when the requester
  asks how the method compares with other annotators.
- **Synthetic scenarios with known truth** (section 7): simulated audio for arrays of 2 to 8 sensors, run through the
  real detector and feature extractor. They show how the generic method behaves on other arrays, not how it does on
  real animals.

## Contents

1. The five annotations
2. Against a human listener: who put clicks in the right train
3. Where light fails, and what the skill does about it
4. The independent waveform check (A04)
5. Decisions that change the result
6. Limits that no annotation method fixes
7. Synthetic scenarios: other arrays

## 1. The five annotations

| Run | Made by | Used | Trains | Detections in trains |
|---|---|---|---|---|
| A | Opus agent (max effort), bout-by-bout review | feature table, plots, audio | 726 | 49,471 |
| C | Sonnet agent (high) | feature table, plots (audio allowed, not used) | 1,689 | 57,300 |
| D | Sonnet agent (xhigh) | feature table, plots | 2,075 | 68,527 |
| E | Opus agent (xhigh), bout-by-bout review | feature table, plots | 768 | 51,448 |
| **light** | Fable agent (max) writing its own algorithm: these scripts | **feature table only** | **1,204** | **59,774** |

Mean click agreement between two runs (tolerant matching) was F1 0.77; strict kappa only 0.49. Loud, well-directed
trains were labelled the same way by every run; weak clicks (below −80 dB all five agreed on 11 % of events) and fast
~2 ms streams were where they differed. light was the run closest to the five-run majority (F1 0.91) with the highest
recall against it (0.92).

## 2. Against a human listener: who put clicks in the right train

A listener marked, blind, every click and its train in 12 short windows chosen where the runs disagree about which
train a click belongs to (2.7 s of audio, 713 clicks that the detector also found; mostly overlapping trains).
Share of the listener's clicks that each run put in the right train:

| Run | Right train | Wrong train | Missed | Right, while two trains overlap |
|---|---|---|---|---|
| **light** | **0.61** [0.47, 0.75] | 0.09 | 0.30 | 0.46 |
| majority of the five | 0.58 | 0.11 | 0.31 | 0.46 |
| C | 0.55 | 0.30 | 0.15 | 0.55 |
| A | 0.54 | 0.07 | 0.39 | 0.42 |
| E | 0.48 | 0.08 | 0.43 | 0.42 |
| D | 0.45 | 0.28 | 0.28 | 0.42 |
| **light, close copies as trains** (`decisions.close_copies = "train"`) | **0.73** | 0.12 | 0.16 | **0.68** |

- light was ahead of D and E in every reading of the marks (in ≥ 97 % of bootstrap resamples) and probably ahead of A
  (93-98 %); it could not be separated from the majority vote or from C. The majority vote did not beat light.
- On the clicks it does put in trains, light groups them as the listener does (pair F1 0.90; A 0.92, E 0.88,
  C 0.66, D 0.70). Its errors are mostly **missed** clicks, not mixed-up trains.
- If the listener's locked-lag second trains (section 3) are echoes after all, light scores 0.72 and is still first.
- The copies-as-trains line is measured on the same 12 windows that showed the problem, so it is optimistic: it fixed
  three windows (0.50 → 0.88, 0.55 → 0.98, 0.49 → 0.98) and made one worse (0.66 → 0.42).

## 3. Where light fails, and what the skill does about it

| Failure | Evidence | What the skill does |
|---|---|---|
| A second train at a **locked 0.5-0.8 ms lag with the same interval** is labelled `false echo` | 113 of light's 215 missed clicks, in 3 windows; the listener marked these as second trains (and doubted 2 of the 3). Every annotator's rule calls such a copy an echo; level and direction did not settle it (the copy was 7 dB weaker, 3 dB weaker and 3 dB louder in the three cases) | lists them (`review/01_close_copies`), asks the requester (decision 4), makes the other reading on request |
| A **weak ~2 ms burst under the loud clicks of another animal** is rejected (`false weak`/`noise`/`echo`) | 52 missed clicks in one window: the burst's TDOA is scrambled by the overlapping loud clicks, its chains lock onto every other click (3.7 ms) and fail acceptance | lists rejected pieces at a train's interval, or twice it, next to that train (`review/04_weak_pieces_near_trains`) |
| **Clicks below the detector's threshold** | 135 of the listener's 848 clicks had no detection at all (79 in one 2 ms train) | lists expected positions without a detection (`review/05_missing_clicks`) |
| **Fragmentation**: one emitted train as several numbered trains | 1,204 trains, 26 % more than the majority's 953; light expected 20-40 % too many | stated in notes.md; count trains only with this caveat |
| **Timing-only trains** | 322 trains (10,091 clicks) have no direction or echo-family support | `review/02_low_evidence_trains` |
| **Same-interval overlaps** | 85 overlapping pairs share an interval (19 s); some unlinked echoes, some two animals | `review/03_same_interval_overlaps`, split into locked lag (echo?) and drifting lag (two animals?) |

What light does better than the other runs, and the skill keeps: it uses **direction as the main cue**, so it keeps
two interleaved trains apart when their directions differ; it **never cuts one steady stream into two alternating
trains** (C and D did, putting 28-30 % of clicks in the wrong train); it keeps the **first arrival** consistently.

## 4. The independent waveform check (A04)

In a window where the listener heard one train and the runs labelled 25-34 more clicks, the audio settled it. Two
interleaved streams differed in direction (TDOA +6.4 and +2.3 samples), each regular (interval change per click
1.4 % and 4.8 %) and self-similar (ch5 waveform correlation of consecutive clicks 0.61 and 0.76, against 0.45 for
neighbouring detections). The listener's train started on one stream and switched to the other (correlation 0.51; its
six extra clicks correlated with the other stream as strongly as that stream's own clicks). light's two trains matched
the two streams exactly. A listener working by ear on one channel has no direction cue; light's direction cue is why
it separates interleaved trains.

## 5. Decisions that change the result

The runs disagreed most where they had no shared convention. These must be fixed with the requester before labelling
(SKILL.md step 1):

| Decision | What the method does | Why it matters |
|---|---|---|
| Which detection is the click | the first consistently detected arrival (the direct path) | 7-10 % of matched clicks sat on different detections between runs; light took the earlier one in 57-68 % of those. If the loudest should count, labels move inside clusters (`review/06_louder_later_arrivals`) |
| Do burst pulses count as trains | yes | about two-thirds of all train clicks are in trains with intervals under 3 ms; counting them or not changes every total (`decisions.bursts_are_trains = false`) |
| Minimum train size | 5 | |
| A copy at a locked short lag | echo | decides who looks best where trains overlap (section 2) |

## 6. Limits that no annotation method fixes

- All annotations shared one detector and one feature table: errors they share are invisible to the comparison.
- The detector's 0.4 ms minimum spacing merges arrivals closer than that; the peak hops between them.
- Direction is unusable where the TDOA channels are far below the reference (the first ~180-300 s of D3) or the
  correlation is low; trains there rest on timing and level.
- One listener, 12 windows: the scores describe hard cases, not the whole recording, and their intervals are wide.

## 7. Synthetic scenarios: other arrays

The regression scenarios (`regression/scenarios/README.md`, in the improvements folder next to the skill) simulate
two animals in a pool or in open water with real D3 click shapes, reverberation, scattering at the hydrophones and
impulsive clutter, and run the same detector and feature extractor as for a real recording. The scores below are the
generic mode (`params.toml` of each scenario, `generic` preset, auto threshold), against the simulation's truth
(`scripts/score_truth.py`), measured on 2026-12-11 with the cue calibration (`regression/golden.json` holds the
current values; the floors there are these minus 0.02). Most scenarios are 10-20 s long, so `close_copies` and
`interleaved` have too few anchors and keep the preset's cue values.

| Scenario | Right train | Pair F1 | Click precision | First arrival | False trains | Trains per true train |
|---|---|---|---|---|---|---|
| two animals, 2 sensors (`d3like_n2_pair`) | 1.00 | 1.00 | 1.00 | 1.00 | 0 | 1.00 |
| the same, D3 triangle (`d3like_n3_d3`) | 1.00 | 1.00 | 1.00 | 1.00 | 0 | 1.00 |
| the same, 4-sensor tetrahedron (`d3like_n4_tetra`) | 1.00 | 1.00 | 1.00 | 1.00 | 0 | 1.00 |
| the same, 8-sensor ring (`d3like_n8_ring`) | 0.99 | 0.99 | 1.00 | 1.00 | 0 | 1.00 |
| open water, tetrahedron (`open_water`) | 1.00 | 1.00 | 1.00 | 1.00 | 0 | 1.00 |
| 96 kHz sampling (`rate96k`) | 1.00 | 1.00 | 1.00 | 1.00 | 0 | 1.11 |
| a burst ≥ 15 dB under a loud slow train (`masked_burst`) | 1.00 | 1.00 | 1.00 | 1.00 | 0 | 1.00 |
| interleaved trains, TDOAs ≥ 3 samples apart (`interleaved`) | 0.94 | 0.82 | 0.78 | 0.91 | 0 | 1.25 |
| copies at a locked 0.5-0.8 ms lag (`close_copies`) | 1.00 | 1.00 | 0.64 | 0.64 | 0 | 1.00 |
| clutter only (`clutter_only`) | - | - | - | - | 0 | - |

What they show:

- **The number of sensors does not matter on clean, well-separated trains**: one source script, played to arrays of
  2, 3, 4 and 8 sensors, gives the same perfect score. The direction weight keeps the 8-sensor ring from
  overcounting direction.
- **Interleaved trains are the hard case**, as on D3: one train of two is split into pieces and some clicks go to the
  other train.
- **Close copies at a locked lag are labelled by the first-arrival rule**: every click is in the right train, but in
  about a third of the clicks the method kept the copy instead of the first arrival (decision 1 and 4, section 5).
- **Clutter alone makes no trains.**

The scenarios are easier than the real recording: they have two animals, a known geometry and no detector misses at
the level of the D3 listener test. Use them to see whether the method works on an array, not how good its labels
will be.
