# D1_080426 development and first freeze

The pilot contains 3,000 s of 48 kHz mono audio and 321 scored events (313 chirps and eight trills). The first target is at 1,740.848 s. Two STFT scales produced 157,749 proposals, with one-to-one raw capacity of 321/321 at IoU 0.30 and 316/321 at 0.50. At 0.30, requiring the ridge mean frequency inside the drawn Raven band retained 315. Shifting proposals by five fixed offsets preserved 314–318 time-only matches and 195–212 time-plus-frequency matches. The permissive ceiling includes many chance time matches. At hand threshold 13, the unshifted score was 289/321 and shifted scores fell to 59–105. This setting returned 5,114 unmatched events. [Pilot diagnostics](pilot_audit.json)

The full folder has 73 FLACs, 60.73694 audio hours and 555 eligible located intervals, including 59 faint events. Two further whistle rows refer to missing 20260408_210000.flac. There are 21 accessible recordings with no Raven rows and 52 with any rows. The Raven table refers to 53 distinct Begin File names including the missing one. The audit lists 65 zero-duration boat points, checkpoint markers, two interval pulse negatives and 22 harmonic rows, 20 associated with a lower-frequency target. Point markers do not supply negative interval lengths. Every accessible recording contributes its duration to unmatched/hour. [Coverage and mapping](audit_D1_080426.json)

## Four-fold held-file model comparison

| Candidate source and score | TP | Unmatched | FN | Recall | Raw precision | Unmatched/h |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original band, hand score | 155 | 2,379 | 400 | 27.93% | 6.12% | 39.17 |
| Original band, linear score | 134 | 2,033 | 421 | 24.14% | 6.18% | 33.47 |
| Original band, single-ridge tree | 249 | 821 | 306 | 44.86% | 23.27% | 13.52 |
| Common band, single-ridge tree | 265 | 999 | 290 | 47.75% | 20.97% | 16.45 |
| Common band, cross-scale tree | 223 | 661 | 332 | 40.18% | 25.23% | 10.88 |
| Common band, context tree | 197 | 557 | 358 | 35.50% | 26.13% | 9.17 |
| Common band plus templates, context tree | 206 | 450 | 349 | 37.12% | 31.40% | 7.41 |

The template-bank pilot produced 2,116 proposals. With its weakest scored cut and template-only consolidation, it covered 233/321 targets and left 1,489 unmatched. The combined template and ridge setting traded recall for fewer unmatched candidates. It improved neither the maximum F2 nor the strict-recall operating point. Folds, threshold sweeps, per-file metrics and detailed refits are in train_v1, train_common and train_chirp.

The common-band single-ridge score held out the pilot and found 128 TP, 28 unmatched and 193 FN (39.88% recall, 82.05% raw precision, 33.6 unmatched/h). The full refit scored 210 TP, 37 unmatched and 111 FN on the pilot (65.42% recall, 85.02% raw precision, 44.4 unmatched/h). The other held files contributed 137 TP, 971 unmatched and 97 FN (58.55% recall and 12.36% raw precision). The refit gap and dense pilot bout matter for the aggregate. The complete practical refit scored 357 TP, 1,067 unmatched and 198 FN.

Five of 24 stratified unmatched candidates exhibited clear tonal structure. Their origins were unresolved and some were fragments. Four more were uncertain. The twelve inspected candidates from zero-row files showed clutter or uncertainty. All unmatched events remain in scoring. The review found missed short arches, masked trills, weak high-frequency signals and annotations that captured only part of a visible contour. [Sample and judgments](review_v1/README.md)

## Same-band legacy comparison

The common 1.2–10.5 kHz comparison used the configured 10 ms HydroMoth frame detector with balanced and high-recall presets. The corrected combiner preserved output through EOF and tied Gaussian duration to the frame hop. The Python comparator matched actual Julia sample boundaries on a 20 s pilot excerpt for both presets and both combiners.

| Preset | TP | Unmatched | FN | Unmatched/h |
| --- | ---: | ---: | ---: | ---: |
| Balanced legacy | 1 | 8,775 | 554 | 144.48 |
| Balanced corrected | 67 | 173,869 | 488 | 2,862.66 |
| High-recall legacy | 0 | 448 | 555 | 7.38 |
| High-recall corrected | 6 | 44,344 | 549 | 730.10 |

The field archive includes a PAMGuard configuration at marecet/pamguard/config/saliz_analysis.psfx. A usable executable and a scored run were unavailable. [PAMGuard operating configuration](https://www.pamguard.org/olhelp/overview/PamMasterHelp/docs/normalMode.html)

## Locked operating points for D1_120426

The recall-first primary setting is the common-band context tree with threshold −0.25 and NMS IoU 0.35. Held-file predictions scored 501 TP, 248,299 unmatched and 54 FN (90.27% recall, 0.20% raw precision, 4,088.10 unmatched/h). The review alternative is the common-band single-ridge tree with maximum held-file F2 at threshold 3.0 and NMS IoU 0.35. Its held-file score is in the table. Both settings retain every accessible file in the denominator. The precision and recall targets together remain out of reach on the held training files. [Freeze manifest](frozen_v1/manifest.json)

The training replay of the frozen primary fit scored 539 TP, 271,685 unmatched and 16 FN (97.12% recall, 0.20% raw precision, 4,473.14 unmatched/h). The frozen review fit replay scored 357 TP, 1,067 unmatched and 198 FN (64.32% recall, 25.07% raw precision, 17.57 unmatched/h). Per-file predictions, misses, metrics and replay digests are under frozen_v1_d1_replay.
