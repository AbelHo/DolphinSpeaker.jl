# Final independent test on D1_180626

Two thresholds on the same April-trained trees were fixed before opening June. The first results cover 99 mono 48 kHz FLACs and 82.16995 analyzed hours. The 280 Raven rows yield 188 scored events in eight files with positive events. Forty-nine files have any annotation rows and account for 40.50328 hours. The 50 files without rows contribute 41.66667 hours. No rows reference a missing filename. Two ambiguous rows run past their Begin File boundary. Neither had a uniquely identifiable Raven successor based on the frozen file-origin check, and neither is a scored target. The rest of the inventory, interval and annotation exclusions are in the coverage ledger. [June coverage](audit_D1_180626.json)

| Setting | Temporal IoU | TP | Unmatched | FN | Recall | Raw precision | F1 | Jaccard | Unmatched/h |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Recall first −1.5 | 0.30 | 158 | 235,935 | 30 | 84.04% | 0.0669% | 0.00134 | 0.00067 | 2,871.31 |
| Recall first −1.5 | 0.50 | 113 | 235,980 | 75 | 60.11% | 0.0479% | 0.00096 | 0.00048 | 2,871.85 |
| Review 3.5 | 0.30 | 78 | 521 | 110 | 41.49% | 13.02% | 0.19822 | 0.11001 | 6.34 |
| Review 3.5 | 0.50 | 54 | 545 | 134 | 28.72% | 9.02% | 0.13723 | 0.07367 | 6.63 |

At IoU 0.30, the recall-first point matched 106/123 chirps, 51/63 trills, 1/2 whistles and 6/11 faint events. The review point matched 35/123 chirps, 43/63 trills, 0/2 whistles and 2/11 faint events. There were no located mixed targets. Median absolute onset and offset errors for matched review events were 52.5 ms and 34.2 ms. The review setting generated 147 unmatched candidates in files without rows (3.528/h) and 374 in files with some rows (9.234/h). [Metrics and replay digests](d180626_first_final_test.json)

The recall-first point had 158 unshifted time matches and 154 matches when additionally requiring frequency consistency. Five within-file shifts gave 25–54 time matches and 9–34 frequency-consistent matches. The review point had 78 timing and 77 frequency-consistent matches, compared with 0–10 and 0–8 after shifting. Eight of 24 inspected unmatched detections contained clear tonal structure, including one from a zero-row file. That result includes fragments and unresolved sources. All unmatched events remain in the counts. [Visual audit](review_d3/README.md)

Same-band historical balanced settings recovered 11/188 targets with 26,931 unmatched events. Correcting the segment timing raised that to 56/188 with 259,618 unmatched. The legacy high-recall variants recovered 1/188 with 2,024 unmatched and 24/188 with 93,465 unmatched, respectively. This compares their fixed presets and does not estimate an optimized legacy threshold. Full baseline files and per-file per-setting predictions are retained.

Neither April-selected operating point passed both June gates. June remained a final test throughout. Even the higher-volume point missed 30 marked events. At 158 true positives, strict 80% precision would allow 39 unmatched candidates. The lack of documented exhaustive negative coverage and the thin coverage of faint events and whistles prevent establishing source-specific precision or validating a new tuned setting on June. Further qualification needs independently reviewed continuous excerpts with vessel and impulse interference, unmarked-background coverage and substantially more faint, whistle and mixed events. The proposed native backend exposes the predeclared April review point for experimental use and the predeclared recall-first threshold for explicit comparisons. [Integration plan](NATIVE_PLAN.md)


## Ridge ROC and FROC for chirps and trills

![Julia ridge candidate ROC and event FROC with review and recall-first cutoffs marked](figures/ridge_roc.png)

The two Julia presets use a shared score and are marked on the same curve. The candidate ROC uses the 236,093 saved candidates from the recall-first export, which has a score floor of −1.5. It fixes Raven candidate labels with one-to-one temporal matching at IoU 0.30. The FROC rematches at each threshold. This figure uses the 123 chirps and 63 trills scored in the subsequent CNN comparison, so its event counts use 186 targets. The earlier ridge benchmark table includes two whistle annotations. [Curve counts and operating-point receipts](../dugong_chirp_trill_20261201/precision_followup/figures/roc_metrics.json)
