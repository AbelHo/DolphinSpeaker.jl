# First independent validation on D1_120426

Both settings were frozen from D1_080426 in commit df51097. All 77 top-level FLACs were included in the inventory. One 8,519-byte FLAC had unknown recorded duration and no audio samples decodable by FFmpeg. It had no Raven rows and contributed zero analyzed seconds and zero predictions. The I/O adapter preserved the model and source digests, and exactly matched the normal audio read in the parity probe. The remaining 76 files contributed 62.58194 hours. Forty-nine files have at least one Raven row and account for 40.83333 analyzed hours. The 27 decodable files without rows account for the other 21.74861 hours. None of the 781 Raven rows reference a missing file, and no cross-file intervals were found. The positive denominator is 555 located events, including 48 faint events. The coverage ledger lists 42 ambiguous intervals, 96 harmonic intervals, three pulse negatives and 55 zero-duration boat markers. The coverage of unmarked audio remains unknown. [Coverage](audit_D1_120426.json)

| Frozen operating point | IoU | TP | Unmatched | FN | Recall | Raw precision | Unmatched/h |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Recall first | 0.30 | 497 | 718,776 | 58 | 89.55% | 0.0691% | 11,485.36 |
| Recall first | 0.50 | 391 | 718,882 | 164 | 70.45% | 0.0544% | 11,487.05 |
| Review | 0.30 | 307 | 3,381 | 248 | 55.32% | 8.32% | 54.03 |
| Review | 0.50 | 249 | 3,439 | 306 | 44.86% | 6.75% | 54.95 |

At IoU 0.30, recall first found 399/443 chirps, 91/105 trills, 7/7 whistles, and 42/48 faint events. The review setting found 220/443 chirps, 80/105 trills, 7/7 whistles, and 15/48 faint events. There were no scored mixed events. The unmatched counts in zero-row files were 212,612 and 1,061. Timings, F1, Jaccard, per-file scores and row details are retained. The review setting's matched median absolute onset and offset errors were 24.4 ms and 25.9 ms. [First result and receipts](d120426_first_validation.json)

At IoU 0.30, the recall-first score had 497 timing matches and 477 under a separate center-frequency consistency criterion. The five fixed within-file shifts gave 123–333 timing matches and 75–235 frequency-consistent matches. The review setting had 307 timing matches and 300 frequency-consistent matches, versus 4–36 timing and 3–27 frequency-consistent matches after shifts. The recall-first input has enough candidates for many accidental alignments. All primary results use time-only matching. Four of 24 inspected review-setting unmatched candidates exhibited clear tonal structure, including one of 12 from zero-row files. The source of those tones remains unresolved and all unmatched counts were retained. [Visual review](review_d2/README.md)

Same-band legacy balanced found 2 TP, 4,462 unmatched and 553 FN (71.30 unmatched/h). Timing correction found 54 TP, 150,765 unmatched and 501 FN (2,409.08 unmatched/h). Legacy high-recall had zero TP and 165 unmatched. Timing-corrected high-recall had 8 TP and 33,814 unmatched. These are the existing two frequency-shared preset settings.

Both frozen ridge settings failed the strict recall and precision gates. The first independent result is preserved. The next authorized branch uses both April folders for grouped training and freezes before the June final test.
