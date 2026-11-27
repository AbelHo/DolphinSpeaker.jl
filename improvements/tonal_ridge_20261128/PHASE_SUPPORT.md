# Adjacent-frame phase follow-up on April

The bounded local path retained at most 32 anchor positions. Its original phase statistic compares successive anchors only when they are at most four 4 ms hops apart. For a one-second event the anchor spacing exceeds that limit. A zero then represented absent evidence as well as a possible low-coherence score.

The follow-up reconstructs the same coarse path and takes neighboring 4 ms pairs within two hops of its anchor positions. Local sub-bin interpolation estimates the center frequency for phase integration. An explicit valid-pair fraction accompanies the adjacent mean phase agreement and coherent fraction. The original valid-pair fraction is retained as a diagnostic feature. The waveform test retains the original candidate shortlist, supervision, fold assignments, estimator seed and event matcher. A one-second 2,450 Hz synthetic tone had zero original support, full adjacent support and mean phase agreement 0.9991. Silence had zero support by both methods. [Synthetic result](phase_adjacent_synthetic.json)

| Acoustic proposal duration | Candidates | No original valid phase pairs | No adjacent valid phase pairs |
| --- | ---: | ---: | ---: |
| ≤0.20 s | 5,356,021 | 0 | 0 |
| 0.20–0.50 s | 1,010,651 | 0 | 0 |
| 0.50–0.75 s | 19,921 | 3,671 | 0 |
| 0.75–1.00 s | 1,138 | 1,138 | 0 |
| >1.00 s | 174 | 174 | 0 |

Among the strongest time-and-frequency-eligible proposals for each Raven event, 76/226 trills had no original valid pair, including 46/57 trills longer than one second. One of 31 whistles and two of 91 faint events with an eligible proposal had no original support. All of these proposals had adjacent support. This audit conditions on an eligible acoustic proposal and does not change primary matching. [Coverage by duration and type](april_adjacent_support/summary.json)

## Held-file operating points

Both folds and score cuts were chosen using April only. The review comparison uses a budget of 1,084 unmatched events across 123.3189 hours. The recall-first comparison chooses the highest raw precision among settings with pooled recall strictly above 90%.

| Operating point | Phase features | TP | Unmatched | FN | Recall | Raw precision | Unmatched/h |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Review | Seeded path | 668 | 1,084 | 442 | 60.18% | 38.13% | 8.79 |
| Review | Adjacent | 668 | 1,058 | 442 | 60.18% | 38.70% | 8.58 |
| Recall first | Seeded path | 1,000 | 262,279 | 110 | 90.09% | 0.380% | 2,126.84 |
| Recall first | Adjacent | 1,003 | 349,515 | 107 | 90.36% | 0.286% | 2,834.24 |

At the review point, long trills stayed at 96/134 pooled, faint trills stayed at 11/28 and whistles stayed at 16/34. The net two extra faint calls were chirps. At strict recall, long trills stayed at 108/134 and faint trills at 20/28, while one fewer whistle matched. D1_080426 gained one long trill in the review comparison and D1_120426 lost one. The matched metrics and per-deployment, class and duration comparisons retain both results. [Fixed-cut comparison and support](april_adjacent_comparison/comparison.json)

Keep the seeded April path score for the first independent June test. The adjacent variant recovered phase measurements but brought little review benefit, no pooled long-trill gain and 87,236 additional unmatched detections at the high-recall point for three further matches. The candidate in frozen_april stays unchanged. Neither variant reached both scientific gates during April evaluation.
