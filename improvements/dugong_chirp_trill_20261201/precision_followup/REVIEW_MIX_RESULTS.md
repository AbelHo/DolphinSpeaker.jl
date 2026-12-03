# Equal allocation of April review slots

The same stored proposals and hours enter every comparison. The fixed [allocation](REVIEW_MIX_PROTOCOL.md) uses half the review slots for acoustic scores, then fills from contextual scores. These are previously examined April dates and the findings are exploratory.

| Budget/h | Ranking | Reviews | Chirps | Trills | Matches | Unmatched/h | Precision | Isolated | Faint | High band |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | Acoustic | 246 | 96/834 | 26/240 | 122 | 1.01 | 49.59% | 9/88 | 2/106 | 1/47 |
| 2 | Contextual | 246 | 108/834 | 22/240 | 130 | 0.94 | 52.85% | 5/88 | 3/106 | 1/47 |
| 2 | Half acoustic, half contextual | 246 | 105/834 | 25/240 | 130 | 0.94 | 52.85% | 9/88 | 3/106 | 1/47 |
| 10 | Acoustic | 1,233 | 252/834 | 78/240 | 330 | 7.32 | 26.76% | 26/88 | 11/106 | 4/47 |
| 10 | Contextual | 1,233 | 267/834 | 78/240 | 345 | 7.20 | 27.98% | 19/88 | 8/106 | 2/47 |
| 10 | Half acoustic, half contextual | 1,233 | 262/834 | 81/240 | 343 | 7.22 | 27.82% | 20/88 | 8/106 | 2/47 |
| 50 | Acoustic | 6,165 | 466/834 | 156/240 | 622 | 44.95 | 10.09% | 58/88 | 35/106 | 12/47 |
| 50 | Contextual | 6,165 | 472/834 | 153/240 | 625 | 44.92 | 10.14% | 52/88 | 36/106 | 9/47 |
| 50 | Half acoustic, half contextual | 6,165 | 472/834 | 153/240 | 625 | 44.92 | 10.14% | 52/88 | 36/106 | 9/47 |

## Interpretation

At 2 reviews/h, the split kept 130 total matches and restored four isolated matches compared with context alone. At 10/h, it changed 28 of 1,233 review slots, lost two total matches, and recovered one extra isolated match. Both context-based queues recovered two high-band targets at 10/h, while acoustic-only recovered four. At 50/h the two context-based selections were identical.

An equal reservation gives a small isolated-call benefit at the tightest budget. At 10–50/h, the high-ranked lists already overlap enough that the reservation has little effect. Fresh independently reviewed audio is needed to establish whether the tight-budget trade-off transfers.

Run `python review_mix.py` to regenerate the table, selected indices and Raven exports.
[Saved metrics](artifacts/review_mix/metrics.json) · [Raven tables at 10 reviews/hour](artifacts/review_mix/raven/review_10_per_h/)
