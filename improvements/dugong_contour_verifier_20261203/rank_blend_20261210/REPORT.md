# Equal interleave of the two April review queues

Alternating between the two archived extent-assembly queues produced 306 Raven matches at 1,233 reviews. Box-only scoring produced 330 and corrected owner-review scoring produced 311. The mixed list gained 31 chirps and seven trills versus box-only, losing 51 chirps and 11 trills. Across the two original queues, 419 different reference IDs received matches. There is complementary information in the queues, but undifferentiated alternation gave worse selection at the primary review budget.

| Slots | Box-only | Owner-reviewed | Interleaved | Interleaved at IoU ≥0.50 |
|---:|---:|---:|---:|---:|
| 247 | 83 | 63 | 71 | 47 |
| 1,233 | 330 | 311 | 306 | 236 |
| 6,166 | 702 | 726 | 721 | 656 |

Each queue uses its published equal-budget output from the 123.31889-hour April assembly experiment. Sort by descending rank score, breaking ties by recording and candidate ID. Alternate one unseen candidate per fit starting with box-only. Identify duplicates by recording and original representative candidate ID; retain the first occurrence's boundaries. Models can assign different representative IDs to the same call, so these can still consume separate review slots. This experiment tests simple list alternation only. Use the canonical one-to-one time matcher for the final counts. Reference labels are absent from list construction. No weights or cutoffs were selected. Reproduce with `python replay.py` from this directory. [Machine-readable counts](results.json)
