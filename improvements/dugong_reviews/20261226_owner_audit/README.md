# What the 1,009 ratings change

[**Open the offline comparison**](results/index.html) · [Scientific report](REPORT.md) · [Strongest next test](NEXT.md) · [Reproduce](REPRODUCE.md) · [Learnings](learnings.md)

**Keep the subtype switch for a short listening queue.** The completed review rates about 91% of those alerts clear. Beyond the short list this drops to 52–55% overall and about 27–28% for predicted trills. Requiring two AI readers to agree would discard many calls the human reviewer recognized.

**For broader review, test the original score plus the strongest part of the contour.** On the same April dates it found at least 90% of both subtypes with 13–14% fewer rows than context at 28/h. Listening time fell only 3.5–6.6%. Its estimated clear rate was 72–73%, and one-to-one trill recall was 75–76%. It is an optional research queue. The field goal remains open.

**Keep the other measured harmonics available under each listening parent.** They offer additional evidence at little playback cost. Predicting missing blocks of sound did not beat the simple peak control on either reviewed trill sample. Even with ideal selection of the [available fragments](results/support.tsv), the current representation has little room for error. The [next test](NEXT.md) targets short calls at finer time resolution with no new labels.

## Inspect the evidence

| Question | Files |
|---|---|
| Which human decisions were used? | [Exact versioned export](inputs/owner-20261218.json), [all three readings](results/panels.tsv), [90 targeted disagreements](results/changed90.tsv) |
| What changed on the original queues? | [Four comparisons](results/review.json), [rating assumptions](results/sensitivity.tsv), [estimation method](ESTIMATION.md) |
| Which alerts would I receive? | [Main selected rows](results/june_b2/score_peak.tsv), [repeat selected rows](results/april_b/score_peak.tsv), [all transferred policies](results/transfer.tsv) |
| Did the two detectors help each other? | [Paired results](results/fusion.tsv), [representative IDs](results/fused.tsv), [eligible reference support](results/compatible.tsv) |
| Did new boundaries help? | [Relative peaks](results/highlights.tsv), [absolute signal strength](results/visibility.tsv), [best possible choice with labels](results/oracle.tsv) |
| What was verified? | [Independent recount](results/verification.json), [interval recount](results/verify_intervals.json), [replay without ratings](results/without_review.json) |

The [previous experiment](../20261213_contour_identity/REPORT.md) and [two AI readings](../20261213_contour_identity/TWO_READERS.md) are unchanged. The comparison is retrospective on two views of the same April audio. No new labels, bulk image reading, detector fits, production changes or June evaluation were needed.
