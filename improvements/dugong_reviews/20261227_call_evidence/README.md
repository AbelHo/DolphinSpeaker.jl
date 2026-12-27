# Which part of a call is audible?

**For a low-cost follow-up, keep the original tracks and mark stretches with sustained acoustic evidence.** This single-detector change alone gained 37 and 27 joint matches at the historical broad cutoff and 77 and 87 at the stricter overlap test. It uses no new training or labels. A paired, multi-band version gained more, with a higher computational cost.

**The strongest tested trill result within budget was 762/834 chirps and 207/240 trills at 3,345 or 3,362 reported regions.** These are matches to old April annotations. Both orders use the same two detectors. Trills are ten short of the event target. Biological precision is unknown and a region is not a count of independent vocalizations.

* [Report and decision](REPORT.md) · [How to reproduce](REPRODUCE.md) · [Handoff](HANDOFF.md) · [Scientific learnings](learnings.md)
* [One-to-one results](summary/actual.tsv) · [Equal-cost changes](summary/changes.tsv) · [What the two orders share](summary/overlap.tsv) · [Independent verification](summary/verification.json)

## Experiments

| Question | Design | Results |
|---|---|---|
| Which evidence was missing? | [Attribution and neighbors](DESIGN.md) | [Misses](summary/attribution.tsv), [corroboration](summary/neighbors.tsv) |
| Can the broad list make room? | [Allocation](ALLOCATION.md) | [Transfer and pooled budgets](summary/allocation.tsv) |
| Can old marks teach the value of a whole family? | [Density ratios](RANKING.md) | [Models](summary/ranked.tsv), [optional survey](summary/clarity.tsv), [tree replay](summary/model_checks.json) |
| What lies between two marked trills? | [Measured lines](BOUNDARIES.md), [raw interiors](RAW_GAPS.md), [pitch forecasting](PREDICTION.md) | [Gaps](summary/gaps.tsv), [features](summary/boundary_cues.tsv), [gap controls](summary/known_gaps.tsv), [natural gaps](summary/raw_gaps.tsv), [forecasts](summary/prediction_natural.tsv), [forecast controls](summary/prediction_controls.tsv) |
| Does a second detector help? | [Pairing](PAIRING.md) | [Alignment](summary/pairing_counts.tsv), [predictions](summary/paired.tsv), [opportunity gate](summary/decision.json) |
| Where should a reviewer look? | [Audible stretches](AUDIBILITY.md) | [Fixed policies](summary/regions.tsv), [fades and stops](summary/stop_pairs.tsv) |
| Is another measured band more informative? | [Competing intervals](MEMBERS.md) | [Reprojection](summary/reprojection.tsv), [results](summary/bands.tsv), [bounds](summary/band_limits.tsv), [unresolved](summary/remaining.tsv) |

Raw inputs, per-file results, numerical arrays, fitted models and individual review decisions are local. The [reproduction guide](REPRODUCE.md) describes the ignored exports and earlier acquisition dependencies. Only code, documents and small aggregate tables belong in this folder's Git history.
