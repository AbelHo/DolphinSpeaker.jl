# Sustained audibility improves localization, with a remaining deficit in trills

**The clearest improvement was to keep an oscillator track for listening and report the stretches where the tone is persistently audible.** A track can last seconds while a person marked only several short regions. An absolute peak can be a snap. A brief dip can be a fade. Accumulating evidence over time made those decisions more stable.

With the two existing detectors and alternative measured bands, the strongest affordable trill result was **762 of 834 chirps (91.4%) and 207 of 240 trills (86.25%)**. It gained **45 and 47** one-to-one matches over the previous order at equal numbers of reported regions. At a stricter time overlap the gains were **89 and 104**. The method remains ten trills short of the 217 required to exceed 90%. The independent 80% precision criterion is untested. No additional human annotation went into this study.

I recommend the simple single-detector version first for review and the richer multi-band version for further localization research. Keep one listening parent ID for a carrier and charge each reported region separately. Do not infer numbers of animals or independent emissions from these outputs.

## 1. What was counted

April contributes 149 nonempty recordings plus an empty file, 123.21889 eligible hours after the two original 180 s trims. The marks, the eight dates and the earlier June exam have all been studied. This is a retrospective development comparison. No June exam labels entered the work. The historical models have shared ancestry. [Previous checkpoint](../20261226_multiresolution/HANDOFF.md)

* Main and repeat mean the previous front ends `june_b2` and `april_b` on **the same April recordings**. In paired rows the name specifies which detector protects its 10/h decisions and breaks ties. Both detectors contribute to both orders.
* The unit of selection is a family of measured lines. The unit of reporting is an interval on a real line. A joint match requires time intersection over union (IoU) ≥.30 and frequency IoU ≥.10. Strict raises time to .50. Match maximum cardinality once per region and mark, then maximum summed time IoU. Count chirps and trills by the reference subtype. The experiment did not require correct predicted names. The old “found” criterion also allowed a contour traversing several marks. That metric is reported separately.
* A ceiling gives the selector the reference answers to assign disjoint measured intervals within each family. A reported output is fixed before matching. None of the individual-detector lists met the previous development margin of **793 chirps and 228 trills simultaneously** at ≤3,450 activations. No learned interval selector was fitted. A single pooled combined order just attained the ceiling on one orientation. It could not pass the separate-detector or numerical transfer tests. [Gate](summary/decision.json)
* Use the existing whole-date rotations. Held A fits CD and calibrates B, B fits AD and calibrates C, C fits AB and calibrates D, D fits BC and calibrates A. A numerical 28/h rule transfers a cutoff established on calibration. The reported cost includes all subsequent splits. Equal-count comparators use offline prefixes. The protected short cutoff and the 1,233-row pooled human survey are different quantities.

## 2. Actual effects and costs

Each cell below gives chirps / trills. Row counts include every additional region. R28 is the historical subtype switch with its broad calibration cut. The first three comparisons keep the same selected sounds. The 512 pass analyzes 512 samples at a 128-sample hop, alongside the original 1,024-sample analysis.

| Rule | Reported rows, main / repeat | Main joint | Repeat joint | Main strict | Repeat strict |
|---|---:|---:|---:|---:|---:|
| Original R28 whole | 3,240 / 3,141 | 743 / 176 | 736 / 179 | 663 / 141 | 653 / 136 |
| Original R28 with historical troughs | 3,845 / 3,700 | 759 / 200 | 751 / 199 | 706 / 140 | 705 / 141 |
| **Original R28 with sustained regions** | **3,331 / 3,235** | **758 / 198** | **745 / 197** | **706 / 175** | **703 / 173** |
| Paired 28/h whole | 3,217 / 3,234 | 757 / 179 | 759 / 180 | 673 / 143 | 673 / 141 |
| Paired, uniform split at same count | 3,320 / 3,338 | 762 / 195 | 765 / 197 | 710 / 146 | 713 / 147 |
| Paired, preserve ends and split between stretches | 3,320 / 3,338 | 763 / 198 | 765 / 200 | 710 / 151 | 715 / 150 |
| **Paired, sustained regions on representative** | **3,320 / 3,338** | **767 / 202** | **767 / 200** | **716 / 177** | **719 / 174** |
| Paired, strongest line per family | 3,318 / 3,336 | 760 / 206 | 760 / 206 | 710 / 185 | 713 / 185 |
| **Paired, disjoint regions across measured bands** | **3,345 / 3,362** | **762 / 207** | **762 / 207** | **712 / 186** | **715 / 186** |

[All outputs](summary/actual.tsv) · [Controls and limits](summary/regions.tsv) · [Additional bands](summary/bands.tsv)

**What made the difference?** The initially proposed rule preserved endpoints and split midway between high states. It adds just three trills over uniform spacing on both paired lists at .30. The secondary rule that **reports the supported stretches themselves** improves the strict total over uniform by 37 and 33. Outer timing margins alone explain much of the strict chirp gain. On the paired whole list they increase strict chirps by 37 and 40 and lose two and one strict trills. The improvement on trills depends on where the reported regions begin and end.

The simple R28 version uses the old lead without any 512 rescan or second detector. Against the older trough rule it emits **514 / 465 fewer rows**, loses three / eight joint matches and gains 35 / 30 strict matches. The new result is a useful cost and localization tradeoff. The broader multi-band schedule gains five / seven trills over the paired representative while losing five chirps on each. Against just taking the strongest line it buys two chirps and one trill per order. Those are small marginal returns from the scheduling code.

### Equal-cost checks

| Comparator at 3,345 / 3,362 rows | Main joint | Repeat joint | Strict totals | Merged playback seconds |
|---|---:|---:|---:|---:|
| Earlier order, same number of rows | 746 / 178 | 740 / 182 | 809 / 797 | 4,543 / 4,561 |
| Paired order, whole, same rows | 757 / 179 | 759 / 180 | 816 / 814 | 4,515 / 4,519 |
| Measured bands, disjoint regions | 762 / 207 | 762 / 207 | 898 / 901 | 4,299 / 4,303 |

The improvements over the old order survive individually omitting each date, with net changes of +30 to +45 and +35 to +47 at .30. Resampling eight whole dates 5,000 times with decisions fixed gives descriptive 90% ranges of +25 to +66 and approximately +29 to +64. The main comparison gained 32 chirps and 36 trills and lost 16 and seven. The repeat gained 31 and 32 and lost nine and seven. Of the gross additions, 30 and 27 were outside the original R28 “found” set. Many other changes improve localization of something already flagged for listening. Date resampling cannot remove post-selection, annotator dependence or shared training history. [Changes by comparator](summary/changes.tsv)

The two multi-band orders agree on 759 chirps and **all 207 trills**. Each adds three different chirps. In the stricter test they agree on all 186 matched trills. Counting these as independent replications would overstate the evidence. [Shared cases](summary/overlap.tsv)

The playback figures merge the displayed intervals with one second on each side within a file. Showing all the measured members of a parent instead costs about 4,427 / 4,433 seconds. Navigation, decision time and listening effort were not measured. The combined method needs both scans and both 512 passes, versus a single scan for the inexpensive version. It made 85 surplus joint-compatible reports on each order versus 51 on the paired whole lists. Many unmatched alerts have unknown status.

**Dependence on the metric.** Require three actual in-band centers in the chosen interval and the combined totals fall to 750/206 and 751/206. Require at least half the mark's duration directly observed in-band and they fall to 662/194 and 658/194, still 34 total matches over the old equal-count comparison on each order. The headline chirp threshold is sensitive to the band margin and time extent. It is inappropriate to present the pooled 969/1,074 as reaching the field goal.

## 3. How the signal and selection experiments led here

**Missing evidence.** On the main detector 52 of 64 unmatched trills already had a compatible alternative within an original selected family. Repeat had 43 of 61. For chirps it was only 28 of 91 and 32 of 98. Of 40/39 additional chirps reachable outside the broad list with the 512 view, 20 in each order were already possible somewhere in the original pool. These are individual opportunities before conflicts. [Attribution](summary/attribution.tsv)

**Corroboration.** With R28 retained, an independent nearby call of similar pitch, duration and curvature helps rank weak additional candidates. With 3,450 pooled rows this gave 758/177 and 753/180 against 749/177 and 746/180 using sound alone. Shifting the anchors lost the extra chirps. Shuffling their descriptions lost four and five. But R28 already uses the calibration budget, so most of these additions vanish at numerical transfer. Protecting 24/h and filling the rest gave 752/174 and 750/171. An extra chance for a clustered chirp can cost an isolated trill. [Design](DESIGN.md) · [Neighbors](summary/neighbors.tsv) · [Allocations](summary/allocation.tsv)

**A family score.** A small density-ratio classifier compares a population with physical evidence under fit-date marks to the entire observed population. It sees the 32 original acoustic features, measured motion, agreement among lines and nonoverlapping neighbors. Even marked families occur in the comparison population. A mark contributes up to one unit divided across its witnesses. No interval outcomes or user votes train the model. The primary 512 plus original transfer gave 747/176 and 745/181 at 3,239 and 3,206 parents. On the main pooled list, context added 18 chirps over family acoustics at a cost of four trills. The corresponding repeat figures were 12 and three. The individual ranker alone is a modest change. [Design](RANKING.md) · [Ablations and equal-work phase control](summary/ranked.tsv)

**The second ear.** Aligned time and measured frequency gave 17,818 one-to-one pairs across the two populations. Shifting one ear by 37% gave ten or six. Two mutually supporting measurements are useful for ranking even if their interval estimates differ. I summed reciprocal calibration tail rates, keeping R10 of the first ear. Singletons remained eligible. At the transferred thresholds 3,102 of 3,217 and 3,118 of 3,234 selected families were paired. The .30 assignment ceiling improved to 789/233 and 790/233. The actual results without interval changes were 757/179 and 759/180. [Method](PAIRING.md) · [Results](summary/paired.tsv)

**Audibility.** A weak carrier can continue through a dip. I compared relative power under two simple exponential models with means 2 and 10 times the local background. A dynamic program accumulates bounded evidence for persistent audible stretches and charges once per stretch. It preserves real measured support, uses at least 64 ms per stretch and permits zero. In that case the full lead is retained. The outer tolerance is 16 ms with a minimum 64 ms box, as in the prior study. The additional band selector rewards integrated evidence and agreement from other measured views, then chooses disjoint stretches. No simultaneous reuse of harmonic lines within a family. [Fixed rule](AUDIBILITY.md) · [Band comparison](MEMBERS.md)

## 4. Does a gap imply a restart?

There is insufficient evidence for that interpretation. Eighteen selected leads per front end contained multiple marked trills with at least half the reference span directly observed in the band. In every eligible gap on those leads (25 / 24), the projected signal was weaker in the gap center than the mean at the adjacent mark centers. The median contrast was about 10.6 dB. The detector had already selected a line there. [Boundary evidence](summary/boundary_cues.tsv)

I therefore measured the raw interiors of all 43 adjacent overlapping-band trill pairs with gaps of 64–500 ms, whether either ear linked them or not. An unconstrained moving-tone search placed 35/43 and 34/43 matched-width mark interiors in the top five of 100 against nearby windows, versus two gaps. On the full gap width it was three. But on the 400 controlled fades vs real stops it had AUC .512. The assay often misses weak continuous sound. [Interior test](RAW_GAPS.md) · [Synthetic](summary/known_gaps.tsv) · [Natural](summary/raw_gaps.tsv)

A second test fit a periodic pitch model to flanks with the gap hidden. It cut median synthetic error from 196 to 120 Hz. Its guarded block-energy AUC rose to .587, falling to .540 in the middle of the gap. An exact pitch oracle reached .736 on guarded blocks. On 114 natural positive controls, a simpler linear interpolation scored highly at 88 sites versus 61 for periodic prediction. Forecasting a simulator's preferred modulation did not transfer. [Forecast protocol](PREDICTION.md) · [Controls](summary/prediction_controls.tsv) · [Natural results](summary/prediction_natural.tsv)

The region readout split 165 / 170 of 400 continuous fades and 235 / 233 of 400 actual stops on the archived single-detector stimuli. Whole outputs already split 118 / 121 fades and 181 / 191 stops. Only 11 / 13 fade splits and seven / six stop splits had the best aligned boundary within a single original parent under the region rule. Those counts include detection and grouping effects. This is a warning about source identity, and it does not evaluate the full new two-ear schedule. [Interventions](summary/stop_pairs.tsv)

## 5. What remains defensible

No new owner judgment is required for these comparisons. The previous probability sample covers its original displays. Even the individual 512 rankers at the broad cutoff include 676 / 631 rows outside that sampling frame. A changed foreground interval or band is a different judgment. [Survey sensitivity](summary/clarity.tsv) gives design estimates only on unchanged historical foreground rows, with extreme assumptions for uncovered rows. It does not supply precision for the new schedule.

**A concrete limit.** At the paired numerical thresholds even an ideal choice among just the current audible stretches on every line could reach at most 215 trills with the reporting margins, or 216 without them. Adding the older trough and whole alternatives lifts that to 229 with at least 751 chirps, using the answers. Both schedules miss the same 33 trills. Of these, 23 have a compatible alternative in the old trough proposal set, but only two could be added without overlapping an existing report on that family. These are individual opportunities before conflicts. [Residual audit](summary/remaining.tsv) Neither a last-minute threshold adjustment nor declaring a faded carrier a new animal would close the gap credibly. The strongest next question is whether relative troughs can supplement absolute audibility without fragmenting a continuous source. [Bounds](summary/band_limits.tsv) · [Handoff](HANDOFF.md)

[Model audit](summary/model_checks.json) · [Independent matches and bounds](summary/verification.json) · [Reproduction](REPRODUCE.md)
