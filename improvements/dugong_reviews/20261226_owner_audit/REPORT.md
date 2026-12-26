# The human review changes the diagnosis

[Comparison and panel browser](results/index.html) · [Next experiment](NEXT.md) · [Reproduction](REPRODUCE.md)

**The short list is useful. The difficult question is which additional calls justify listening.** On a fixed list of 1,233, the human reviewer rated the subtype switch about 91% clear on both front ends. The additional alerts needed to cover faint and isolated calls were about 52–55% clear. Predicted trills in those additional alerts were especially difficult.

**The strongest practical result is a cheaper broad review list.** Protect detections above the original short-list cutoff. For the rest, give equal rank weight to the original score and peak signal power along the moving tone. On the April development recordings, this reached both subtype coverage minima with 13.0% and 13.7% fewer alerts than context at 28/h. Most of the savings disappear when measured in listening seconds. The gain does not extend to automatic event counting or independently verified precision.

## 1. Which review, and how much depends on it?

I used the completed `dugong-review-2026-12-18_(completed).json` as the sole human rating file for this audit. The [versioned copy](inputs/owner-20261218.json) is byte-identical. Its SHA-256 is `fea0b02f40ee93a1dc54a51014a84f5deecb041dcecf6c92b97005df7c5eac50`. All IDs 0–1008 occur exactly once. The embedded digest matches the [frozen sheets](../20261213_contour_identity/results/audit_route/sheets.json). The earlier three-entry custom-label file was excluded. Neither AI reader nor the earlier review of one bout supplies replacement votes.

The export is evidence of panel judgments. It does not record whether the reviewer listened, whether the AI votes were hidden, who was operating the viewer, or which sound in an ambiguous display they meant. The viewer had centered audio and optional wider context. No new images were read here.

The ratings determined the clarity estimates and informed the questions tested. No new classifier was trained. No votes were used as selection features, thresholds or ground truth for event matching. A [separate run](results/without_review.json) reproduced 24 selection and interval artifacts byte for byte in a directory with no ratings, audit keys, reference tables or existing evaluation outcomes. It also blocked access to the historical track label column. The original naming models still depend on historical April training annotations. Developing hypotheses after seeing this review makes these comparisons exploratory.

| Unique displays | Clear | Possible | No call | Other tonal | Unresolved | Total |
|---|---:|---:|---:|---:|---:|---:|
| Real sample | 505 | 74 | 165 | 8 | 35 | 787 |
| Hidden marked | 92 | 5 | 0 | 0 | 1 | 98 |
| Hidden scrambled | 3 | 11 | 106 | 0 | 4 | 124 |
| All | 600 | 90 | 271 | 8 | 40 | 1,009 |

No human rating used speech or handling. All eight “other tonal” notes mention clicks, including tentative identifications. There were 95 notes. Panels 19 and 69 say “chirp” in the note but have structured code N. I kept the codes. Crediting both as clear instead moves the main short switch estimate by 0.08 percentage points and the two new broad estimates by at most 0.04. All 11 exact joins to the older human-vetted bout were rated clear. They remain a single-bout check.

| AI readers on real samples | Human clear | Share |
|---|---:|---:|
| Both clear | 70 / 70 | 100% |
| Only one clear | 245 / 261 | 93.9% |
| Neither clear | 190 / 456 | 41.7% |
| Both possible, within the previous row | 112 / 167 | 67.1% |
| Both no call, within the same row | 6 / 44 | 13.6% |

The [90 disputed changes](results/changed90.tsv) yielded **84 clear, three possible, two no call and one other tonal**. The disagreement was usually about visibility or confidence. A consensus-only negative set would contain many human-clear cases. The 90 were targeted. No population estimate uses that subset alone.

## 2. What the original switch bought

April has 123.21889 eligible hours and 834 chirps plus 240 trills. There are two front ends on these same recordings. Main was trained on June backgrounds and repeat on April backgrounds. The naming fits used four date rotations. The two views share history and are correlated. Nothing in this study reopens the June exam.

The context baseline uses each detected trajectory plus neighboring sounds. The switch uses context for predicted chirps and just the local acoustic score for predicted trills. Its head here means the first 1,233 pooled alerts. Its broad list uses the historical numerical R28 cutoffs. A nominal rate is a calibration budget. Actual held workloads vary.

| Original probability draw | Context clear | Switch clear | Change in points, 90% recording interval | Switch-only vs context-only clear in the sample |
|---|---:|---:|---:|---:|
| Main, short | 90.09% | 90.91% | +0.81 [+0.01, +2.08] | 36/48 vs 26/48 |
| Repeat, short | 91.05% | 91.73% | +0.68 [−0.21, +1.86] | 40/50 vs 32/50 |
| Main, broad | 69.92% | 70.17% | +0.25 [−2.32, +3.04] | 12/50 vs 10/50 |
| Repeat, broad | 67.36% | 68.43% | +1.07 [−0.42, +2.82] | 14/50 vs 13/50 |

Each row uses 200 real sampled alerts with original inclusion probabilities and known list denominators. The last column shows actual votes before weighting. Controls stay out. No automatic credit is given near a mark. For the main short list all changes were read. That is ten extra clear alerts across 1,233. The remaining uncertainty concerns the recording mix and judgment. All four paired lower limits exceed the historical −5 point safeguard. None demonstrates a large improvement.

Four draws produced 1,040 memberships. Reappearing panels share one vote. Two detectors may still show the same physical sound. [Estimation](ESTIMATION.md) separates 5,000 paired recording resamples from finite-population sampling uncertainty. [Exact tables](results/review.json) include both.

### Where clarity drops

| Switch rows | Main | Repeat |
|---|---:|---:|
| First 1,233, weighted clear | 90.9% | 91.7% |
| Extra rows to R28 | 2,007 | 1,908 |
| Additional marks found, chirp / trill | 186 / 63 | 161 / 65 |
| Additional rows, estimated clear | 54.6% | 52.0% |
| Additional predicted chirps, weighted clear | 67.8% | 59.4% |
| Additional predicted trills, weighted clear | 27.3% | 27.8% |

The two extra samples each contain 106 panels. Clear votes on extra predicted trills were only 12/46 and 10/41 before weighting. Their effective sample sizes after weighting were about 28 and 18. The exact percentages are uncertain. The drop from about 89% on predicted trills in the short lists is large. A low rate of clear votes does not establish that every other row is false.

[Main domains](results/june_b2/domains.json) · [Repeat domains](results/april_b/domains.json) · [Panel-level ratings](results/panels.tsv)

## 3. What can be improved without more labels?

First I tested [fixed pooled sizes](DESIGN.md) of 2,838 and 2,759. Every screen protected the first 1,233. Three of 18 reduced policies met the coverage, row and isolation hurdles on both views. Peak power, score plus peak, and score plus replication by the second detector. The latter improved over truncating the original score by 6 and 14 finds at equal size. Shifting the second detector's timeline eliminated this advantage. [Full screen](results/screen.tsv)

I then [transferred numerical thresholds](TRANSFER.md) from each rotation's calibration recordings. Protect R10, consider only R28, then keep 80% of the calibration rows between them. The single-front-end peak rule combines the rank of the original score and the rank of the strongest smoothed power on the trajectory. It uses a feature already measured by the detector. The held recordings receive the same numerical decisions with no quotas.

**Found** counts an assigned reference or one whose band is followed for at least 20 of 40 sample times. **Matched** is maximum-cardinality one-to-one temporal IoU ≥0.30 with summed IoU breaking ties. **Joint** also requires band IoU ≥0.10. Strictly above 90% requires 751 chirps and 217 trills. Each pair below gives chirps / trills.

| Transferred rule | Alerts | Found | Matched | Joint | Isolated found | Listen seconds | Clear |
|---|---:|---:|---:|---:|---:|---:|---:|
| Main context 28 | 3,236 | 765 / 214 | 749 / 181 | 741 / 173 | 74 | 4,149 | 69.9%¹ |
| Main switch 28 | 3,240 | 767 / 221 | 751 / 183 | 743 / 176 | 78 | 4,456 | 68.4% |
| Main reduced score | 2,796 | 754 / 216 | 737 / 179 | 729 / 173 | 76 | 3,840 | 78.4% |
| Main score + replication | 2,778 | 757 / 218 | 740 / 180 | 732 / 174 | 76 | 3,805 | 76.1% |
| **Main score + peak** | **2,814** | **752 / 217** | **735 / 179** | **727 / 173** | **77** | **4,003** | **72.7%** |
| Repeat context 28 | 3,204 | 764 / 214 | 752 / 179 | 735 / 171 | 68 | 4,181 | 67.4%¹ |
| Repeat switch 28 | 3,141 | 765 / 221 | 753 / 187 | 736 / 179 | 75 | 4,312 | 67.6% |
| Repeat reduced score | 2,743 | 754 / 211 | 742 / 178 | 725 / 170 | 70 | 3,752 | 70.7% |
| Repeat score + replication | 2,747 | 759 / 216 | 747 / 182 | 730 / 175 | 73 | 3,763 | 71.6% |
| **Repeat score + peak** | **2,766** | **757 / 218** | **745 / 183** | **728 / 176** | **74** | **3,905** | **72.3%** |

¹ Context uses its own original draw. For all switch subsets I used the dedicated short draw for the head and the broad draw for the rest. This replaces the smaller broad sample of the head. It explains the 68.4/67.6% estimates versus the original 70.17/68.43%. [Exact design](ESTIMATION.md) gives the formula. The estimated finite-sample standard errors for score plus peak are 3.4 and 3.9 points. Using only the broad draw with weighted ratios instead gives 74.6% and 73.3%, with paired changes against context of +4.69 [+1.80, +7.95] and +5.92 [+2.34, +10.26] points. These recording intervals condition on the existing sample and choices.

**The tradeoff matters.** Against context, score plus peak saves 422 and 438 rows, but only 146 and 275 seconds of merged listening windows, or 3.5% and 6.6%. Against switch 28 it sacrifices 15/4 and 8/3 finds. The main list has no spare trill above the coverage minimum. Context 28 itself misses three trills on each view. This does not establish equivalent recall at lower cost.

At equal actual size within each rotation, score plus peak gains two total finds on main and ten on repeat versus the original score. Main loses three net one-to-one matches, repeat gains seven. Omitting one date at a time with selections fixed gives −4 to +4 net finds on main and +3 to +10 on repeat. The dates are few and calls arrive in bouts. Treat the rule as a review candidate and retain the historical comparator.

Counting every possible vote as clear gives 81.1% and 79.7%. That would also credit 11 more scrambled controls. Even under an idealized filter that lost no clear repeat calls, the original broad point estimate gives only 2,149 clear rows in 3,141, at most 77.7% of 2,766. This is a constraint on the point estimate and fixed pool, with sampling uncertainty. Substantial gains need better candidate evidence or fewer alerts.

[Transferred results](results/transfer.tsv) · [Sensitivity](results/sensitivity.tsv) · [Main decisions](results/june_b2/broad_decisions.tsv) · [Repeat decisions](results/april_b/broad_decisions.tsv)

## 4. The hard limit on counting

A single selected trajectory can pass through several marks. If the detector may shorten it to any subinterval, the best possible temporal IoU against a mark is the length of their intersection divided by the length of the mark. The intersection itself realizes this value. I built all such possible edges and assigned **trills alone**, allowing no competition from chirps.

| Optimistic trill maximum | Main | Repeat |
|---|---:|---:|
| R28, full parent interval | 183 | 187 |
| R28, perfect shortening, one interval per parent | 200 | 200 |
| R28, perfect shortening, up to two per parent | 219 | 218 |
| Every parent, perfect shortening, one interval per parent | 211 | 210 |

Thus a better ranker plus perfect endpoint adjustment still cannot reach 217 if a parent gets one shortened interval. The two-interval bound is optimistic. It even allows the chosen subintervals to overlap and knows the references. New tracks, genuinely supported multiple intervals or changed support beyond the original track would be required.

Of the 57 and 53 unmatched R28 trills, 38 and 34 were traversed. All of these had at least 20 observed in-band samples without credit from interpolating gaps. They traced back to 26 and 23 chosen parents. Twenty-eight in each pool shared a witness with another mark. On 35 and 30, every traversing witness was too long for .30 IoU even at perfect alignment. The median witness was 4.84 and 4.75 times the reference duration. The remaining 19 per view were not found at all.

[Main bounds](results/june_b2/capacity.json) · [Repeat bounds](results/april_b/capacity.json) · [Main individual cases](results/june_b2/witnesses.tsv) · [Repeat cases](results/april_b/witnesses.tsv)

### Does local audibility locate separate events?

In the long, unmatched examples, the marked region was typically 5.3 and 4.2 dB stronger relative to neighboring bands than the rest of the same trajectory. The median marked interval ranked at the 91st and 86th percentile of mean local SNR among all equal-length windows on its carrier. The measurements depend on selected examples and sometimes share carriers.

I tested [relative peaks](HIGHLIGHTS.md) and [an absolute visibility threshold](VISIBILITY.md) calibrated on unrelated paths in 200 fit-group backgrounds per rotation. The latter gave 8.80–9.31 dB across rotations. The controls either reflected the intervals within the same parent, preserving length and count, or divided each parent evenly into the same number of intervals. All comparisons use exactly the R28 parents.

| Interval rule | Emitted rows, main / repeat | Trill matches .30 | Trill matches .50 | Joint trill matches |
|---|---:|---:|---:|---:|
| Whole contour | 3,240 / 3,141 | 183 / 187 | 145 / 144 | 176 / 179 |
| Earlier conservative troughs | 3,845 / 3,700 | 207 / 208 | 146 / 148 | 200 / 199 |
| Relative peaks | 3,970 / 3,822 | 164 / 168 | 118 / 117 | 161 / 164 |
| Reflected peaks | 3,970 / 3,822 | 118 / 123 | 67 / 63 | 115 / 116 |
| Uniform at peak count | 3,970 / 3,822 | 184 / 182 | 114 / 128 | 175 / 174 |
| Absolute visibility | 3,499 / 3,389 | 185 / 185 | 149 / 144 | 180 / 180 |
| Uniform at visibility count | 3,499 / 3,389 | 192 / 194 | 138 / 138 | 186 / 187 |

Peaks align better than reflected peaks. Nevertheless they gained 34/33 and lost 53/52 trill matches against whole. Every gained trill was already found. Their positions contain information, while their extent and number are unsuitable for counting. The absolute threshold barely changed the total and lost to the count-matched uniform control at .30.

On 400 matched intervention pairs per front end, relative peaks split 265 continuous fades and 257 two-gesture examples on main, 254 and 250 on repeat. Absolute visibility produced 226/235 and 224/243. The two-gesture examples contained a real pause and phase reset. A similar response to continuous fades rules out interpreting the peaks as reliable separate gestures. These calculations use cached synthetic signals and matched natural backgrounds. No biological ground truth is implied.

[All peak and control rows](results/highlights.tsv) · [Absolute visibility](results/visibility.tsv) · [20,800 intervention rows](results/interventions.tsv) · [Paired outcomes](results/intervention_sources.json)

### Can a smarter choice among the existing rules solve it?

For each parent I allowed an oracle to pick one of nine policies using the answers. Within a policy it can assign each nonoverlapping interval at most once. A binary optimization maximizes distinct reference assignments, also checking the bound when 751 chirps must be preserved. The separate subtype maxima below are optimistic. The oracle pays no penalty for surplus alerts, can pick the ideal rule on every parent and ignores biological validity.

| Parent pool | Best temporal chirps / trills | Best time-and-band chirps / trills |
|---|---:|---:|
| Main transferred score + peak | 759 / 217 | 750 / 210 |
| Repeat transferred score + peak | 759 / 219 | 742 / 210 |
| Main R28 | 772 / 221 | 763 / 213 |
| Repeat R28 | 769 / 222 | 752 / 213 |
| Every main parent | 792 / 228 | 783 / 220 |
| Every repeat parent | 791 / 232 | 771 / 223 |

Even the ideal time-only rule on the reduced main list has no spare trills. Requiring band agreement makes the target impossible under these options on either R28 list. Allowing every parent increases review cost enormously. Requiring the existing predicted subtype as well as band agreement then caps trills at 209 and 212. These limits apply to the tested representations, not to the raw waveform.

[Optimization](oracle.py) · [Exact bounds](results/oracle.tsv) · [Compatible references ignoring collisions](results/compatible.tsv)

## 5. Do the two front ends or phase add enough evidence?

**Pairing.** Before one-to-one conflicts, each R28 front end has compatible time-and-band intervals for 214 trills. Ten references are exclusive to each, so the union has potential for 224. I paired the two R28 lists using time and band only, then kept a single representative from each pair plus strong singletons passing R10.

The [pairing test](FUSION.md) had 2,501 pairs and 142 protected singletons. Choosing the stronger calibrated member gave 2,643 alerts, 756/214 found, 744/181 matched, 733/175 joint and 76.0% estimated clear. Always choosing the main member gave 753/217 found, while preferring the repeat gave 758/214. Thirty-seven additional cross-detector pairs of selected rows had compatible boxes after the primary assignment. They may represent duplicates or overlapping calls. The conclusion is sensitive to which contour is retained. Keeping every singleton raised coverage to 779/226 at 3,880 alerts but diluted clarity to 63.3%. The [complete comparisons](results/fusion.tsv) include the shifted control and same-size single-detector lists.

**Phase.** A [local second phase difference](COHERENCE.md) cancels a constant pitch offset without extrapolating across a long gap. The algebra worked. On the extra predicted trills, power-weighted phase curvature ranked clear votes over the rest with weighted AUC .656 and .692. The identical amplitude weights alone gave .582 and .754. The paired change was +.074 [−.030, +.195] and −.063 [−.189, +.012] across recording resamples. The sign changed, the samples were small, and the trajectory itself was selected on the same audio. There is no persuasive reason to add this feature.

[Main phase controls](results/june_b2/coherence.json) · [Repeat phase controls](results/april_b/coherence.json)

## 6. Decision after the first screens

Keep whole sounds for listening. The subtype switch is useful for the first pass. The extra score-plus-peak queue is suitable for research review when coverage matters and the cost is measured in rows. Do not promote a new count layer, require agreement between ears, train a large generic encoder on these disagreements, or claim a field-qualified detector.

I initially proposed testing whether the raw signal predicts a **missing or incorrectly continued track**. The following two checks changed the priority. [NEXT.md](NEXT.md) gives the final recommendation.

## 7. Follow-up on the proposed waveform test

Before finalizing the recommendation I ran a small version of [the masked prediction proposal](MASKED_PROPOSAL.md). The test used the original raw PCM at all 885 real display centers, including marked controls, and three views of each of 400 interventions. No rating, true pitch, or gap location entered the predictor. The original candidate centers were selected using the audio, so this is conditional on having found a candidate.

I hid 32 or 64 ms of waveform at seven fixed positions per clip. I used nonoverlapping windows from the two visible flanks to predict a distribution over pitch through each hole, then revealed the hidden samples to score that prediction. A constant pitch, a displaced prediction and the strongest measured bin in the revealed audio were controls. The peak is an alternative measurement of evidence, not a forecast. Each run passed 882 checks replacing hidden samples and comparing predictions. [Method](MASKED_TEST.md)

The first version predicted 750 Hz, the lowest bin, in 1,908 of 8,400 primary synthetic windows. The rendered carriers were 2.5–5.8 kHz. A separate clean-tone check worked. A local frequency median had failed to account for narrow background peaks. [One correction](BACKGROUND.md) measured each bin's background on disjoint, more distant samples of the same recording. It reduced those edge predictions to 168. The artificial comparison improved, but the natural result still fell short.

| 32 ms test, AUC | Original moving prediction | Corrected moving prediction | Corresponding simple peak after correction |
|---|---:|---:|---:|
| Fading target vs same bed without it | .466 | .606 | .625 |
| Continuous fade vs stop | .524 | .541 | .518 |
| Human clear vs other on extra predicted trills, main | .642 | .611 | .688 |
| Same comparison, repeat | .351 | .554 | .708 |

The corrected minimum over the seven positions ordered the continuous stimulus above the stop in 56.75% of 400 pairs, with a 90% paired interval of 52.75–60.75%. Across different clips its AUC was only .541. On the real predicted trills the corrected moving-minus-peak differences were −.077 [−.279, +.100] and −.155 [−.472, +.146]. The 64 ms sensitivity gave no consistent advantage either. I would stop the predictive verifier here.

[Original natural results](results/masked_natural.tsv) · [Corrected natural results](results/corrected_natural.tsv) · [Original interventions](results/masked_pairs.tsv) · [Corrected interventions](results/corrected_pairs.tsv)

## 8. Preserve the other measured bands

A more permissive [representation check](SUPPORT.md) asks how much useful information survives in the detector's group of harmonic lines. I generated full and shorter fragments at six fixed scales from the original observed frames. There were 334,770 and 267,740 candidate intervals. The assignment can select disjoint intervals on different lines of the same parent, with no simultaneous reuse. Every unused interval costs zero in this optimistic calculation. An independent interval conflict optimization verified all 42 cases.

| Parent list | Joint maximum on lead, chirps / trills | With measured companions | With companions, time .50 + band |
|---|---:|---:|---:|
| Main score + peak | 744 / 214 | 753 / 223 | 705 / 220 |
| Repeat score + peak | 739 / 211 | 757 / 219 | 691 / 211 |
| Main R28 | 760 / 217 | 769 / 227 | 716 / 223 |
| Repeat R28 | 747 / 214 | 765 / 222 | 700 / 214 |
| All main | 780 / 224 | 789 / 233 | 736 / 229 |
| All repeat | 766 / 224 | 785 / 232 | 720 / 224 |
| Combined R28 with all singletons | 774 / 227 | 784 / 233 | 743 / 228 |

The columns give individual subtype maxima. With companions, the displayed .30 trill maxima remain attainable with at least 751 chirps. This calculation uses a different set of interval candidates from the nine-policy bound. Neither set contains every option from the other. Requiring the inherited subtype as well lowers the reduced lists to 720/213 and 730/207. These are representation limits, not new performance scores.

**What it buys without another fit.** The reduced lists contain 393 and 414 parents with grouped companions. In 21 and 29 cases a previously unavailable mark has a compatible fragment only on a secondary line. Of these, 21 and 24 also have at least 20 observed samples in band. On main, 11 are below the lead and ten above. Linking the observed lines to their existing listening parent would add about 7.6 seconds on each detector if playback extended to encompass every line plus the usual margins.

On the whole reduced queues, 4 chirps and 8 trills on main, 4 and 3 on repeat, have secondary observed support beyond the original found set. All are within the existing wider playback windows. Replacing the secondary line by its own median frequency at the same observed times gives 5/8 and 4/3. Reversing its frequency sequence gives 3/8 and 4/3. This is evidence for keeping the band available to a reviewer. The metric provides little evidence that the detailed movement identifies a new call. None of these diagnostic crossings changes the original found or matched totals.

[Assignment bounds](results/support.tsv) · [Main cases](results/june_b2/secondary_evidence.tsv) · [Repeat cases](results/april_b/secondary_evidence.tsv) · [Independent checks](results/verify_support.json) · [Updated recommendation](NEXT.md)
