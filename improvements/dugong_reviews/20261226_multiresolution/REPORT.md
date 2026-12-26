# Shorter windows recovered real evidence, but the review queue still lost most of the benefit

[Inspect the 28 shared misses](results/index.html) · [Research exports](README.md#research-exports) · [Decision](results/decision.json) · [Reproduction](REPRODUCE.md)

**Stop before fitting an interval model. Keep the existing ranking.** With all proposals available, a perfect selector could cover more than 95% of both types on both front ends. With at most 3,450 review rows, none of the tested lists supplied that margin. The two-window expansion of the existing broad queue bought **three net one-to-one matches on each detector** when we actually emitted one interval per row. This is a modest improvement on reused April data.

**Keep the observed harmonic bands and, for closer inspection, the 512-sample pass.** The latter recovered most of the missing acoustic evidence. The 256-sample pass supplied two more possible chirp matches on main and one on repeat at unrestricted cost. It added 96,663 and 31,780 candidate families respectively. I would leave it out of routine scanning here.

## What the experiment tests

* April has 123.21889 eligible hours in 149 nonempty recordings, a zero-frame file, 834 marked chirps and 240 marked trills. Main (`june_b2`) and repeat (`april_b`) are different front ends on the same recordings. The historical naming models used different dates for fit, calibration and held predictions. No human review votes, new annotation or June exam labels entered this work.
* The original pass already has a short-window feature on a 256-sample clock. The new 512- and 256-sample transforms move that clock to 128 and 64 samples, respectively. We recompute all eight input channels and use the existing network and slope-aware decoder at the new scales. The control shifts the original 1,024-sample analysis by 64 and 192 samples. Each view used 32,156,482,560 padded network input cells per ear. The number of sparse detections differs sharply. [Scan contract](SCAN.md) · [Timing](results/time.tsv)
* A **parent** is one proposed sound for listening. Its simultaneously observed lines can be harmonics or measurements of the same ridge. We preserve the lines. A parent can support several time-disjoint intervals, but an interval and a reference can each be used once. Simultaneous harmonics cannot count twice within the family.
* A **joint match** has temporal intersection over union (IoU) ≥.30 and frequency-band IoU ≥.10. The stricter check uses .50 time and the same band criterion. A **ceiling** lets the algorithm see the reference boxes to choose the best measured intervals. A **concrete output** commits to one interval per alert before matching. The ceiling ignores the difficulty of picking the right interval, biological identity and the cost of rejecting unused alternatives.
* The [development test](PROTOCOL.md) calls for **793 chirps and 228 trills simultaneously** on both front ends at an affordable burden, plus stronger .50 evidence and controls. This 95% margin would make a selector worth investigating. The field objective remains >90% one-to-one recall per subtype and >80% independently verified precision at one frozen setting.

## 1. Did the finer clock find something missing?

Yes. The [baseline loss analysis](baseline/BASELINE.md) found 28 marked chirps with no original ridge center in their time span on either detector. Of these, 16 lasted under 96 ms and 12 were flagged faint. A second group had an observed ridge but incompatible timing. On main, timing alone ruled out 10 chirps at .30 and 53 at .50. Repeat lost 8 and 66.

| Evidence in the 28 shared misses | Main | Repeat |
|---|---:|---:|
| Either fine pass | 15 | 12 |
| 512 alone | 14 | 12 |
| 256 alone | 10 | 8 |
| Either long repeat | 3 | 5 |
| Fine lines displaced in time | 1 | 0 |
| Fine scan on sign-scrambled audio | 1 | 0 |
| Fine lines inside the original listening windows | 10 | 9 |
| Retained by the primary numerical cut | 6 | 6 |

These are marks with at least one compatible interval before resolving conflicts. On 15 and 11 of the recovered cases, measured points fell inside the marked band for at least half the reference duration. Across all April chirps, the new views supplied previously unavailable compatible evidence on 28 and 25 marks. Every one had at least three directly observed in-band centers on a qualifying interval. Requiring at least half the marked duration reduces the new counts to 21 and 19.

[Shared cases](results/shared28.tsv) · [Main witnesses](results/june_b2/new_support.tsv) · [Repeat witnesses](results/april_b/new_support.tsv) · [Main strata](results/june_b2/strata.tsv) · [Repeat strata](results/april_b/strata.tsv)

### Unrestricted assignment ceiling

Each row keeps the original measurements. Parent counts include all grouped, eligible additional detections. Pair columns give chirps / trills at .30 time and .10 band. The last column reports the **jointly attainable total** at .50 time, since separate subtype maxima sometimes compete.

| Available candidates | Main parents | Repeat parents | Main ceiling | Repeat ceiling | .50 total, main / repeat |
|---|---:|---:|---:|---:|---:|
| Original, all measured bands | 10,661 | 8,529 | 789 / 233 | 785 / 232 | 964 / 943 |
| Two long repeats | 14,335 | 11,156 | 797 / 235 | 798 / 232 | 999 / 981 |
| 256 only | 114,682 | 43,361 | 812 / 236 | 802 / 235 | 1,010 / 994 |
| 512 only | 44,276 | 25,179 | 815 / 238 | 810 / 236 | 1,024 / 1,004 |
| **Both fine passes** | **140,939** | **56,959** | **817 / 238** | **811 / 236** | **1,029 / 1,012** |

Even repeating the long analysis clears the unrestricted .30 margin. The fine passes add 23 and 17 feasible joint matches beyond those repeats. Leaving one date out with decisions fixed retains gains of 14–23 and 10–18. The finer clock helps, particularly at .50. It also creates hundreds of short alternatives per hour. Main tested 1,045,896 intervals with both fine passes.

[Full frontier](results/ceilings.tsv) · [Family assignments](results/families.tsv) · [Paired changes](results/changes.tsv)

## 2. How much survives at review cost?

The **primary** queue protects the earlier score-plus-peak list. New lines can add evidence to existing parents. A genuinely additional or reactivated family costs one row. The strongest new line's frozen local score ranks candidates. Each held group receives numerical cutoffs derived from the correct calibration group, without quotas in held recordings. The [selection contract](PRINCIPLES.md) also defines equal-size diagnostics. R28 means the earlier subtype switch calibrated at 28/h. It actually emitted 3,240 and 3,141 alerts.

| Decision | Rows, main / repeat | Main ceiling | Repeat ceiling | Actual main matches | Actual repeat matches |
|---|---:|---:|---:|---:|---:|
| **Primary numerical transfer** | **3,291 / 3,230** | **771 / 227** | **773 / 223** | **738 / 174** | **739 / 178** |
| Original order at those counts | 3,291 / 3,230 | 772 / 227 | 764 / 224 | 746 / 177 | 735 / 181 |
| Original order at 3,450 | 3,450 / 3,450 | 773 / 228 | 769 / 225 | 747 / 178 | 740 / 182 |
| Protect R28, add long repeats | 3,450 / 3,450 | 776 / 229 | 775 / 225 | 744 / 176 | 743 / 179 |
| Protect R28, add 512 | 3,450 / 3,450 | 781 / 231 | 782 / 226 | 749 / 177 | 748 / 180 |
| Protect R28, add both fine passes | 3,450 / 3,450 | 783 / 231 | 779 / 226 | 751 / 177 | 744 / 181 |

The protected list has a substantial effect. At the numerical transfer point, concrete total changes against the original at equal rows were **−11 and +1**. When preserving R28 and using both fine passes, theoretical gains were +13 and +11. Committing to one actual interval reduced those to +3 and +3. Main gained nine and lost six matches, repeat gained eleven and lost eight. The 90% whole-date resampling intervals for net changes were [−5, +10] and [−5, +11]. Omitting one day could reduce each net gain to zero. There are only eight dates.

Even the R28 expansion increased joint-compatible duplicates from 36 to 62 and 33 to 70. Merged listening windows rose from 4,731 to 4,794 seconds and 4,691 to 4,798. These seconds include the span of the displayed family and one second of context on each side. They exclude navigation and resolving multiple traces. An unmatched alert has unknown status. No precision estimate transfers from the December panel review to these new lists.

[Actual intervals](results/concrete.tsv) · [All workloads](results/workload.tsv) · [Main changes](results/june_b2/exchanges.tsv) · [Repeat changes](results/april_b/exchanges.tsv)

### What do the other bands buy?

At identical 3,450-parent cost, keep R28 and add both fine passes. A single constituent line can still contribute multiple **disjoint** intervals here. This is a ceiling, distinct from the one-interval output above.

| Measurements retained per family | Main .30 | Repeat .30 | Main / repeat .50 total |
|---|---:|---:|---:|
| Anchor line only | 767 / 218 | 754 / 216 | 924 / 901 |
| Add directly aligned same-band traces | 774 / 222 | 765 / 216 | 971 / 952 |
| Retain every measured band | 783 / 231 | 779 / 226 | 988 / 971 |

Same-band timing alternatives improve localization. Retaining the other measured lines adds another 18 and 24 feasible matches at .30. Shifting the old companions while keeping lead lines fixed reduced the unlimited original maxima to 780/224 and 766/224, the same as using leads alone. The timing of the other bands contains information. Their presence does not establish independent calls.

[Harmonic comparison](results/harmonics.tsv) · [Companion tables and Raven files](README.md#research-exports)

## 3. Is a local second pass practical?

I checked both a restriction of the full output and [actual sparse inference](LOCAL.md). The second ran only short-network tiles needed around the original R28 listening windows. Full-file noise estimation and input reads were retained. On these recordings the 512 pass used **3.15% and 3.08%** of the corresponding full network input cells. The 256 pass used **2.71% and 2.61%**. These are ratios of padded network work, not end-to-end speedups.

Across the two views and both detectors, 21,074 of 21,077 local trajectories matched the corresponding full-scan paths exactly, including their recorded odds. The three differences affected no eligible reference at .30 or .50. The restricted run took about 394 seconds on this machine. It supported 798/231 and 793/230 at .30, but required **6,978 and 5,344** candidate families. Filtering the full scan had one fewer family on repeat. The filtered and sparse results therefore agree on attainable coverage without having identical outputs.

The [post hoc cost curves](COST.md) keep R28 and rank additions without references. The first prefix at which perfect interval choice could reach 793/228 needed 14,464 and 13,811 parents on the full fine pass. Restricting candidates to the existing listening windows reduced that to 5,546 and 5,094. At 3,450 the local ceilings were 782/231 and 780/226. The 512-only local list came close on repeat at its full 4,277 rows, with 792/230. These are descriptive crossing points found with the answers. They are not proposed operational thresholds.

The practical use is a second look inside an already opened clip. Extra hypotheses in that clip need judgment, even if the reviewer does not have to open another recording.

[Actual restricted run](results/restricted.json) · [Cost curves](results/cost.tsv)

## 4. Falsification and signal controls

**Accidental structure.** The full fine-only negative controls were added to the unchanged original real lists. With new line times moved by 37% of each recording, the ceilings were 790/233 and 785/232. With independently seeded sign-scrambled recordings they were 791/233 and 785/232. Transferring the *real* numerical cutoff unchanged admitted 12 and 19 extra families on scrambled audio, compared with 477 and 464 on real audio. The [control table](results/controls.tsv) separates these from controls recalibrated to an equal nominal rate. Scrambling also destroys coherent distractors and cannot measure species precision.

**Known sweeps.** I injected 2,400 short sweeps into 400 earlier recorded backgrounds and scored the same time-frequency paths without adding the target. A hit required actual observations near the true pitch. At time IoU .30 and band IoU .10 the fine passes reached 1,425 vs 1,365 on main and 1,412 vs 1,373 on repeat. The matched empty-bed counts were 3 vs 1 and 2 vs 0. The advantage was concentrated in the 24 ms condition, where the fine passes got 129 vs 73 and 127 vs 75 out of 400. At 48 ms the gains were only three and five. Only one newly supported natural chirp per detector was shorter than 48 ms. Duration, energy and sweep speed co-vary in this probe.

**Stops versus fades.** In 400 paired interventions the short passes bracketed 240 and 242 actual stops, up from 203 and 195. They also bracketed 169 and 180 continuous fades, up from 129 and 118. These are opportunities for a decoder to split, not automatic events. More temporal detail did not reliably identify a new emission.

[Challenge design](CHALLENGE.md) · [Sweeps](results/sweeps.tsv) · [Paired wins and losses](results/paired_sweeps.tsv) · [Continuity](results/gaps.tsv)

## 5. Decision and verification

The four components point to the same practical conclusion. **The old representation missed recoverable signal. The hard part is choosing the right additional family and interval cheaply.** Keep the current alert ranking, preserve measured companion lines and consider the 512 pass as optional review support. Skip broad 256 deployment and the conditional scorer fit. Neither automatic counts nor the field precision goal is established.

The [independent certificate](results/certificate.json) rebuilt the raw links and verified 4,240 bounds across 848 combinations using an interval-conflict integer program. The main solver instead enumerates disjoint subsets and combines attainable chirp/trill counts. The [acquisition audit](results/audit.json) checked 2,384 original file scans, 112 transfer decisions at the group and policy level, and 900 Raven tables using a separate graph matcher. The [reproduction guide](REPRODUCE.md) gives the offline rerun, waveform dependencies and exact definitions.
