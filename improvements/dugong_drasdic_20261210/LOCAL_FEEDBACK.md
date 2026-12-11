# DRASDIC local feedback on April recordings

Three or five reviewed decisions improved several comparisons against zero local feedback. The gains were too small to approach the archived detectors, and the phase-randomized control kept pace with the real nuisance prompts. With 417 reviews, seven DRASDIC arms matched 14–21 Raven calls. Archived extent matched 141 and prior research geometry matched 175 on the same recordings. The released detector and tested adapters did not qualify for production. [Full April qualification](APRIL_HELD.md)

## Chronological comparison

The source prompt bank used five chirps and five trills from April 8–10 on D1_080426. Eleven April 11 recordings selected half speed and a sigmoid cut of 0.15, with F2 .2859 versus .2492 at ordinary speed. The 51 query entries from D1_120426 cover 41.66667 hours, including one zero-frame entry, and contain 443 annotated chirps and 59 trills. The five reviewed decisions came from four earlier recordings outside both the calibration and query sets. They comprise three calls, water sound, and diffuse noise. [Fixed feedback panel](lead/CORRECTIONS.md) · [Score verification](LOCAL_SCORE_VERIFICATION.json)

Seven arms shared the same raw per-prompt query logits, 10 ms source grid, source-only rank maps, threshold and minimum-duration rule. The positives-only arms added the reviewed calls to the corresponding source ensemble. Nuisance retrieval used separate water and diffuse prompts. The model saw the entire waveform in the annotated time interval and its surrounding context. Only the marked interval was cued, and the unlabeled surrounding audio entered as background. The sham changed only the phase of the marked nuisance stimulus and preserved the amplitude spectrum. Real and sham adapters subtracted twice the largest nuisance sigmoid from each call logit. Directly marking a `NEG` row in the stock interface does not add a negative query prompt. [Release API audit](lead/API_CHECK.md)

## Fixed source threshold

| Feedback arm | Chirps / trills matched at .30 | Matched at .50 | Alerts/h | Unmatched/h at .30 | Precision .30 | F2 .30 / .50 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Zero local decisions | 73 / 19 | 78 | 357.41 | 355.20 | 0.62% | .0272 / .0231 |
| Three, positives only | 109 / 23 | 98 | 333.53 | 330.36 | 0.95% | .0415 / .0308 |
| Three, real nuisance | 103 / 21 | 94 | 258.94 | 255.96 | 1.15% | .0484 / .0367 |
| Three, phase sham | 96 / 21 | 91 | 200.81 | 198.00 | 1.40% | .0564 / .0439 |
| Five, positives only | 109 / 25 | 100 | 328.68 | 325.46 | 0.98% | .0427 / .0318 |
| Five, real nuisance | 81 / 23 | 77 | 162.67 | 160.18 | 1.53% | .0592 / .0438 |
| Five, phase sham | 94 / 23 | 92 | 194.90 | 192.10 | 1.44% | .0578 / .0454 |
| Archived extent, own saved cut | 263 / 44 | 267 | 36.19 | 28.82 | 20.36% | .4366 / .3797 |
| Prior research geometry, own saved cut | 229 / 38 | 235 | 25.68 | 19.27 | 24.95% | .4337 / .3817 |

The archived rows are historical references restricted to the same query hours. They use their own rotation-specific training dates, calibration and cuts. They are a reference for achievable review burden on these recordings, and the local split does not establish independent evidence for those earlier systems.

At the fixed cut, the five-decision positives-only arm gained 47 target IDs and lost five versus zero feedback at IoU .30. Adding real nuisance retained a net gain of 12 versus zero and reduced unmatched alerts from 14,800 to 6,674. At IoU .50, it gained 22 and lost 23. At five decisions, real nuisance reduced alerts further than the corresponding sham and marginally raised F2 at .30. The sham found 13 more reference calls at .30 and 15 more at .50. Under the five-decision real arm, only four of 45 faint, one of 25 high-band, eight of 24 isolated and one of 14 ≤60 ms reference calls matched at .30. The maximum fixed-cut DRASDIC recall in this panel was 24.6% for chirps and 42.4% for trills.

## Equal review budgets

Every arm filled the same slots. Cells give distinct one-to-one matches at temporal IoU .30 / .50.

| Feedback arm | 2/h · 83 reviews | 10/h · 417 reviews | 50/h · 2,083 reviews |
| --- | ---: | ---: | ---: |
| Zero local decisions | 10 / 5 | 14 / 7 | 19 / 9 |
| Three, positives only | 8 / 4 | 15 / 8 | 28 / 11 |
| Three, real nuisance | 8 / 4 | 18 / 9 | 30 / 11 |
| Three, phase sham | 10 / 6 | 19 / 9 | 33 / 14 |
| Five, positives only | 8 / 4 | 16 / 8 | 29 / 11 |
| Five, real nuisance | 12 / 6 | 20 / 8 | 35 / 13 |
| Five, phase sham | 11 / 6 | 21 / 9 | 36 / 15 |
| Archived extent | 27 / 20 | 141 / 113 | 316 / 277 |
| Prior research geometry | 53 / 43 | 175 / 149 | 289 / 256 |

At 417 reviews, moving from zero to five real decisions gained 11 targets and displaced five. Chirp hits rose from one to eight and trill hits fell from 13 to 12. Precision rose from 3.36% to 4.80%, while the paired sham reached 5.04%. The archived extent and research geometry precision was 33.81% and 41.97% respectively. [Exact target ID changes](local_target_changes.tsv) · [Compact metrics](local_metrics.json)

## Reserved owner checks

Owner checks count temporal overlaps with the reviewed intervals. DRASDIC supplies no frequency limits. Cases and ranks here describe these intervals, and the case selection cannot estimate a population false-alarm rate. The nuisance prompts scored held water and diffuse noise as follows, alongside the confirmed query calls.

| Display and owner class | Water real / sham peak | Diffuse real / sham peak | Best overlapping rank at zero / five real / five sham | Overlaps at 10/h at zero / five real / five sham |
| --- | ---: | ---: | ---: | ---: |
| 02 water | .077 / .084 | .114 / .003 | 15,426 / 6,778 / 6,058 | 0 / 0 / 0 |
| 07 chirp | .054 / .156 | .476 / .014 | 6 / 66 / 32 | 2 / 1 / 2 |
| 08 trill | .077 / .152 | .099 / .010 | 13 / 39 / 45 | 1 / 1 / 1 |
| 09 diffuse noise | .040 / .097 | .186 / .304 | 30,371 / 41,840 / 38,682 | 0 / 0 / 0 |
| 12 chirp | .034 / .162 | .242 / .008 | 4,431 / 5,332 / 8,323 | 0 / 0 / 0 |

No arm emitted either held negative at the fixed threshold. This precludes a demonstrated removal of either negative by feedback. The real water query peaked slightly below the sham on held water. The real diffuse query peaked higher on each checked chirp than on the checked diffuse-negative case. For the display 07 chirp, adding the five-decision nuisance penalty reduced the chirp peak from .173 with five positives to .080 and removed the fixed-cut event. Display 08 remained detected and display 12 remained missed. These cases support a lack of nuisance specificity for the tested prompts and penalty. The stock API audit also found that explicit `NEG` can change the duration heuristic even when its logits stay identical, so all arms held that heuristic fixed.

Log and receipt readback verified 22 calibration passes, all 51 query scores, and all 1,428 Raven waveform tables at both IoUs. The run took 8,735 seconds. Raven-unmatched alerts are annotation-relative. The sampled negatives, call checks and prior-reviewed adaptation decisions do not independently estimate true precision or the cost of finding those exemplars. [Raven readback receipt](LOCAL_EVENT_VERIFICATION.json) · [Full local results](artifacts/local/LOCAL_RESULTS.json) · [Waveform tables](artifacts/local/raven/)
