# Dugong base-model qualification decision

**Retain the existing detector for April review. The released DRASDIC model and the tested 48 kHz OpenL3 head both failed qualification.** The real nuisance examples did not outperform the phase-control prompts on the primary equal-budget comparison. This study supplies no evidence that three to five decisions are sufficient for dependable correction of unfamiliar noise on these recordings.

## Frozen DRASDIC on full April

Five existing source prompts per subtype were selected from the fitting groups. Separate recordings supplied speed and cutoff calibration. Native and half-speed inference covered 150 held recording entries (123.31889 hours per speed). At 1,233 review slots, the calibration-selected configuration found **19** annotated events, versus **330** for archived extent assembly and **384** for the morphology–geometry shortlist. The native-only and half-speed-only treatments found 29 and 21 respectively. At the calibration-selected F2 cutoff DRASDIC matched 26/834 chirps and 64/240 trills with 4,503 unmatched alerts. F2 was 0.0506, versus 0.4034 for archived extent at its saved cutoff. The prespecified score grid and decoder did not reach the strict two-subtype recall target. [Held results](APRIL_HELD.md)

The lead independently recounted the frozen F2 cut, the review-10/h export and the corrected-edge default cutoff. As a post-hoc check on the choice of intervals in the review queue, sorting only the 4,593 frozen F2 detections by exported rank and taking the top 1,233 recovered 57 calls (21 chirps, 36 trills). There was no score tie at slot 1,233. The prespecified result remains 19; interval construction matters, but this simpler diagnostic also fell far below both previous controls.

## Three and five local decisions

Source prompts came from April 8–10 and cutoff selection used April 11. Five earlier local decisions from four recordings supplied examples; later recordings contained an independent owner-confirmed water box and diffuse-noise box. The chronological query contained 51 entries, 41.66667 hours, 443 annotated chirps and 59 trills. The lead recounted all nine DRASDIC and encoder 10/h lists (417 slots each) against the canonical intervals at IoU .30 and .50. Archived controls refer to these same hours but had different historical fitting and calibration roles.

| At 417 reviews | Matches at .30 | Matches at .50 |
|---|---:|---:|
| DRASDIC, zero local decisions | 14 | 7 |
| Three decisions, real nuisance / phase control | 18 / 19 | 9 / 9 |
| Five decisions, real nuisance / phase control | 20 / 21 | 8 / 9 |
| Frozen full-band OpenL3 prefix + fitted heads | 32 | 27 |
| Archived extent | 141 | 113 |
| Archived morphology–geometry shortlist | 175 | 149 |

At the fixed source cutoff, the five-decision real arm increased time-IoU .30 matches from 92 to 104 and lowered unmatched alerts/h from 355.20 to 160.18; at .50 the match count changed from 78 to 77. Neither held verified negative was emitted by the zero-decision detector at this cut, so their absence after correction cannot establish successful rejection. On the other water recording, the true water cue had a peak score of .077 versus .084 for its phase control. The real diffuse cue scored both checked chirps higher than the held diffuse box. This diagnostic replay had known examples; the cost of discovering them prospectively is unknown. [Feedback results](LOCAL_FEEDBACK.md) · [Native negative-label check](lead/API_CHECK.md)

## Full-band fallback and conclusion

OpenL3 used a frozen early representation and two logistic frame heads fitted on **65 source chirps and 76 source trills**. At its disjoint-calibration F2 operating point it reached 2.73% Raven-relative precision; at the same 417 reviews it reached 7.67%. This establishes a gain over DRASDIC on these hours, with a larger source-label budget, while the existing shortlist reached 41.97%. Restoring bandwidth with this pretrained prefix and head was insufficient. None of the new configurations reached >90% recall on each type and >80% pooled precision. The result applies to these models, supports and April recordings. [Encoder comparison](ENCODER_COMPARISON.md) · [Reproduction instructions](REPRODUCE.md)
