# Raven review of the April clips

The returned table contains **83 selections**. The importer matched every
selection to the companion session and checked the virtual concatenation
against all 64 clip WAVs and their original April recording samples. The
Raven table and audio session remain in the supplied location. Use the
Raven-based workflow for corrections and any additional selections.

| Reviewer observation | Selections |
|---|---:|
| Chirp | 43 |
| Trill | 15 |
| Boat-engine sound | 11 |
| Vocalization harmonics | 13 |
| Uncertain biotic sound | 1 |

Engine annotations indicate approximate boat-engine presence across seven
unique marked review clips. The marked intervals in the original export
retain their coordinates for provenance. The working audit records engine
presence across the full clip. Engine and harmonic labels are diagnostic
because vocalizations can occur at the same time.
The uncertain biotic mark was set aside. Empty portions of the exported
table carry no assumption about review coverage or call absence. No
hand-marked contour points were available.

## Owner-confirmed corrections

The subtype checks below use at least 0.30 time IoU and 0.10 band IoU.
The owner confirmed the chirp labels for these six matching regions.

| Review clip | Raven selections | Clip-local starts | Reviewer | Original |
|---|---:|---|---|---|
| I036.wav | 40–44 | 0.040, 0.626, 1.276, 1.831, 2.449 s | Chirp | Trill, original selections 271–275 |
| I051.wav | 68 | 1.900 s | Chirp | Trill, original selection 148 |

The owner confirmed **selection 17** belongs to **I017.wav**. The working
overlay covers the first 53.52 ms of I017 at 2.61–5.21 kHz. Its original
Raven selection crossed the join between clips. No reviewer chirp or
trill had a strong time-and-band match to an original whistle label.

Twelve rows had possible event-boundary or segmentation differences.
For example, I003.wav selections 10 and 11 overlap different parts of a
single original chirp, selection 716. I041.wav selections 50–53 fall
inside the interval of original chirp 754. These differences were also
set aside. The two presentations of I008/I032 matched on three
selections. Four more marks occurred only on I032. The two
presentations of I052/I055 matched on five selections, with one extra
harmonic on I055. The audit records all eight repeat pairs.

## Paired review experiment

Thirty-seven explicit positive boxes passed the corrected import. They
comprise 28 chirps and nine trills, including 29 agreements with the
original Raven labels, six confirmed subtype corrections and two possible
additions. Review clips selected with the archived detector remain
diagnostic. The corrected subtype replaces the matching original event
label in each eligible fitting group, preserving its identity and source
coordinates. The reviewer box supplies the additional geometric mark.
The official paired score continues to use the original Raven reference.
A supplemental comparison will use the six confirmed subtype corrections.

| Held rotation | Fitting groups | Review boxes available for fitting |
|---|---|---:|
| A | C+D | 27 |
| B | A+D | 24 |
| C | A+B | 10 |
| D | B+C | 13 |

The fitter’s `high` field marks a selection admitted by the import
rules. The reviewer’s own confidence was unspecified in the Raven
export. The split audit verified that each rotation accepted only
items from its fitting groups. The corrected run has its own tag, `raven-20261209-corrected`. It supersedes
the earlier stopped prep run.

- [Complete annotation audit with Raven row IDs and clip-relative times](artifacts/review/raven-20261209-corrected/annotation_audit.json)
- [Split-safe fitting overlay](artifacts/review/raven-20261209-corrected/overlay.json)
- [Owner adjudication](review_adjudication_20261209.json)
- [Corrected trial log](runs/april_raven_review_corrected.log)
- [Verified paired held results](REVIEW_COMPARISON_20261209.md)
