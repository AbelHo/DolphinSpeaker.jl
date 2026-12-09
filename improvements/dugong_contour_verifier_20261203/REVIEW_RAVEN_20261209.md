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

Engine and harmonic labels describe sound present in a clip. They were
kept as observations because vocalizations can occur at the same time.
The uncertain biotic mark was set aside. Empty portions of the exported
table carry no assumption about review coverage or call absence. No
hand-marked contour points were available.

## Selections to check

The subtype checks below use at least 0.30 time IoU and 0.10 band IoU.
They identify matching regions with different labels for adjudication.

| Review clip | Raven selections | Clip-local starts | Reviewer | Original |
|---|---:|---|---|---|
| I036.wav | 40–44 | 0.040, 0.626, 1.276, 1.831, 2.449 s | Chirp | Trill, original selections 271–275 |
| I051.wav | 68 | 1.900 s | Chirp | Trill, original selection 148 |

Selection **17** spans the concatenation boundary. It covers the last
28.56 ms of **I016.wav** and the first 53.52 ms of **I017.wav**, at
2.61–5.21 kHz. Please keep the box within the clip where you heard the
chirp. These seven rows were set aside from review supervision. No
reviewer chirp or trill had a strong time-and-band match to an original
whistle label.

Twelve rows had possible event-boundary or segmentation differences.
For example, I003.wav selections 10 and 11 overlap different parts of a
single original chirp, selection 716. I041.wav selections 50–53 fall
inside the interval of original chirp 754. These differences were also
set aside. The two presentations of I008/I032 matched on three
selections. Four more marks occurred only on I032. The two
presentations of I052/I055 matched on five selections, with one extra
harmonic on I055. The audit records all eight repeat pairs.

## Paired review experiment

Thirty explicit positive boxes were eligible after checking provenance,
class and segmentation differences, overlap between clips and repeats.
These comprise 21 chirps and nine trills. Twenty-eight agree with the
original calls and two are possible additions. Clips selected using an
archived detector have ancestry across all four date groups and remain
diagnostic observations. The paired trial uses the established 0.075
rotations and their original Raven evaluation set.

| Held rotation | Fitting groups | Review boxes available for fitting |
|---|---|---:|
| A | C+D | 20 |
| B | A+D | 19 |
| C | A+B | 10 |
| D | B+C | 11 |

The fitter’s `high` field marks a selection admitted by the import
rules. The reviewer’s own confidence was unspecified in the Raven
export. The split audit verified that each rotation accepted only
items from its fitting groups. The final research scanner manifests
are separate from this paired experiment.

- [Complete annotation audit with Raven row IDs and clip-relative times](artifacts/review/raven-20261209/annotation_audit.json)
- [Split-safe fitting overlay](artifacts/review/raven-20261209/overlay.json)
- [Trial log](runs/april_raven_review.log)
