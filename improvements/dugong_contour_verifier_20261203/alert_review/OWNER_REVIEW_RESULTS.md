# Owner review of 12 April detector alerts

All 12 displayed cases have verdicts. Eight are owner-confirmed calls (four chirps, four trills) and all eight have a marked start, end and frequency contour. Four alerts were marked “No target in box.” The owner subsequently identified water sound in displays 02 and 05. Displays 09 and 11 retain the broader “Diffuse noise” label. [Owner clarification](owner_clarifications_20261210.json) There are 90 contour points, plus 16 boundary marks. The 12 alerts come from 11 recordings. This review is sufficient to start the April event-assembly and error-analysis work.

I checked the packet identity, exported case metadata, unique candidate rows, archived table hashes, box time/frequency coordinates, mark ranges, point order within each segment and containment of all trace points inside the owner's start/end marks. The source export stays in its supplied location. Its SHA-256 is `c9e1517bb08b4d381e6fb18a73492ab98bf64c446f431adb34674bbd12d18e55`. The detector box was visible by design. Cases 01 and 12 in display order also record that the Raven overlay was opened. [Owner export](../artifacts/review/public/human_annotation/april-b409d89fc5282a9d-review.json)

| Display | Export ID | Owner judgment | Detector duration (s) | Owner duration (s) | Contour points |
|---|---|---|---:|---:|---:|
| 01 | case-01 | Part of a trill | 0.593 | 1.168 | 27 |
| 02 | case-08 | Water sound; no target in box | | | |
| 03 | case-07 | Whole chirp; detector predicted trill | 0.138 | 0.113 | 6 |
| 04 | case-03 | Part of a trill | 0.134 | 3.567 | 23 |
| 05 | case-10 | Water sound; no target in box | | | |
| 06 | case-24 | Chirp in a recording with no original chirp/trill labels | 0.127 | 0.077 | 5 |
| 07 | case-14 | Part of a chirp; box starts early and ends early | 0.121 | 0.112 | 5 |
| 08 | case-02 | Whole trill | 1.349 | 1.013 | 13 |
| 09 | case-11 | Diffuse noise | | | |
| 10 | case-15 | Part of a trill | 0.453 | 1.063 | 8 |
| 11 | case-19 | Diffuse noise | | | |
| 12 | case-21 | Whole chirp | 0.114 | 0.053 | 3 |

## What to do with these judgments

- **Assemble and deduplicate trills.** For display 04, the reviewed 3.567 s interval agrees with Raven trill 684 at temporal IoU 0.983. The selected detector box has IoU 0.037 with the owner's interval. Nineteen *other* selected boxes in that file each contain at least one of its marked contour points in both time and frequency; four other boxes already qualify against the owner interval by time alone at IoU 0.30. Test whether a supported single event can replace those fragments without merging separate calls. Retain whole-call examples as controls. Preserve the owner's segment breaks; a long interval between sparse clicks does not guarantee a continuous visible ridge.
- **Keep boundary correction separate from duration extension.** Display 07's box is already longer than the marked chirp. Its temporal IoU is only 0.236 because the alert starts too early and misses the tail. Broadening every box would mishandle this case.
- **Keep explicit negatives local.** Displays 02 and 05 are April 13 reviewed-fit additions; displays 09 and 11 come from the removed and shared alert groups. Use 02 and 05 as confirmed examples of water sound triggering an alert. The reviewer confirmed diffuse noise in 09 and 11 and left its source unspecified. Display 06 supplies the opposite outcome in a file without marked targets. Neither finding can be extrapolated to the full file or to the proportion of true alerts across the archive.
- **Preserve both references.** On display 01 the owner's interval is 1.168 s and the overlapping original Raven trill 64 spans 2.56 s. Use owner boundaries for the reviewed-case comparison and keep the original Raven event for benchmark scoring. The two event conventions can be compared later if they change the choice of assembly method.

These detector-selected examples can diagnose failures and check a prototype. Keep them separate from any claim of independently measured improvement and preserve fitting/evaluation date separation if they are later used for supervision. A later precision/recall claim needs separate, continuously reviewed recordings and a fixed operating point. No additional owner annotation is needed to begin.
