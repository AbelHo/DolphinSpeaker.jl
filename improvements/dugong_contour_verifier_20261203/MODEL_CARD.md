# Dugong chirp and trill verifier

**Status.** Research scanner for human review. The frozen 0.075 pair
uses the mined trace verifier. The exact F2 and F1 cuts are
`0.9921841025352478` and `0.9976769089698792`. On 40 hours of B calibration
the F2 cut recovered 75/149 chirps and 32/74 trills, with 10.47% precision.
The final recall-first cut was infeasible because the admitted pool covered
65/74 trills at its ceiling. Independent confirmation requires fresh recordings
with continuous reference coverage. Opt-in Julia promotion requires independent
fixed-cutoff recall above 90% for each subtype and Raven-relative precision
above 80%. [Frozen model](FROZEN_APRIL.json) · [April results](APRIL_RESULTS.md).

**Lower-floor trial.** The 0.05 event-only freeze provides an additional
recall-first research profile. On held April recordings, the lower-floor
calibration-selected cuts reached 88.61% chirp recall and 90.83% trill
recall at 0.201% precision. The primary 0.075 pair is the preferred
research detector at ordinary review loads. [Lower-floor results](LOWER_FLOOR_RESULTS.md).

**Inputs and outputs.** The detector reads 48 kHz mono WAV or FLAC. The first
stage proposes time–frequency boxes with a confidence and subtype estimate.
A second stage can score the same proposals with local acoustic features or a
two-view network. The scanner returns recording-relative boxes, estimated
subtype, score, a permissive candidate archive, and one Raven table per file.
The event matcher validates location in time. Predicted subtype and band
compatibility have separate diagnostics. [Scanner commands](REPRODUCE.md#scan-new-recordings).

**Data.** The rotating April fits use two source groups, one disjoint calibration
group and one disjoint evaluation group. The final pair fits A+C+D and chooses
cuts for those exact weights on B. Historical June results remain archived and
outside the fit and score process. [Fit specification](EXPERIMENT_PROTOCOL.md).

**Known limitations.** A Raven-unmatched detection has no matching annotated
target. Sparse labels cannot measure biological false-positive prevalence.
Candidate ROC is conditional on the admitted proposals. The event PR and FROC
curves and actual review loads support operational comparisons. The verifier
inherits first-stage ceiling losses. Trace points are diagnostic until checked
against held human marks. [Archived ceiling and smoke](BASELINE.md).

**Owner input.** The 64-item packet includes eight repeats and eight continuous
20-second windows. Confirmed and uncertain intervals, trace points and provenance
form a separate overlay. The original Raven references retain their own
denominators. [Review packet](REVIEW.md).
