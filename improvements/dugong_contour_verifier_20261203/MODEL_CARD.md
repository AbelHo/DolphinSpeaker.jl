# Dugong chirp and trill verifier

**Status.** April development and research scanner. The exact frozen pair,
F2, F1 and feasible recall-first cutoffs are published after calibration.
Independent confirmation requires fresh recordings with continuous reference
coverage. Opt-in Julia promotion requires independent fixed-cutoff recall
above 90% for each subtype and Raven-relative precision above 80%.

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
