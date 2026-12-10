# April conditional nuisance ranking

Prespecified seeds are 20261210 for pair sampling and 20261211 for the
template bank. Use the existing four rotations. Each fit uses canonical
Raven labels only on its two fit groups. Generate training examples from
the saved singleton generator fit on the other fitting group. Held and
calibration roles both use the archived two-group generator for that
rotation. Train no supervised mapping from archived verifier scores.
The 12 owner cases and the two named boundary cases enter diagnostics
after the evaluator and operating points are frozen.

Construct shape-confirmed reference examples with joint time IoU ≥0.30,
band IoU ≥0.10, and one compatible target. Subsample up to four proposals
per target. Match up to eight weak background proposals per sample in
the same file, using independent CNN score, duration, midpoint, bandwidth,
and local peak contrast. Avoid any target within 250 ms or another
Raven annotation. Add a small low-weight sample from the remaining
background within each fitting recording, including files without target
annotations. All background labels are weak. No owner-negative cases,
diagnostic contour points, calendar fields, annotation IDs, or file
identities enter the input vector. Upweight represented rare subtypes
through event-level weights, keeping a path for untracked, isolated,
faint or high-frequency proposals.

Compare training on original tabular acoustic features and box geometry
against training on the same rows and old features plus independently
computed morphology. The new bank measures concentration, concurrent
off-band activity, within-band motion, harmonic support, pre/post
continuation, attack and decay from audio. It produces a soft feature
vector even with no stable ridge. Use a compact histogram gradient
boosted classifier with a fixed configuration. Compare a separate
fitting-date positive and matched-background patch bank. The bank
uses modest regularized translations along time and frequency, and
symmetric chirp/trill retrieval so neither reference class is a gate.
Prespecify weighted rank fusions on untouched archived scores rather
than training a stack. The fusions use 55% new morphology and 45% archive,
and a second uses 45% morphology, 20% templates, and 35% archive.
Include old-only, new-only and template-only scores.

Map each new score to a percentile using its own disjoint calibration
distribution. Map fused percentiles back to the archived box-only
calibration score domain for comparison at the saved F2 cut. Treat all
mappings as fixed on held groups. Recalibrate F2 and moderate target-hit
thresholds on calibration labels for each arm. Choose a challenger by
pooled disjoint-calibration F2, favoring fewer components on ties.
Carry all named comparisons to held evaluation without tuning them
there. Equal pooled budgets remain 247, 1,233 and 6,166 distinct events.

Retain archived box-only and reviewed-score extent assemblies as external
controls. For the new scores use the same acoustically supported groups,
with an original-interval safeguard for weak refinements. The safeguard
retains the anchor if the track coverage is below 0.65, or if a
single-anchor repair changes either boundary by over 30 ms. Compare
no assembly and a geometry-only anchor comparator for the selected
ranking. That comparator only groups same-band fragments directly
inside a long candidate or over a same-band gap no longer than 32 ms,
with a maximum reach of the original anchor plus 32 ms. Short separate
boxes cannot join via a chain. Preserve the original box for this
comparator.

Report one-to-one temporal IoU 0.30 and 0.50, band-compatible ceiling,
both subtypes, paired candidate and target identities, dates, timing,
faint/isolated/high-band calls, original and high-recall points, and
the owner, mixed-call background and crossing challenges. Evaluate
the 396-call 10/h development target against the existing 330-call
result. Require >90% for each type and >80% Raven-relative precision
at one frozen setting before even considering a sensitivity claim.
Treat June as frozen historical work and retain April as development.
