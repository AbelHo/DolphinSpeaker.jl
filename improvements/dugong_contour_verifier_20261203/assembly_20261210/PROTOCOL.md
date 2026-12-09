# April event assembly protocol

Historical inputs are the independent April 0.075 held-rotation proposals,
scores and calibrated method choices for box-only and corrected owner
review. Replay the existing 150 entries and 123.31889 hours over the
canonical 834 chirps and 240 trills. A recording uses the matching outer
fit in each role. Reuse one recording-level acoustic pass for both
roles and both verifier fits. Clips and labels are absent from this
pass. Checkpoint paths and original proposal/score identities.

## Frozen methods

- **Baseline** preserves the admitted candidates, scores and exact
  original tie order. Reproduce the published F2 and equal-budget counts
  before interpreting a change.
- **Geometry** greedily retains the highest scoring available box and
  suppresses direct neighbors at time IoU ≥0.50 and band IoU ≥0.35.
  A suppressed neighbor cannot connect the anchor to another box.
- **Representative** uses acoustically associated groups and keeps the
  anchor's original box. **Extent** uses the same anchor and score and
  exports the supported extent. All methods preserve the representative's
  predicted subtype. This tests grouping and boundaries on a common pool.

Use a centered 1024-sample Hann STFT at 48 kHz and 256-sample hop, with
bounded memory and a sliding per-band background estimated within roughly
two seconds of each knot. Local peaks require 6 dB over both sidebands,
and 5 dB over local frequency background after broadband adjustment.
Use up to four maxima in each of four frequency intervals from 250 to
16,000 Hz. Connect mutually unambiguous peaks with a velocity prediction
and bounded frequency step. An ambiguous branch freezes that path,
and resolved separate paths can continue. Allow up to two missing frames.
A track spans at most eight seconds. Assign a proposal directly to its
dominant track only at ≥52% within-box frame coverage, ≥16 points of
coverage margin over the strongest alternative and ≥73% total track fill.
Same-path candidates must directly overlap the anchor's band at IoU ≥0.10.
Short paths below 260 ms also require direct time IoU ≥0.30 with the anchor.
These decisions do not use predictions from neighboring hours or
connect through a chain of boxes. Exact thresholds live in assemble.py.

Extent starts and ends at the supported path endpoints subject to a
candidate-union boundary allowance of 60 ms for multi-box events, with
a minimum extent relative to the anchor. A single-box repair can trim
or extend only locally within the fixed duration guard. Output edges are
on the source sample grid. The frequency envelope comes from the path.
Coordinates, counts and scores remain in the original recording clock.
An unclear or unsupported proposal remains an unchanged singleton.
There is no nuisance veto.

## Evaluation

Process every admitted candidate before choosing review events. Rank
unique representatives by their unchanged score and the original
recording and candidate geometry ordering for score ties. Select the
exact top 247, 1,233 and 6,166 events for both fits and all methods.
Keep 10/h primary. Recount one-to-one time IoU at 0.30 and 0.50.
Measure timing, subtype, date and faint/isolated/high-band outcomes and
paired gained/lost identities. Report duplicates and possible splits and
merges using both time and band. A band-compatible pilot audit preserves
the separate 633/634 selection identities. Audit the reviewed clips
without using review labels to choose groups or geometry.

Compare replay at each unchanged F2 cut to a method-specific F2 cut
from the same original disjoint calibration recording groups. Freeze
those calibration cuts before opening held match results. For
retrospective relative-recall diagnostics at both IoUs, find the
minimum unmatched over thresholds meeting or exceeding both chirp and
trill hits from the corresponding box baseline at its saved F2 cutoff,
and separately at both recalls above 90%. Show the actual achieved
recalls, which may exceed one or both targets. Also report whether an
exact per-type match exists and compare it when available. Label these
cutoffs retrospective. Precision and unmatched are relative to the
Raven reference. The owner review set is detector-selected and is
reported separately as diagnostic evidence.

Report individual feature values and whether there is a qualifying
path for each of the four verified box-level negatives and eight calls.
No feature or nuisance threshold selection uses those outcomes. Preserve
segment IDs when scoring reviewed contour points. Do not interpolate
across owner segment breaks. An alternative box may be used as a
hindsight comparator only.
