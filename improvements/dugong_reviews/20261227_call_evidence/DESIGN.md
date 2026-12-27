# Which additional sounds should earn a row?

This study follows the [multi-resolution decision](../20261226_multiresolution/REPORT.md). It reuses the April development audio, 123.21889 eligible hours with 834 chirps and 240 trills, on both historical front ends. The two runs share recordings and part of their training history. No June exam labels, new annotations, blind images or old review verdicts are used in inference.

## Diagnosis

[Attribution](summary/attribution.tsv) starts from the earlier broad switch at 28/h (R28) and its actual one-interval results. A missed mark is classified by the earliest place that contains a compatible alternative, ignoring assignment conflicts.

* **selected** means another measured interval of a selected family already worked in the old scan.
* **attached** needs the 512 measurements on a selected family.
* **external** would cost at least one other parent if the broad list is protected.
* **absent** has no compatible fragment anywhere in those two views.

Some additional families are real chirps near a run of chirps. Others are isolated. Short high-scoring fragments can also be spurious copies of a call already heard. The previous expansion took the highest new local score per family, even for a reactivated original. It applies an original-scale classifier on a different population. The next question is whether a separate similar sound can corroborate a weak candidate, and how much of the useful evidence is just time proximity.

## First test, without fitting

Keep the original R28 anchors. Allow any remaining original or unclaimed family from the 512 view, retaining its measured lines. Order additional *families*, one new review row each. Use a single lead for the actual decision. Score old leads with their local classifier and new roots with the previously measured 512 local classifier. Require temporally distinct anchor calls for corroboration. Compare

1. the old score only and a nearest independent broad neighbor,
2. a local score plus the rate of nearby calls irrespective of their pitch,
3. the same score plus other calls weighted by similarity of pitch, duration and shape,
4. the same design after rotating anchor times by 37% of the recording and after permuting their descriptions within recording,
5. the original 1,024-sample window at two additional phases in place of the short pass, and a timing control with displaced short lines.

The proposed score uses two exponential kernels with scales 1 and 10 seconds. Compare their sum with the whole-exposure broad intensity, retaining a base rate for isolated signals. Temper local log odds to keep an already common high local score from overwhelming timing. This is an exploratory ranking rule, not a calibrated posterior. Use original cutoffs on each rotation's calibration predictions and again on its held predictions. Choose a numerical threshold with enough room after the protected set on calibration, then transfer without a held quota. Also compare exactly 3,450 pooled rows. Calibration inputs come from the same fit as each held rotation. Protecting every R28 parent tests rescue alone. The old study's primary test and stop decision remain unchanged.

## What would matter?

Use one-to-one time IoU ≥.30 and band IoU ≥.10 and its stricter .50 time challenge. Keep actual outputs separate from a perfect choice of disjoint measured intervals and from historic listening coverage. A change in assignment alone need not find a new sound. Include the extra decisions, seconds of merged playback with ±1 s surrounds, duplication and isolated cases. Check the unchanged 95% *representation* margin of 793 and 228 at ≤3,450 parents on both front ends, stricter gains and controls before considering any interval scorer. The biological goal remains >90% per subtype and >80% independently verified precision at a single frozen setting. The present development archive cannot certify it. New choices outside the old probability sample cannot inherit its precision.

If corroboration does not suffice, distinguish inability to rank a novel family from spending most of the budget protecting an old queue. Any further change in the selection or grouping contract will be recorded separately. Keep all experiments including failures. No implicit free detections in the same playback.
