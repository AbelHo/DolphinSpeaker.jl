# Acceptance criteria v1 (pre-registered 2026-11-29)

Binding file: `acceptance_v1.json` (this page is a summary). Code: `src/clicker_calibration/acceptance_v2.jl`.
Frozen **before** the criteria were computed on any fit.

A new profile is **always installed**. It is `fitted` when every criterion passes (or does not apply), otherwise
`provisional`, with the reasons and what to record next in the registry entry and the checklist.

| # | Criterion | Pass when | Why this threshold |
|---|---|---|---|
| 1 | Lens coverage | all 9 checkerboard regions ok **and** the lens was measured on this camera | B's Nov profiles borrow A's lens; Off/On boards lack the bottom third |
| 2 | Held-out accuracy | gated held-out penalized median < 3° (≥ 8 events, ≥ 2 blocks); if the held-out set is spoiled, leave-block-out median < 3° (with a warning) | best fits reach 1.5°, uncalibrated 2.3–6.5°; 3° ≈ 100 px |
| 3 | Beats the uncalibrated array | v2 median < baseline median on the same events | Boost A held-out 3.60° vs 3.44°: no benefit |
| 4 | Clicker spread | ≥ 6 of 9 regions with ≥ 3 gated marked clicks | plan PC3; 12–35% of clicks are > 15° outliers, so 1–2 clicks prove nothing |
| 5 | Rotation stability | ≤ 2° from the rig's previous profile, unless a remount is declared or it is the first profile | A varies 0.2–1.2°; B Feb→Nov 3.1–3.6° (suspected remount) |

**Spoiled held-out.** Off 2026-11-25: one 5 s held-out block (block 19) has both rigs pointing about 40° away
from the clicker, and the uncalibrated array is equally wrong (an acoustic anomaly). A held-out block counts as an
anomaly when its baseline and v2 median errors both exceed 15° (≥ 2 events). Then, and only if the held-out
median fails, the leave-block-out statistic is used instead. Nothing is removed from any statistic.

**Disclosure.** I knew the process doc §5 numbers and, while reading the report layout, a few Off A values
(held-out blocks, leave-block-out 3.15°, region counts, lens regions). The plan's draft thresholds were kept
unchanged.
