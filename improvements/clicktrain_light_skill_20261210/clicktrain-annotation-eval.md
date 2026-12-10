# Small-model test of the clicktrain-annotation skill (iteration 1, 2026-12-10)

**Question:** can a much smaller model than the one that built the method (Claude Fable, max effort) follow the skill
and reproduce the light result?

**Setup:** Claude Haiku agents, each given only the skill's path and a requester's message, on the D3 recording
`Two-way_2males_06_10_2025/New_device_short` (135,200 detections). The agents could not ask questions. Their outputs,
grades and timings are in `clicktrain_skill_eval/iteration-1/` in that data folder, with a review page,
`clicktrain_skill_eval/review_iteration-1.html`. The test cases are in `clicktrain-annotation/evals/`.

## Results

| Test case | What the requester said | Checks passed | Time | Tokens |
|---|---|---|---|---|
| `d3-full-recording-defaults` | "find the click trains; I won't be around, use your defaults" | 7 of 7 | 3.4 min | 60,811 |
| `copies-as-second-animal` | "the sequences under 1.5 ms behind a train are the other male: make them trains" | 5 of 5 | 3.9 min | 77,848 |
| `missing-feature-table` | "here are the detections of a new recording" (no feature table) | not run | | |

- **Reproduction**: in both runs the main label files are byte-identical to the original light run (md5
  `7f04107b...`, `4d144526...`; 1,204 trains, 59,774 clicks in trains).
- **Decisions**: the first run applied and reported the four defaults. The second wrote the requester's answers into
  the config (`close_copies: "train"`), pointed the requester to `reading_copies_as_trains/` as their labels, and
  explained that the main labels keep those copies as echo.
- **Discipline**: neither agent wrote labelling code, edited a label file or changed the skill. Each used 13-14 tool
  calls: read the skill, write the config, check the inputs, run the pipeline, read the notes and the review summary,
  reply.
- **Reports**: both replies followed the skill's report template, with the counts, the review lists and the input
  warnings.
- The third case was not run: the session's permission check refused to start its agent. It remains in `evals/`.
- No without-skill baseline was run. Without the skill, a small model would have to invent an algorithm for 135,200
  rows, which is exactly the work the skill replaces. The original light run is the reference, checked by md5.

## What the runs found, and what changed afterwards

Both agents independently reported the same inconsistency: the reading's README said 170 close copies became trains,
while the review list counts 175. Changes after iteration 1:

- `make_reading.py` now reports how many copies became trains, which ones were skipped and why (fewer than 5 of their
  detections still free), and how many sit behind their train or ahead of it; `review.py` and `notes.md` give the
  per-side counts too.
- Separating the sides exposed a bug: when a train had copies on both sides (7 trains), the two copies were merged into
  one train. The corrected reading has 1,374 trains (was 1,367) with the same 67,564 clicks. Against the listener's
  marks it scores the same: 0.73 of clicks in the right train, 0.68 while two trains overlap (main labels: 0.61 and
  0.46). The test cases were updated to 1,374.
- The main labels are unaffected: they are still byte-identical to light's.
