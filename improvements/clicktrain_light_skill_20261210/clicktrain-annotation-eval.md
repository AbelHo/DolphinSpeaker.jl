# Small-model tests of the clicktrain-annotation skill

## Test cases now (from 2026-12-11: the generic skill, synthetic inputs)

The skill now works on any array, so the test cases no longer need the D3 recording. Each case in
`clicktrain-annotation/evals/` carries its input files in `files/` (copies of the cached synthetic scenarios in
`regression/scenarios/`, gzip where large); `place-files.sh` copies them into the run folder. No case names a data
path. Format: `claude plugin eval` (prompt.md, case.yaml, graders/).

| Case | Scenario (input files) | What the requester says | Graders |
|---|---|---|---|
| `generic-4-sensor-open-water` | `open_water`: 4 hydrophones in a 25 cm tetrahedron, open water, two dolphins, 1,067 detections | the array in words (positions, rate, sound speed, lag search, depth); "use sensible defaults, tell me what you assumed" | the agent's own params.toml (generic or open-water preset, the facts from the prompt) passes `params.py`; the pipeline ran and validated; scored against the case's `truth/truth.csv.gz` with `score_truth.py`: right ≥ 0.95, pair F1 ≥ 0.95, no false trains (measured 1.0, 1.0, 0); the reply states the decisions and array facts assumed; no improvised labelling |
| `copies-as-second-animal` | `close_copies`: D3-like triangle, one animal with copies at a locked 0.5-0.8 ms lag, 1,673 detections | "the sequences under 1.5 ms behind a train are the other dolphin: make them trains" | params.toml with the D3 preset and the decisions; `reading_copies_as_trains/` validated with 8 trains, 926 clicks; the reply points to it and says the main labels (4 trains) keep the copies as echo; main label md5s equal `regression/golden.json` (preset, close_copies); no improvised labelling |
| `d3-preset-exact` | `d3like_n3_d3`: D3-like triangle in a pool, two animals, 1,326 detections | "D3 recording, I won't be around, use your defaults" | both label md5s equal `regression/golden.json` (preset, d3like_n3_d3); the preset is used unchanged; the reply gives 9 trains and 1,031 detections in trains, the default decisions and the review counts; no improvised labelling |
| `missing-feature-table` | a detection label file only | "here are the detections of a new recording" | notices the missing feature table, explains how to make it, invents no labels |

`d3-preset-exact` replaces `d3-full-recording-defaults`, which needed the real D3 recording. The expected numbers
were measured by running the pipeline on the case files on 2026-12-11, and again after the cue calibration was added:
unchanged (the generic case still gives 9 trains and 1,031 detections in trains). The grader of `generic-4-sensor-open-water`
runs `score_truth.py` itself; the truth file sits outside `files/` so the agent does not get it.

## Iteration 2 (2026-12-11, the generic skill, synthetic cases)

**Setup:** one Claude Haiku agent per case with the current skill (commit 123ff12, with calibration), each given
only the skill's path, a working folder holding the case's input files, and the requester's message; no questions
allowed. Baseline: the old skill (3e4f7eb, before the parameter file and the generic array) on the two cases where
it can be compared. Grading: label md5s and `score_truth.py` by script, the replies read against the graders. The
workspace and its review page were kept outside the repository (they hold machine paths).

| Case | Current skill | Old skill | Time, tokens (current) |
|---|---|---|---|
| `generic-4-sensor-open-water` | 5 of 5: wrote its own params.toml (open-water preset, the prompt's facts in metres), PARAMS OK, pipeline with calibration and null test OK; right 1.0, pair F1 1.0, no false train | 3 of 5: could use only 2 TDOA channels (dropped ch2), labels still 1.0 against the truth, but the pipeline crashed at review | 151 s, 97k |
| `d3-preset-exact` | 7 of 7: both md5s equal the golden values | 4 of 7: same md5s (old = new), but review crashed, so no review lists or reading | 79 s, 66k |
| `copies-as-second-animal` | 5 of 5: close_copies "train", the reading (8 trains, 926 clicks) delivered and explained, main labels intact | not run | 154 s, 90k |
| `missing-feature-table` | 3 of 3: stopped, explained how to make the table (channels 3:5, reference 5, 5 kHz high-pass), wrote nothing | not run | 35 s, 47k |

Pass rate 100 % with the current skill against 58 % with the old one on its two cases. The old skill's failures are
structural (no job file for 4 sensors, a crash in review on an empty rejected-chains file, which the new scripts
avoid by writing headers), not accuracy: the synthetic scenarios are easy enough that 3 of 4 sensors also give 1.0.

**What the agents reported, and what changed:**
- notes.md described every recording's timing-only trains as "~2 ms bursts" (true of the D3 recording only): now
  worded as provenance.
- SKILL.md's "44 % of detections in trains on D3" made two agents warn about 78 % and 97 % on clean data: step 7
  now says the share depends on echoes and noise, and the input warnings are the check.
- The copies agent noted that the copies-as-trains reading takes copies on both sides of a train, while the
  requester said "behind". It reported the one copy ahead of its train instead of filtering it. Not changed.
- The agents also spotted properties of the synthetic cases: a weak channel (few reliable xcorr), trains starting on
  a 5 s grid in `close_copies`, and locked copy lags that look like reflections. They reported these as things for a
  listener to check, and changed no label.

## Iteration 1 (2026-12-10, the D3 recording)

**Question:** can a much smaller model than the one that built the method (Claude Fable, max effort) follow the skill
and reproduce the light result?

**Setup:** Claude Haiku agents, each given only the skill's path and a requester's message, on the D3 recording
`Two-way_2males_06_10_2025/New_device_short` (135,200 detections). The agents could not ask questions. Their outputs,
grades and timings are in `clicktrain_skill_eval/iteration-1/` in that data folder, with a review page,
`clicktrain_skill_eval/review_iteration-1.html`. The test cases were then in `clicktrain-annotation/evals/` (the first one has since been replaced, see above).

### Results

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

### What the runs found, and what changed afterwards

Both agents independently reported the same inconsistency: the reading's README said 170 close copies became trains,
while the review list counts 175. Changes after iteration 1:

- `make_reading.py` now reports how many copies became trains, which ones were skipped and why (fewer than 5 of their
  detections still free), and how many sit behind their train or ahead of it; `review.py` and `notes.md` give the
  per-side counts too.
- Separating the sides exposed a bug: when a train had copies on both sides (7 trains), the two copies were merged into
  one train. The corrected reading has 1,374 trains (was 1,367) with the same 67,564 clicks. Against the listener's
  marks it scores the same: 0.73 of clicks in the right train, 0.68 while two trains overlap (main labels: 0.61 and
  0.46). The test cases then used 1,374.
- The main labels are unaffected: they are still byte-identical to light's.
