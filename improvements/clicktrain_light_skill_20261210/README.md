# Click-train annotation skill: the "light" method, made repeatable

`clicktrain-annotation/` is an agent skill (SKILL.md + scripts + reference documents) that labels click trains in an
impulse-detection file the way the "light" agent did. In the December 2026 comparison of five annotations of the D3
recording `Two-way_2males_06_10_2025/New_device_short`, checked against a human listener, light put the most clicks
into the right train. The skill packages that method so that a much smaller model can run it: the algorithm is in
scripts, and the agent's job is reduced to configuring, running, checking and reporting.

## Where it comes from

- The run: `manual_clicktrains_20261112_light/` in the D3 data folder, by the agent `clicktrain-light-1112a`
  (Claude Code, Fable, max effort), 2026-11-12. It worked from the click feature table only and wrote its own
  algorithm (`scripts/tracker.py`, `slowpass.py`, `families.py`, `stage3.py`): pairwise "same path vs chance"
  evidence, chains by dynamic programming with missed clicks, echo families, acceptance calibrated with a time-jitter
  null test.
- The comparison: `reviews/plans/clicktrain-comparison_2026-12-10.md` (repository) and
  `manual_click_comparison/REPORT.md`, `GUIDELINE.md` (data folder).

## What changed from the light run

The labelling algorithm is unchanged. Around it, based on the comparison:

| Change | Why (finding) |
|---|---|
| Paths, channels, sample rate, array shape, minimum train size and the acceptance threshold come from a config file | the original scripts had the D3 paths and channel names written in |
| `profile_input.py`: an input check that stops on mismatched files, and reports where direction is unusable | light found by exploration that ch3/ch4 are 20-45 dB down before ~300 s on D3 |
| Four decisions settled with the requester before labelling (arrival, bursts, minimum size, close copies) | conventions changed the results more than anything else in the comparison |
| `make_reading.py`: a second reading where regular copies at a locked 0.3-1.5 ms lag are trains, not echoes | 113 of light's 215 missed clicks in the listening test were such copies; the listener called them second trains but doubted two of three |
| `review.py`: six listening lists (close copies, timing-only trains, same-interval overlaps, rejected pieces next to trains, missing detections, louder later arrivals) | light's remaining errors sit where a table cannot decide; a person has to listen |
| `report.py`: notes.md written from the outputs | a small model should not compose counts by hand |
| `null_test.py` as a script with a recommendation rule | light's threshold (3.0) came from a null test it ran by hand |

## Validation (2026-12-10, on the D3 recording, 135,200 detections)

- **Reproduction**: the skill's pipeline writes `clicktrains__audacity.txt` and `impulses_relabeled__audacity.txt`
  byte-identical to the light run (md5 `7f04107b...`, `4d144526...`) in about 2 minutes.
- **Null test**: reproduces light's numbers exactly (1,200 chance chains without direction support, maximum 3.27)
  and recommends the same threshold, 3.0.
- **Review lists** reproduce light's own caveats: 322 timing-only trains (10,091 clicks), 85 same-interval overlap
  pairs (19 s).
- **Against the listener's marks** (12 windows, 713 clicks): the main labels score exactly like light in the
  comparison (0.61 of clicks in the right train, 0.46 while two trains overlap); the copies-as-trains reading scores
  0.73 and 0.68 (optimistic: measured on the windows that showed the problem; it fixed three windows and made one
  worse).
- **Small-model runs**: two Claude Haiku agents given only the skill reproduced the light labels byte for byte and
  passed every check (7 of 7 and 5 of 5; 3.4-3.9 minutes, 61k-78k tokens each): `clicktrain-annotation-eval.md`.

## Using it

- As a Claude Code skill: link or copy `clicktrain-annotation/` into `~/.claude/skills/` (or a project's
  `.claude/skills/`). It triggers on requests to find, label or separate click trains.
- Without an agent: follow `clicktrain-annotation/SKILL.md` steps 2-4 by hand
  (`bash clicktrain-annotation/scripts/run_pipeline.sh <out>/config.json`).
- Needs Python 3 with numpy, pandas and numba; the inputs are the detection label file and its click feature table
  (`src/click_features.jl`).
- The test cases are in `clicktrain-annotation/evals/` (format of `claude plugin eval`; they need the D3 data under
  `/media/spin/anas2`).

## Folder

```
clicktrain-annotation/
├── SKILL.md                  the procedure an agent follows (8 steps)
├── scripts/                  the pipeline (run_pipeline.sh) and its parts
├── references/               method.md, findings.md, review_guide.md, feature_table.md
├── assets/config.example.json
└── evals/                    three test cases
```
