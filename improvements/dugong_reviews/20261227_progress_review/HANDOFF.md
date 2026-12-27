# Handoff: continue after the listening test

State on 27 December 2026. Read [PLAN.md](PLAN.md) first, [REVIEW.md](REVIEW.md) for the evidence, and the [map](../../../docs/dugong_research_map.md) for files.

## Done

Review, plan, map, listening page and listening test. The review is commit `20aac51` on `dev2`. Abel pushes himself. **The packaged tool is unchanged:** version 2 has only been measured, not built.

## Waiting for Abel

| What | Where the answer comes from |
|---|---|
| Verdicts on 59 June sounds | Notes column of `vetting/june_reel.Table.1.selections.txt` |
| Trills A to D: one call or several? | his message (last four sounds of `listen.html`) |
| Will recordings contain dolphin whistles? | his message. No means: skip step 5 |

Already answered: Langkawi and Perlis-Kedah are free of dugongs.

## When he is back

1. Run `/home/spin/miniconda3/bin/python scripts/vetting.py count [TABLE]`. Give the path if he saved under another name. Check the printed "understood as" line for misspelt notes. **Do not open `vetting/key_open_only_after_listening.json` or draw the test again before that.**
2. Apply the decision table in PLAN.md, step 2. It was fixed before he listened. Add the result to REVIEW.md and PLAN.md.
3. Agree on the trill rule, then build version 2 (below), if he says go.
4. Then step 3 of the plan: corrected calls per hour.

## Building version 2 of `../20261212_signal_machine/find_calls.py`

| Part | Measured in | Detail |
|---|---|---|
| Merge repeats | `scripts/repeats.py`: `same_call`, `merge` | same pitch or ratio 1.5, 2, 3, 4, within 0.10 octave, shifts of up to 2 frames. `listen()` does not keep contours yet, so they must be saved or merged before it returns. The best-scored line leads, the span is the union |
| Drop flat tones | `scripts/fixes.py`: `flat` | pitch span at most 100 Hz and at least 0.3 s long |
| Taught by place | `scripts/teach.py`: experiment `places`, `fit`, `negatives` | all four places, total weight 400, each recording weighted by the square root of its count. Only scores were saved, not the model. Store it with `name.pack`, as `name.learn` does |
| Score cut | `scripts/fixes.py`: `cuts["places"]` | about -2.43, where April dates held out give 2,959 rows before merging. Recompute it, do not copy the old cuts |
| Chance in percent | `scripts/figures.py`: `diary` | logistic fit of his ratings on the held-out score. Fit again for the new scores |
| Trill rule | his answer | joining across pauses must be the same for detections and marks (`repeats.joined`) |
| Repairs around it | PLAN.md, step 1 | self-check on a fresh clone (the example sound is not in git), README precision, `docs/hydromoth_dugong_tonal.md` pointing to the tool, `vetting.py` and `how_loud.py` for any folder |

Accept it only if the tool itself gives the numbers in `data/before_after.tsv`: April 761 chirps and 217 trills in 2,625 rows, June 116 and 61 in 781 rows.

Tried and not worth repeating: teaching with the ratings (no reliable gain), a rule that each sound must be believable alone (costs recall in April), the calling rate of the whole recording as a hint, heavy teaching with dolphins (April chirps fall to 86.5%).

## Rules from Abel

- No large files and no private data in git: recordings, clips, tables that name recordings. The `.gitignore` here denies everything not listed. `typical_sounds.png` and `calling_diary.png` are allowed exceptions.
- Files kept out of git must be reproducible: `scripts/rebuild.py` makes all of them (11 minutes, checked on an empty copy). Add new outputs to it.
- Commit only this work, by explicit path. Do not push.
- Requests for ratings stay at about 59 sounds, as a Raven table.

## Open, only if he asks

84 data files from earlier dugong folders that name recordings are on GitHub, some of them private: his ratings (`20261226_owner_audit/results/panels.tsv`, `changed90.tsv`), his verdicts of 14 April, the April marks (`references.tsv`, twice), detection lists and blind-test keys. `20261226_owner_audit/inputs/owner-20261218.json` holds the raw ratings. Some scripts read these files, so keep the local copies if they leave git.
