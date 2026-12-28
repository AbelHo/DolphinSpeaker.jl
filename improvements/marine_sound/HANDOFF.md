# Handoff: where marine sound stands

State on 28 December 2026, 17:00. Read [PLAN.md](PLAN.md) first (decisions, steps, how the training command works, notes for step 4), then [PROGRESS.md](PROGRESS.md) (what was reported to Abel). This file holds the rest.

**Steps 1 to 3 are done, step 4 has not begun.** No job is running. Everything is committed, nothing is pushed. Abel wants the next report after step 4.

## What to do next

**Step 4, the first model that knows both dolphins.** Everything for it is prepared, no recording has to be heard.

```bash
cd improvements/marine_sound
taskset -c 14-27 uv run marine-sound train --trial --name both_species       # about a quarter of an hour on 14 cores. Start it in the background
```

1. Read its tables, they stay in `local/models/both_species/*.tsv`. What to look at and what to beat stands in [PLAN.md, Notes for step 4](PLAN.md#notes-for-step-4).
2. If it passes and is good: the same with the upper limit at 23 kHz. This first teaches version 3 with the sounds up to 23 kHz, to have something to compare with, so it takes twice as long. The drive has to be connected once, for June's self-test.
   ```bash
   MARINE_SOUND_BINS=480 taskset -c 14-27 uv run marine-sound train --trial --name both_species
   ```
3. Decide on the limit, then run the command without `--trial`. The same sources give the same model again, and it is stored as `weights/names_v4.npz` and becomes the default.
4. Try the stored model as a person would: `run` and `report` on one deployment and one trip, `check`, all tests. Compare April and June with version 3's tables (`tests/compare.py`).
5. Report in PROGRESS.md, then stop: the plan says so. Step 5 is the manual. Ask Abel before giving it to a cheaper agent.

## What is in `local/` (ignored by git, never use `git clean -x`)

| Folder | What | Can it be made again? |
|---|---|---|
| `old/` | step 2: data of the old folders, with `WHAT.md` | no: Abel's June answers. The original is in the old folder |
| `marks/`, `ratings/`, `checks/` | what [old_data_as_sources.py](trials/old_data_as_sources.py) made of it: Raven tables of all sources, his ratings as plain tables, added calls | yes, seconds, with the drive |
| `training/NAME/heard/`, `selftest.npz` | what the tool heard in each source, and June's calls added to it | yes, about an hour with the drive |
| `training_480/` | the same with the upper limit at 23 kHz | yes, the same |
| `models/names_v3/` | version 3 taught again with today's code, and its 8 test models. The training command compares with them | yes, the command does it if they are missing |

## Known, but not in the plan

**The naming step works on any number of species.** `name.who` gives words instead of numbers: `neither`, `dugong`, an animal, a family, or `dolphin or dugong?`. A model without the entry `species` is version 3's kind: neither, dugong, dolphin. Version 3's tables stayed the same for all 248 recordings, its report page too, apart from the sentence about Irrawaddy dolphins.

**The recipe is exact.** With `DRAWS = 1`, seed 0 and the inputs of the old folder it gives the old code's models bit for bit (tried with the final one, and one without a group of places). The number of threads does not matter. One model takes 5 to 9 minutes on one core, depending on what else the computer does. More threads per model hardly help, so the command teaches the models side by side.

**The checks are exact, too.** With the original models of version 3 (old folder, `artifacts/taught/names_version3_*.npz`) `gate.card` gives the old numbers for all 18 places.

**Fingerprints.** Each model lists what it was taught with (`heard`): a hash of the source's name, the path in its folder and the length in seconds. A recording may be heard anew, but a source that gets another name counts as new. `gate.judge` takes the first model that does not have the fingerprint, the final one first.

**Luck in version 3's recipe.** Which voices and fish are drawn as examples decides how a model does where people talk. Over 30 draws, the model without the pinger trip of 24 May 2024 listed 281 to 519 of its sounds as dugongs and 45 to 72% of the dugong calls added there. The original version 3 was the lowest of all, 281 and 45%. So its false dugongs at places never heard (1,362 at the default setting, on today's recordings) are not what the recipe gives on average (about 1,570). It was not the inputs, their order, or the groups: all were tried crosswise. With `DRAWS = 5` the spread is half as large at the same average, for 50% more time.

**Pieces of ten minutes or an hour.** What is measured beside a line (`comb`, `beside`) differs by up to 0.2 dB between them, because the noise level is taken from the piece. Version 3 was taught with places heard in pieces of ten minutes, the tool takes an hour. It did not change the results visibly. Now everything is heard by the tool itself.

**The cuts** come from April's list: 10, 28 and 40 heard lines per hour, by models that never heard the date. Of the marked calls 65%, 98% and 99.7% reach them, in April as in June (70%, 98%, 100%), while the lines per hour are very different (28 and 11 at the default). So the rates only make sense for April, and `lines_per_hour` stays with that source.

**The marks** say "with two harmonics", not "this is the second harmonic". Texts like `w. upsweep. harmonic 1.` are whistles, the box is around the whistle itself. About 11,000 heard lines are marked as humpback dolphins, 370 as Irrawaddy dolphins.

## Tests

```bash
uv run tests/rules.py              # seconds. Naming, joining, report, sources, marks, gate
uv run tests/training.py           # two minutes. The whole training command in a small made-up world, no private data
uv run tests/whole_computer.py     # listening uses the whole computer
uv run tests/compare.py A B        # do two results folders hold the same?
```

## Working rules that are easy to forget

- Commit only own files, by explicit path. Never push, Abel does that. End messages with the attribution lines of the session.
- Another session works in `sync_xdevice/` and `src/sync_rigs.jl`. It asked that each of us stays at about 14 cores and 30 GB while the other is busy: `taskset -c 14-27` on the command line of test runs, never in the code.
- No recording with sounds of June or Perlis-Kedah may teach. No new annotation, no rating round.
- Reports for Abel go into PROGRESS.md, newest first, in plain words.
