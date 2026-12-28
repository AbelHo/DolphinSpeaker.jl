# Marine sound: one tool for several species, trained by one command

28 December 2026. Agreed with Abel. Steps 1 to 3 are done, see [PROGRESS.md](PROGRESS.md). Step 4 is next. What else a new session has to know stands in [HANDOFF.md](HANDOFF.md). The dugong tool it grows from is described in its [handoff](../dugong_reviews/20261227_progress_review/HANDOFF.md) and [manual](../dugong_reviews/20261212_signal_machine/USAGE.md).

## Goal

**One command, run by a person, no LLM in the loop.** It takes recordings, and Raven tables where there are any. It trains the naming step, tests itself on trips it has not heard, and stores the new model only if it is not worse. The first run adds two dolphin species. No new annotation.

## Decided by Abel

| | |
|---|---|
| Folder | `improvements/marine_sound`, self-contained, with [uv](https://docs.astral.sh/uv/) as package manager |
| Old folder | `dugong_reviews/` stays as it is, with versions 1 to 3 and the column `Type` |
| Private and large files | only in `local/`, which git ignores. Copy the whole folder to take everything along |
| Raven tables | the column is `Label`. Marks are read from `Notes`, `Label` or `Types of sound`. `audio_annotatorv2.html` writes `Notes` and stays as it is |
| Types in the first run | `chirp`, `trill`, `humpback dolphin`, `Irrawaddy dolphin`, and `dolphin` when it cannot tell which |
| Other species | later, one by one |
| Speed | **the whole computer by default, on any computer, without crashing it.** How much runs side by side follows from the cores and the memory that are free when the work starts. No limits that only suit one computer or one day. Helpers for this are in `computer.py` |
| Reports | in `PROGRESS.md` here. **Stop and report after step 1 and after step 4** |

## Steps

1. **Set up the folder and reproduce version 3. Done.** Report given.
2. **The training data in `local/`. Done.** [copy_old_data.py](trials/copy_old_data.py) copied what version 3 was taught and tested with to `local/old/`, [old_data_as_sources.py](trials/old_data_as_sources.py) put it where the training command looks for it.
3. **The training command. Done.** `uv run marine-sound train`, see below. It gives version 3 again, within chance.
4. **Both dolphin species**, then the same with the upper limit at 23 kHz, see [Notes for step 4](#notes-for-step-4). **Report.**
5. **The manual**, for a person who has never seen the code.

## The training command

**[sources.toml](sources.toml) says what the tool is taught with** and explains its entries. A new place, trip or species is a new entry, not new code. `uv run marine-sound train` then

1. listens to what is new and keeps it in `local/training/NAME`, so recordings are needed only once. It also adds June's known dugong calls to pieces of these recordings (the self-test of the report). So every new place and species gets the check "are dugongs still listed there?" by itself,
2. reads the marks from Raven tables of any kind and prints how it understood every text,
3. teaches a model with everything, and one more without each group of places or dates, side by side on all cores,
4. runs all checks. Every place, trip and date is judged by a model that never heard it. That is no matter of labels: each model carries the fingerprints of the recordings it was taught with,
5. compares each check with the model in use, and stores the new one as `weights/names_vN.npz` only if none is worse by more than chance. From then on it is the default. Nothing is ever replaced. `--trial` never stores.

| File | What is in it |
|---|---|
| `src/marine_sound/sources.py` | the sources file, what is heard, the marks |
| `src/marine_sound/teach.py` | the recipe |
| `src/marine_sound/gate.py` | cuts, the curve for the chance, the checks, the comparison |
| `src/marine_sound/train.py` | the command that joins them, and the store |
| `spread.tsv` | how much each check changes by chance, measured with [spread.py](trials/spread.py) |
| `trials/version3.toml` | the sources of version 3, with which it is taught again as the one to compare with |
| `local/models/names_v3/` | version 3 taught again, and its eight test models |

**The recipe is version 3's**, for any number of species. From the same inputs it gives the same model bit for bit, as long as `DRAWS` is 1. New in it: marks of dolphins count (a species weighs as much as it has marks, but no more than the marked dugong calls), every species is laid over the dugong site equally often, and five times as many examples are drawn (`DRAWS`), because with fewer it was luck how a model does where people talk.

**The gate** checks the marked calls found in April and June and how many listed sounds are real, false dugongs at places never heard, added calls among dolphins, fish and people, high runs, faint calls, June's calls added to every place, scrambled sound, and for each species with marks: how many of its whistles are listed as dugongs, under their name, or as another dolphin. A check passes if it is worse than the model in use by at most three times the spread of a difference by chance. One of 700 equally good results fails. For a species that the model in use does not know, at most 5% of its marked whistles may get the name of another dolphin (`CONFUSED` in `gate.py`, set before the first model was taught).

## What the trials showed

**Irrawaddy whistles** (`irrawaddy.py` in the old folder). 392 are marked in two trips, 1.3 hours. The tool hears 91% of them. A model that never heard the trip lists half of them (193) as dugongs: 7 of 73 on 7 July 2023, 186 of 319 on 19 August 2023. Hearing is good, naming fails.

**Species can be told apart** ([species.py](trials/species.py)). A simple model learned from the marks alone, each trip judged without itself, only sounds that are marked and heard:

| Sounds from | Named correctly |
|---|---:|
| Dugong, April, four groups of dates | 93 to 97% |
| Humpback, seven trips, 2,556 marked whistles without harmonics | 96 to 100% |
| Irrawaddy, 7 July 2023 | 100% |
| Irrawaddy, 19 August 2023 | 60%, 30% called dugong |

It is an easier test than real use. No unmarked sounds took part, and dugongs and dolphins come from different recorders. Leaving out loudness changes nothing. August is weak because only the 48 sounds of July teach the species then.

**The upper limit** ([higher.py](trials/higher.py)). The sound goes to 24 kHz, but the hearing part looks only at 0.56 to 14 kHz (`BINS` in `sound.py`, chosen for dugongs). Irrawaddy whistles fit in. Of the humpback whistles 14 to 42% fit in whole, and 90 to 100% begin there. The same hearing part, not trained again, with the limit at 23 kHz:

| Humpback recording | Marked whistles heard | Pitch range followed, median | False lines per hour in scrambled sound |
|---|---:|---:|---:|
| 14 May 2024 | 65 → 89% | 36 → 46% | 423 → 1,268 |
| 16 March 2022 | 96 → 96% | 55 → 66% | 83 → 109 |
| 10 February 2023 | 96 → 96% | 63 → 69% | 388 → 743 |

So the limit becomes a setting. Take 23 kHz only if dugongs do not get worse. If the false lines are too many, train the hearing part for the whole band. That needs no annotation and about an hour. All sounds must be heard again then.

**About the marks.** They lie as Raven tables beside the recordings. `Har 1` or `harmonics 2` means that the whistle has so many harmonics. The box is around the whistle itself: its pitch is the same as without that word. (The trial above took them for harmonics and left out a third of the humpback whistles.) The two pinger trips are marked as well, in the column `Note`: 24 May 2024 is a third trip with Irrawaddy dolphins, 20 March 2025 one more with humpback dolphins. `BP`, quacks, barks, clicks and buzzes are not whistles, and the tool cannot hear them. Some marks are on channel 2, while the tool heard channel 1. One humpback trip (9 February 2020) has no whistle marked. One of its recordings is a cut-out of another: leave it out.

## Notes for step 4

**[sources.toml](sources.toml) is ready for it**: both species, the marks of all trips, the cut-out recording left out. The three trips with Irrawaddy dolphins are in three different groups, so each test leaves two to learn from.

```bash
uv run marine-sound train --trial --name both_species        # teaches and tests, stores nothing
```

**To beat**, version 3 on trips that it never heard, all marked whistles, also those that are not heard. Taught again it is the same within a few whistles (40 to 46% of the Irrawaddy whistles listed as dugongs, see `spread.tsv`):

| Marked whistles in | Marked | Not heard | Listed as dugongs | as dolphins | as either |
|---|---:|---:|---:|---:|---:|
| Irrawaddy, 7 July 2023 | 73 | 13 | 7 | 16 | 13 |
| Irrawaddy, 19 August 2023 | 319 | 23 | 186 | 7 | 29 |
| Irrawaddy, 24 May 2024, pinger | 61 | 24 | 12 | 7 | 9 |
| Humpback, eight trips | 6,586 | 2,200 | 19 | 4,095 | 252 |

**What to look at** besides the gate: are dugong calls that were added on trips with Irrawaddy dolphins still listed? How many sounds of April and June are now called Irrawaddy dolphin, and what are the 26 lines that Abel marked as "Whistle" in April? Is a species named right on trips it never heard, or only "dolphin"?

**If it does not pass**, the first things to try are the weight of the marks (`teach.py`: as much as their number, at most as much as the marked dugong calls), and how sure the tool must be to name a species (`MUCH` in `name.py`, five times as likely). Choose by the tests on trips never heard, and say in the report how many variants were tried.

**A limit to tell Abel:** the tool knows only these two dolphins. A third species would get one of their names, or "dolphin".

**Then 23 kHz.** `MARINE_SOUND_BINS=480` in front of a command makes the tool listen up to 23 kHz. What it hears then is kept in `local/training_480/`, its models in `local/models_480/`, so nothing mixes. **Everything is heard with both limits already**, self-tests included (only June's self-test up to 23 kHz is missing, the command makes it). [heard_marks.py](trials/heard_marks.py) shows what is gained:

| Marked whistles heard | up to 14 kHz | up to 23 kHz |
|---|---:|---:|
| Humpback, 6,586 in eight trips | 67% | 84% |
| the same, worst and best trip | 42 to 92% | 62 to 96% |
| Irrawaddy, 453 in three trips | 86% | 87% |

So it is worth trying for humpback dolphins, and Irrawaddy dolphins gain nothing. On these trips it then hears 20 to 60% more lines per hour in all. Train with both limits and lay the two `checks.tsv` side by side. The checks in `local/checks` exist only for 14 kHz and are left out by themselves. Take 23 kHz only if dugongs do not get worse. It would then become the constant in `sound.py`, and every results folder has to be heard again.

## What must not go wrong

- **Heavier teaching with other places makes the model go by company**, and dugongs calling during a chorus are lost. Only the checks with added calls show it.
- **Never teach with June** (the exam) **or Perlis-Kedah** (nobody knows whether dugongs live there).
- **Unmarked is not "no".** At the dugong site unmarked sounds are partly calls. On a dolphin trip they are partly whistles, but never dugongs.
- **The chance in percent** is fitted to Abel's ratings of dugong calls. Fit it again for a new model. Other types get none.
- **No new annotation and no rating round.**
- **No recording may be missing from the teaching without a word.** A full graphics card no longer costs one: the tool goes on with less at a time, then on the processor. But a file that cannot be read is still only named. The training command has to stop there, or say it in its result.
- **`git clean -x` deletes `local/`.** Abel's verdicts cannot be made again. The old folder keeps the original.
- **Tests that fail on purpose** wrote into the tracked `docs/error.log`. The new tool writes its log into `local/`.
- **Commit by explicit path, never push.** Abel pushes.

## Not now

Species for more dolphins or whales, clicks, barks and buzzes (they need another hearing part), whistles above 24 kHz (the same hearing part at half speed found 87% of marked humpback whistles once), Apple's graphics chips (prepared, never run on a Mac).
