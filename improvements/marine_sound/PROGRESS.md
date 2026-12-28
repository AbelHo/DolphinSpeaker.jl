# Progress

Newest entry first. The steps are those of [PLAN.md](PLAN.md).

## 28 December 2026: step 3 is done, one command teaches the tool

**`uv run marine-sound train` listens to new places and trips, teaches a model, tests it, and stores it only if it is as good as the one in use.** No LLM is needed. What it learns from stands in one file, [sources.toml](sources.toml): a new place, trip or species is a few lines there. It takes about ten minutes on 16 cores, plus the time to listen to what is new.

### Does it give version 3 again?

| | |
|---|---|
| The recipe, from the same numbers | the same model, bit for bit |
| Naming, now for any number of species | the same tables for all 248 recordings of the dugong site |
| The checks, with version 3's own models | the old numbers for all 18 places |
| Version 3 taught again by the command | passes all 33 checks. Of the entries at the dugong site 2.6 to 2.9% are other ones, as when the old code taught it again |
| The whole command in a small made-up world, without private data | 11 of 11 rules, in two minutes |

### How a new model is judged

Every place, trip and date is judged by a model that never heard it. A new model has to be as good as the one in use in every check. How much a check may differ by chance was measured before any new model was taught: version 3 was taught eight times.

The checks are those of the plan, and one more that comes by itself with every new place and species: June's dugong calls are added to its recordings, and the tool has to find them there.

**One limit I had to set myself:** version 3 cannot mix up two dolphins, because it does not know them apart. So of the marked whistles of a new species, at most 5% may get the name of another dolphin.

### What I found

- **Version 3 was a lucky draw.** The recipe picks some examples of voices and fish at random. Where people talk on the boat, that decided a lot: over 30 draws, a model listed 281 to 519 sounds of one trip as dugongs, and version 3 was the lowest of all. It also found the fewest of the dugong calls added there, 45%, while others found up to 72%. So its few false dugongs at places it never heard look better than they are: 1,362 on these recordings, while the recipe gives about 1,570 on average. The command now draws five times as many examples. That halves the luck.
- **There are more dolphin marks than the plan knew.** Both pinger trips are marked, too: 24 May 2024 is a third trip with Irrawaddy dolphins, 20 March 2025 one more with humpback dolphins.
- **"Har 2" in a mark means that the whistle has two harmonics.** I had read it as "this is the second harmonic" and left out a third of the humpback whistles in an earlier trial. The boxes show it: they lie at the same pitch as those without that word. If this is wrong, please tell me.
- **The number to beat in step 4:** on trips it never heard, version 3 lists 205 of 453 marked Irrawaddy whistles as dugongs, and 19 of 6,586 humpback whistles.
- **A higher limit helps with humpback dolphins.** Up to 23 kHz the tool hears 84% of their marked whistles, up to 14 kHz only 67%. For Irrawaddy dolphins it changes nothing. Whether dugongs get worse with it is part of step 4.
- **All places without dugongs were heard again**, by the tool itself. Version 3 had been taught with pieces of ten minutes, while the tool takes an hour. That changes some measurements a little, not the results.

**Next is step 4, both dolphin species.** Everything for it is ready.

## 28 December 2026: step 2 is done, the training data is here

**Teaching again needs no recording and nothing from the old folders any more.** `local/old/` holds 70 MB: what was heard in April, June and 138 other recordings, the calls added for the checks, your marks and your ratings. June is only for the exam. Git ignores the folder. What each file is stands in `local/old/WHAT.md`, and [copy_old_data.py](trials/copy_old_data.py) made the copies. The originals are where they were.

Two things are different from what you were told:

- **32 MB were left out.** They are not June, as written in the plan before, but April heard by a second hearing part that nothing needs.
- **Four recordings from Perlis-Kedah stayed out on purpose.** They were in an old folder that version 3 did not use either.

**Next is step 3, the training command.**

## 28 December 2026: step 1 is done, the new folder gives version 3's tables

**I had all 248 recordings of the dugong site heard again from the start: every table is the same as version 3's**, 3,737 entries. Only the column is now called `Label`. The folder needs nothing outside of it, uses the whole computer, and takes about half the time.

### Try it

You need [uv](https://docs.astral.sh/uv/getting-started/installation/), nothing else. Open a terminal in this folder:

```bash
uv run marine-sound check
uv run marine-sound run "MY_RECORDINGS" "MY_RESULTS"
uv run marine-sound report "MY_RECORDINGS" "MY_RESULTS"
uv run marine-sound best "MY_RECORDINGS" "MY_RESULTS"
```

The first command also fetches Python and all packages, about 3 GB. That took a little over a minute here. Until step 5 the [old manual](../dugong_reviews/20261212_signal_machine/USAGE.md) explains the results.

### Compared with the old tool

| What | Result |
|---|---|
| 248 recordings of the dugong site, 205 hours | all tables the same. Of 12,416 heard sounds, 12,413 have the same numbers to the last digit |
| Recordings with 96 kHz and two channels, and with 384 kHz, WAV and FLAC | the same to the last digit |
| `clean`, `complete`, a chance of 70%, another name for the column | the same |
| The page about a deployment with its self-test, the best sounds | the same, pictures and sound included |
| The 82 rules of the old tool | all pass |
| A new computer: only the files that are in git, no old folder, no drive, no network after the installation | works and gives the same tables |

### It uses the whole computer

| Old and new in turns, on this computer while it had other work, too | Old | New |
|---|---:|---:|
| 2.5 hours in four files, with the graphics card | 24 s | 14 s |
| 144 files of one minute | 29 s | 16 s |
| The page about June with its self-test | 64 to 82 s | 35 to 37 s |
| Two busy minutes without a graphics card | 53 to 70 s | 31 s |
| Ten busy minutes without a graphics card | 112 to 140 s | 75 to 84 s |
| 55 busy seconds on four threads, as on a small laptop | 34 s | 26 s |
| Memory of the graphics card for a recording of 50 minutes | 6.9 GB | 4.2 GB |

- **Nothing waits.** While the network hears one recording, all cores read the next ones. Without a graphics card, every core hears its own ten seconds.
- **It takes what is free, and not more.** How much runs side by side follows from the cores and the memory that are free when the work starts. It also respects a limit that was set from outside, as for your long runs.
- **A full graphics card no longer costs a recording.** The tool goes on with less at a time, and if there is no room at all, on the processor. With 3.5 GB of graphics memory three recordings gave the same tables, with 1.8 GB one of their 137 entries was another one.
- **There is nothing to set.** `--batch` is gone, and `--minutes` is only there for trials.

[whole_computer.py](tests/whole_computer.py) checks all of this, also with a card that fills up on the way.

### Different from the old tool

- The Raven tables have the column `Label`. `--label-column` still changes it.
- Errors go into `local/error.log`, not into the repository's log.
- Versions 1 and 2 stayed in the old folder, and so did the listening test, because you want no more rating rounds. The old `test` and `count` also work on the new results.
- The weights are the same files, so they add nothing to the size of the repository.

### Found on the way

- **Three sounds have other late digits.** All three are cut off by the end of their recording. There the old tool read a few numbers beyond the end of its data. The new numbers are right, and no table changes.
- **A nearly full graphics card can change late digits**, in the old tool as in the new one. In my tests no table changed.
- **uv brings its own Python.** Otherwise an active conda environment would have got in the way.
- By the list of packages it can also be installed on Windows and on Macs with Apple chips, not on Macs with Intel processors. I could only try Linux. On Windows it would use the processor, not the graphics card.
