# Next task: one command that trains the detector, tried on Irrawaddy dolphins

28 December 2026. Agreed with Abel, not started. Read [HANDOFF.md](HANDOFF.md) for the state of the tool.

## Goal

**One command, run by a person, no LLM in the loop.** It takes recordings, and Raven tables where there are any. It trains the naming step, tests itself on trips it has not heard, and stores the new model only if it is not worse. The first real case is a type of its own for Irrawaddy dolphins, using only marks that exist.

What is manual today: folders and groups are written into `more_places.py` and `teach.py`, April's marks are built into `common.py` and the tool's `data.py`, a new class needs new code, and a person reads the scorecard to accept a version.

## What we know about the Irrawaddy whistles

`python scripts/irrawaddy.py` prints this. Two trips, 1.3 hours, 392 marked whistles:

| Trip | Marked | Heard | Listed as dugong by a model that never heard the trip | By version 3, taught with it (no test) |
|---|---:|---:|---:|---:|
| 7 July 2023 | 73 | 60 (82%) | 7 (10%) | 0 |
| 19 August 2023 | 319 | 296 (93%) | 186 (58%) | 3 |

- **The hearing part is good enough.** It hears 91% and need not be trained again. The naming is what fails.
- **Half of the marked whistles (193 of 392) are taken for dugongs** on a trip never heard. The "quarter" in earlier texts counted all heard sounds.
- **Two trips allow one test in each direction, no more.** Teaching with August helped July (57 to about 20 false entries), the reverse hardly. A real proof needs a third trip.

About the marks: the Raven tables lie beside the recordings. The column is `Types of sound`. `W ...` is a whistle, `Har 2` a harmonic. `BP` is a burst pulse or bark, which the tool cannot hear, so it is not a missed whistle. Some marks are on channel 2, while the tool heard channel 1. `Confidence` and `Notes` ("very very faint") can sort out doubtful ones.

## How it could look

`python train_names.py SOURCES.json OUT.npz` in the tool's folder. For each source, the file says:

| Entry | Example |
|---|---|
| `recordings` | a folder |
| `group` | sources of the same trip or days are held out together |
| `marks`, `column`, `labels` | Raven tables, `Notes` or `Label` or `Types of sound`, and which text means which class |
| `unmarked` | what the other sounds may be: `unknown`, or `not dugong` where none live |

**Steps of the work**

1. **Marks from any Raven table into heard lines.** Same matching as `common.count`. First test: April's marks through the new way must give version 3's numbers.
2. **The recipe with sources from the file.** `recipe.py` already does the hard part. Second test: version 3 again from a source file. "The same" means as close as the rebuild came, see the limits below.
3. **A fourth class.** `name.chances` can hold more classes. `name.who`, `find_calls2.calls`, `whole` and `remarks`, `report.py` (`whistled`) and `selftest.judge` assume three, with dolphin as the last column. Give a model a list of class names, and let old models work without it. Versions 1 to 3 must give the same tables as before.
4. **Test by holding out.** Each group is judged by a model that never heard it.
5. **The gate.** Compare with the model in use, print one table and one sentence, store only if it passes, and never over an existing file.
6. **Irrawaddy dolphins as version 4**, then the manual, one page for a person who has never seen the code.

## The gate

A new model may not be worse in any check of `scripts/scorecard.py`: April and June marks found, false dugongs at places never heard, calls added among dolphins, fish and people, high runs, faint calls, scrambled sound. The limits must be fixed **before** the first Irrawaddy model is trained. Teaching version 3 again from slightly rounded numbers gives the size of chance: up to 2 marks, 3% more false dugongs in all, up to about 7% in a single group of places, 1 to 6% of the entries different. Anything within that is no difference.

For Irrawaddy whistles, by a model that never heard the trip: fewer than the 193 of 392 listed as dugongs, and dugong calls added among them still listed. `among_dolphins.py` has that check for humpback dolphins, it has to be made for Irrawaddy.

## What must not go wrong

- **Heavier teaching with other places makes the model go by company**, and dugongs calling during a chorus are lost. The checks with added calls show it, others do not.
- **Never teach with June** (the exam) **or Perlis-Kedah** (nobody knows whether dugongs live there).
- **Unmarked is not "no".** At the dugong site unmarked sounds are partly calls. On an Irrawaddy trip they are partly whistles, but never dugongs.
- **The chance in percent** is fitted to Abel's ratings of dugong calls. Fit it again for a new model. Other classes get none.
- **No new annotation and no rating round.** Existing marks may be used, for teaching and for checks.
- **No recordings and no tables or source files that name recordings in git.** `irrawaddy.py` finds the tables by folder, do the same.
- **Tests that fail on purpose write into the tracked `docs/error.log`.** Remove exactly those entries.

## Open, with what I will do if Abel says nothing

| Question | Default |
|---|---|
| Should others be able to train from a GitHub clone? That needs what was heard at April's site and the 18 other places in git: measurements, times and marks, no sound, about 20 MB or more, with recording names or numbers instead | keep it local, and ask. The command itself works for them with their own recordings |
| One type "Irrawaddy dolphin" beside `dolphin`, or species for all dolphins? | only Irrawaddy. The tool should still say `dolphin` when it cannot tell which |
| Marks of humpback whistles on the drive | use them as a check that they are not called Irrawaddy, not for teaching yet |
| Should `audio_annotatorv2.html` fill `Label` for new annotations? It writes them into `Notes` now | not part of this. The command reads `Notes` or `Label` |
