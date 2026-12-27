# Handoff: where the dugong work stands

State on 28 December 2026, 07:00. Read [PROGRESS.md](PROGRESS.md) and [PLAN.md](PLAN.md) first, [REVIEW.md](REVIEW.md) for the evidence, and the [map](../../../docs/dugong_research_map.md) for files.

## Done

- **Version 3 of the tool is accepted** and is the default of `../20261212_signal_machine/find_calls2.py` (`weights/names_v3.npz`). Version 2 is still there with `--names weights/names_v2.npz`: taught again with today's code it is the same to the last digit, and its acceptance test passes. Only its "dolphin or dugong?" entries are fewer, because the rule for them became stricter.
- **Everything on the drive without dugongs is heard**: 138 recordings, 110 hours, in `artifacts/more/` (`scripts/more_places.py`). One pinger recording is stored twice on the drive and counts once.
- **Most false dugongs are people talking, then fish** (pictures of random entries, `data/more_places.tsv`).
- **All tables, figures and documents are made with version 3**, and Perlis-Kedah is done: its strict list is empty, the default list has 2.3 entries per hour, as places without dugongs do.
- **The tool measures what sounds beside a line** (`../20261212_signal_machine/beside.py`): `comb` and `beside` of each line, `comb60` of the minute around it. Version 2 ignores them. Kept `heard/` files of version 2 lack them, so a model that needs them makes the tool listen again.

Abel is away for some hours and wants the work to go on without questions, with a report in PROGRESS.md at each milestone. He pushes himself.

## Step 6, version 3: what the trials showed

All at the shortest April list with 90% of chirps and trills found, places judged by models that never heard them:

| | False dugongs in places never heard: all | people talking | Langkawi, Datai | Humpback | Irrawaddy | Added chirps among dolphins: dugong + either | among fish | faint chirps in runs, 12 dB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Version 2 | 4,964 | 3,040 | 907 | 693 | 324 | 85 + 8% | 92 + 0% | 56% |
| All places taught, same measurements (F) | 3,241 | 2,113 | 485 | 377 | 266 | 81 + 10% | 89 + 0% | 65% |
| + `comb`, `beside` (G) | 3,026 | 2,000 | 386 | 371 | 269 | 80 + 12% | 89 + 0% | 65% |
| + `comb60` (B) | 2,317 | 1,381 | 286 | 377 | 273 | 75 + 16% | 85 + 1% | 63% |
| B, no company at all (N) | 3,949 | 1,661 | 433 | 1,725 | 130 | 89 + 4% | 87 + 6% | 76% |
| B, calls also taught among fish and people (D) | 4,363 | 2,468 | 1,183 | 442 | 270 | 77 + 15% | 93 + 0% | 65% |
| B, other sounds 10 times as heavy (Q) | 1,259 | 543 | 139 | 333 | 244 | 64 + 19% | **27** + 16% | 66% |
| Both together, balanced (X) | 1,881 | 1,025 | 255 | 366 | 235 | 80 + 12% | 90 + 1% | 65% |
| X, other sounds 3 times as heavy (X3) | 1,241 | 568 | 133 | 345 | 195 | 77 + 15% | 85 + 5% | 70% |
| **X, 6 times, copies doubled (X6e): chosen** | **1,208** | 458 | 108 | 451 | 191 | 81 + 11% | 86 + 5% | 68% |

X6e finds 768 + 216 April marks in 2,623 entries (86% real) and 115 + 60 June marks in 652 entries (65% real, version 2: 693 entries). Runs of chirps at 7 to 10 kHz: 94 + 3%. Scrambled sound: nothing. Among people talking only 57 + 22% of added chirps are listed (version 2: 89%), which I accept: that is the time when the recorder goes in or comes out.

**What follows from it**

- Numbers to remember: 80% of the marked calls have a `comb` below 2 dB and 95% of the chirps lie in minutes with a `comb60` below 1.7. People talking and fish choruses have 2 to 4.
- More places alone help little against voices. The new measurement halves the rest, and `comb60` is the strongest of the three.
- **Heavier other places alone make the model go by company**: dugongs calling during a fish chorus are lost. The check "among fish and people" (`among_dolphins.py`, parts 15 to 21) shows this, the old checks do not.
- Marked calls must also be taught among fish and voices, but only together with heavier other places. Otherwise the choruses come back.
- Teaching the copies one octave up three to four times as strongly (0.15 to 0.2) keeps runs of high chirps at 94% and wins back the half decibel for faint chirps.
- Estimating the unmarked calls without loudness does not help. Judging each sound without any company gives twice as many false entries.
- Irrawaddy dolphins: the date with 178 sounds improves from 57 to about 20 entries when the other date is taught, the reverse hardly works. The final model hears both.
- Quick mode (3 bags instead of 6, 400 sounds per recording instead of 800) gives the same picture in a third of the time.

**The recipe**: `scripts/recipe.py` (`VERSION3`) and `scripts/teach.py` (`GROUPS`, `everywhere`, `never_heard`). The final model as taught, with 6 bags and 800 sounds per recording, gives 1,320 false entries in `data/scorecard.tsv`. Trials ran from a frozen copy in the scratch folder (`v3/run4.py`, `v3/cards.py`, results in `v3/cards4.json`).

## Step 7, every deployment tests itself: built, being checked

`python find_calls2.py report RECORDINGS RESULTS` writes `RESULTS/report.html`. Committed on 28 December, 07:00. The pages of the three deployments of the dugong site and of Perlis-Kedah are on the drive, next to version 3's results.

**What it rests on**

- **Mistakes per hour are steadier than their share.** Default list: 3.1, 4.0 and 3.3 per hour in the three deployments of the dugong site by Abel's ratings, 0.4 to 3.4 at Langkawi and Datai by models that never heard the place, 2.3 at Perlis-Kedah.
- **The strict list (`clean`) decides.** 0.15 per hour at Langkawi and Datai, 9.6 and 2.7 at the dugong site, 0 at Perlis-Kedah. On dolphin and boat trips it is not strict (18 and 3 per hour), so recordings with ten or more dolphins and minutes with people or fish do not count.
- **The answer** (`report.answer`): recordings with at least three strict entries. None of 84 at places without dugongs, 10 of 98 in June, 33 of 147 in April. Three such recordings make it a yes. Over 33 other choices of the thresholds this stays the same: 0 or 1, 0 at Perlis-Kedah, 9 to 11, 27 to 48.
- **Minutes with people or fish** (`beside.crowds`): at least ten sounds with a mean `comb` of 2 dB. At the dugong site these are the minutes in which people handled the recorder, and one minute in a thousand besides.
- **How long a deployment must be** (`data/how_long.tsv`): no stretch of 20 hours of the dugong site is without a sign, stretches of 10 hours are in 13 to 18% of the cases. So a firm no needs 20 hours that count, a sure yes about 30.
- **Would dugongs have been heard** (`selftest.py`): June's marked calls (`weights/known_calls.npz`, 152 calls in 36 sequences, no sound) are added to 24 pieces of five minutes. At the dugong site itself 96% are listed, and Abel's marks gave 93 and 97%, so the test measures the right thing.

**What is left**

1. **The answers for all places without dugongs**, each by the model that never heard it. They run in the background from the scratch folder `S=/tmp/claude-1000/s/005935580512/scratchpad/s7`: `$S/validate.sh PLACE...`, about a minute each, and `python $S/answers.py -v` lists what is there. So far: Langkawi 2021 and 2025 "No sign of dugongs" (93 and 94% of added calls listed), Irrawaddy 7 July 2023 "cannot answer", because of dolphins. Put the table into REVIEW.
2. **The rebuild test** runs as job `rebuild_test` (`python job.py list` in the tool's folder) in a fresh clone of commit 9e63381, `/tmp/claude-1000/s/005935580512/scratchpad/clone`, with my result folders hidden, `data/` and `figures/` deleted, and all but four of the 138 recordings linked. Those four came out identical. When it has ended, compare with `git diff --stat` there and read `artifacts/logs/`. The clone is older than step 7: `known_calls.py` and `compared.py` were checked by themselves and give the tool's own files.
3. **Documents**: step 7 in REVIEW and PLAN, how long a deployment must be in USAGE, the end of this list in PROGRESS.md. Step 8 (learn the background of a new place) is only needed if added calls are listed clearly less often somewhere. So far 91% at least.
4. A last fresh clone: `find_calls2.py check`, `test_rules.py` (61 rules), and `report` on a few recordings.

The self-test needs 5.4 GB of GPU memory. With three parts of the rebuild the card is full.

## Waiting for Abel, nothing depends on it

| What | Where the answer comes from |
|---|---|
| What he makes of Perlis-Kedah | he looks at `best_sounds/` and decides. The recordings give no sign of dugongs. Never teach with this place |
| Are the high chirps of 13 April 17h dugongs or dolphins? | his message. The tool lists about 105 as dugongs with the remark "dolphins?" |

`vetting/june_second_look.*` holds the 18 June sounds he was unsure about, with more around them. It was made before he decided against more rating. Do not ask for it. If he fills it in anyway, `scripts/vetting.py count` shows both results.

## Decided by Abel

- **No new annotation, no rating rounds.** Work with methods that need none. Existing marks and ratings are a fixed check.
- One heard line is one call. A pause of up to half a second does not split a trill. More than one animal can call at once, so lines at unrelated pitches stay apart.
- Dolphins stay in the output as their own type. What could be either is listed as "dolphin or dugong?".
- Sounds marked "Whistle" at the dugong site are dolphins, apart from slips. The other marks there are right.
- Langkawi has no dugongs. At Perlis-Kedah dugongs were never annotated, so missing labels prove nothing.

## How the tool is put together

| Part | Where |
|---|---|
| Joining lines into calls, machine tones | `one_call.py` in the tool's folder, checked by `test_rules.py` |
| Dugong, dolphin, either or neither | `who` in `name.py`. Listed is what reaches the setting as a dugong, or is more likely than not one of the two animals. `calls` in `find_calls2.py` names a call after its most dugong-like line |
| How high the sounds around a sound are, and the remark "dolphins?" | `around.py` in the tool's folder |
| How the naming model is taught | `scripts/recipe.py`, run by `scripts/teach.py run version3` for every date and group of places held out |
| Settings and chance in percent | `scripts/versions.py make 3 store`. Settings are heard lines per hour in April: 10, 28, 40 (`fixes.RATES`, per version). The two chance curves are fitted to the ratings of April and the verdicts of June |
| Measured numbers | `scripts/fixes.py`, with the tool's own sorting and joining |
| Best sounds, listening test | `rate.py`, used through `find_calls2.py best`, `test` and `count` |
| The page about a deployment | `report.py` and `selftest.py`, used through `find_calls2.py report`. What it compares with is made by `scripts/compared.py`, the bank of June's calls by `scripts/known_calls.py`, both with `store` to put them into `weights/` |
| What sounds beside a line, and in the minute around it (version 3) | `beside.py` in the tool's folder. `beside_site.py` adds it to the lines of April and June, which were heard before it existed |
| All checks of a version at the same share of marks found | `scripts/scorecard.py` |
| Checks with added calls and scrambled sound | `scripts/added.py` and the four scripts that use it, with helpers from the tool's `selftest.py`. They hear once (`hear`, GPU, kept in `artifacts/added/`) and judge any model in seconds (`report`) |
| Self-check | `example.py` draws the sounds, no recording needed |

Measure the surroundings of a sound on the whole recording, before any minutes are cut. Otherwise the numbers differ from the tool's (the acceptance test caught this once).

Whole recordings of 50 minutes take 8 GB of GPU memory each. Run at most two of them side by side, or three scripts that work on 13-minute pieces.

Tried and not worth repeating: teaching with the ratings (no reliable gain), a rule that each sound must be believable alone (costs recall in April), the calling rate of the whole recording as a hint, joining at the pitch ratio 1.5 or 4 (no peak there, `data/ratios.tsv`), other kinds of models for the naming step (`data/learners.tsv`), dolphins as a class without the taught copies (dugongs among dolphins are lost), unmarked sounds of the dugong site counted partly as dolphins (the busy bout of 13 April 20h drifts to "dolphin").

## Rules from Abel

- No large files and no private data in git: recordings, clips, tables that name recordings, his answers. The `.gitignore` here denies everything not listed. `typical_sounds.png` and `calling_diary.png` are allowed exceptions.
- Files kept out of git must be reproducible: `scripts/rebuild.py` makes all of them except his answers. Add new outputs to it.
- Commit only this work, by explicit path. Do not push.

## Open, only if he asks

84 data files from earlier dugong folders that name recordings are on GitHub, some of them private: his ratings (`20261226_owner_audit/results/panels.tsv`, `changed90.tsv`), his verdicts of 14 April, the April marks (`references.tsv`, twice), detection lists and blind-test keys. `20261226_owner_audit/inputs/owner-20261218.json` holds the raw ratings. Some scripts read these files, so keep the local copies if they leave git.
