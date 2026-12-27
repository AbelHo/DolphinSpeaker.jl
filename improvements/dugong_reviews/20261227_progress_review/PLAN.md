# Dugong detector: suggested plan

27 December 2026 · Based on the [review](REVIEW.md)

**Stop looking for a better method. Repair the one that works, listen to 59 June sounds, then use it.** Steps 1 to 3 need no annotation and about 20 minutes of your time. Steps 5 and 6 are only worth doing if your question needs them.

## Decisions only you can make

1. **Is a trill with short pauses one call or several?** Listen to the last four sounds in `listen.html`. I suggest: one heard line is one call, and pauses up to half a second do not split it. Reporting seconds of calling next to the number of calls avoids the problem.
2. **Are Langkawi and Perlis-Kedah free of dugongs?** Yes (Abel, 27 December). Step 1 can use those recordings as examples of "not a dugong".
3. **Will the tool be used on recordings that contain dolphin whistles?** That happens wherever dolphins swim near the recorder, at the dugong site or at a new one. If yes, step 5 is needed, because the tool lists whistles as dugong chirps. If no, skip it. It would also help to know whether the sounds marked "Whistle" at the dugong site are dolphins or dugongs. The tool lists 22 of the 26 it hears as dugong calls.

## Steps

| | Step | Who | Time | Done when |
|---|---|---|---|---|
| 1 | **Version 2 of the tool**: three repairs, a chance in percent instead of a raw score, a self-check that works on a fresh clone, corrected manuals, and the two scripts of step 4 made to work on any folder (they only know June now) | agent | about 40 minutes | the numbers below are reproduced by the tool itself |
| 2 | **Listen to June** | you | 20 minutes | the share of real calls in June is known within about 7 points |
| 3 | **First results**: calls per hour, by date and time of day, corrected with step 2 | agent | a few minutes | one table and one picture for all three deployments |
| 4 | **Same routine for every new deployment** | you, 20 minutes. Agent, about 15 minutes | per deployment | its own precision and its own loudness curve are on record |
| 5 | *Only if your recordings contain dolphin whistles:* teach it dolphins | agent | about an hour | dolphin entries fall by 80% and April recall stays above 90% |
| 6 | *Only if faint lone calls matter:* rate 59 weak ones | you, then agent | 20 minutes each | weak lone chirps are listed more often at the same precision |

## Step 1: three repairs, already measured

| | Rows in the list | Chirps found | Trills found | Clear calls |
|---|---:|---:|---:|---:|
| April, tool as it is | 2,959 | 92.0% | 90.8% | 78% (70 to 84) |
| April, repaired | 2,625 | 91.2% | 90.4% | 81% (73 to 87) |
| June, tool as it is | 923 | 93.5% | 96.8% | not known |
| June, repaired | 781 | 94.3% | 96.8% | not known |

- **Merge repeats.** A harmonic or a split piece joins its call. April −11%, June −12%. Two marked trills are lost in April, nothing in June.
- **Drop flat tones.** Almost level lines from engines are removed. That is only 1% of the list, but they include some of the best-scored mistakes. No marked call is lost.
- **Teach it what is not a dugong.** Everything heard at the other places counts as "not a dugong". This is the missing half of the training material, and it is free. Tested on places the model had not been taught with:

| Place | Detections now | After the repairs |
|---|---:|---:|
| Langkawi 2021 | 6 | 3 |
| Perlis-Kedah 2022 | 84 | 46 |
| Langkawi 2023 | 246 | 28 |
| Langkawi 2025, with dolphins | 1,781 | 575 |

Version 2 should also warn when one kind of sound repeats all night at a new place, and ask you to listen to three examples. The April numbers use dates that were held out, but I chose the repairs after seeing April. Step 4 is the real test.

## Step 2: the listening test

`vetting/june_reel.flac` holds 59 sounds in 3.6 minutes, `vetting/june_reel.Table.1.selections.txt` is its Raven table. Write `chirp`, `trill`, `no` or `?` in the Notes column and save. Then:

```bash
/home/spin/miniconda3/bin/python scripts/vetting.py count
```

52 of the sounds are June detections nobody had marked, drawn at random from the sure, the likely and the doubtful ones. The other 7 are moments where the detector heard nothing, so you also learn whether it misses calls. The rule was fixed before anyone listened:

| Real calls in June | What to do |
|---|---|
| 80% or more | The goal is met on a deployment it never saw. Freeze version 2 |
| 65 to 80% | Use it with corrected counts. Look at which kind of mistake dominates |
| under 65% | April's ratings do not carry over. Rate 59 sounds from the next deployment before any more development |

## Step 3: what you can already see

![Calling diary](figures/calling_diary.png)

The detector suggests about 2,000 real calls in April and 500 in June. Per recording there were about nine times more calls outside the morning hours than between 07h and 12h, in both months. Until step 2 is done, treat the June numbers as provisional.

## Step 4: a routine without annotation

1. Run the tool. Keep the score cut, not the rate: the same cut gave 24 detections per hour in April and 11 in June.
2. Add known calls at set levels and see which are listed (`scripts/how_loud.py`). This gives recall for that deployment's own noise.
3. Draw 59 random detections for you to rate (`scripts/vetting.py`). This gives precision.
4. Leave out the minutes when people handle the recorder. In June they talked for ten minutes at the start and again at the end.

## Steps 5 and 6: only if needed

**Dolphins.** 2,089 marked dolphin whistles are already on the drive. Taught with one encounter, the model listed 82 to 89% fewer sounds from the other. But it then found only 86.5% of the April chirps instead of 92%. High chirps suffer most: 36% of those above 7 kHz are lost, against 4% of those below 5 kHz. That is where dolphins whistle, too. Merging harmonics first (step 1) removes part of the overlap. Accept this step only if April chirp recall stays above 90%.

**Faint lone calls.** The detector hears them and the scoring drops them. The cure is ratings in exactly that corner: weak single sounds just below the cut, from quiet recordings. Your existing ratings hardly cover it.

## What to stop

- Splitting trills, shorter windows, two versions at once, larger networks, phase tests.
- New rankings judged on April's marks. The marks cannot tell good lists apart any more.
- Drawing more boxes. Rating detections gives more per minute of your time.

## Working rules

1. **One scoreboard.** Every version reports the same four numbers: marked chirps and trills found, your clear-call share, detections per hour, and detections at places without dugongs.
2. **April and June are for checking that nothing broke**, not for proving that something is better.
3. **Every round ends in the tool or in a written "no".**
4. **Plain names in reports**, so that you can read them without a key.

## What could prove this plan wrong

- Your June verdicts come out far below 80%. Then the April ratings were special, and precision comes first.
- A new deployment has a sound that none of these places had. The routine in step 4 would show it within a day.
