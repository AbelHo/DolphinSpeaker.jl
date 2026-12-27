# Dugong detector: what works, what does not, and why

27 December 2026, updated on 28 December · [Plan](PLAN.md) · [Map of all files](../../../docs/dugong_research_map.md) · Sounds: open `listen.html` in a browser

**The detector finds over 90% of the marked calls, in April and in June. By your ear, 85% of its April list is real, but only 64% of its June list.** April's precision cannot be assumed for a new deployment.

This is version 3 of the tool, from 28 December. You listened to version 1, and its June list fell below the 65% line fixed before. What has changed since:

- **It names dolphins** instead of listing them as dugongs, and lists sounds that could be either as "dolphin or dugong?".
- **It recognises people talking and grunting fish.** At Langkawi and Datai, where there are no dugongs, it lists 2 sounds per hour. Version 1 listed 114.
- **It learned that [without any annotation](#what-is-not-a-dugong-learned-without-annotation).**

At [Perlis-Kedah](#perlis-kedah-all-39-recordings) its strict list is empty: in 32 hours, no sound is clearly a dugong.

Four things are still in the way:

1. **Faint sounds decide the precision.** You were unsure about 18 of the 52 June sounds, and those are the faint ones. If all of them are calls, 80% of the June list is real. If none is, 49%.
2. **Some dugongs are missed when others make noise.** Of calls added during a fish chorus, 84% of the chirps are listed. While people talk next to the recorder it is about 60%.
3. **Irrawaddy dolphins are partly taken for dugongs.** They whistle low, as dugongs do. On a trip the tool has never heard, that happens to a quarter of their sounds.
4. **Single low whistles look like trills**, to the tool and perhaps to the ear. At your site they are rare, about 1% of the list.

Words used here. A **mark** is a box the annotator drew. An **entry** or **detection** is one line of the tool's list. A mark is **found** if a detection overlaps it by at least 0.30 in time, or runs through at least half of it. "You" is Abel. The sound files, the listening page and your answers are on the main machine only, not in git. The section [Files](#files) says how to make the rest again.

## Where it stands

| Version 3, default setting | Goal | April, marks of that date held out | June, never used for teaching |
|---|---|---|---|
| Marked chirps found | over 90% | 93% (772 of 834) | 93% (115 of 123) |
| Marked trills found | over 90% | 92% (220 of 240) | 97% (61 of 63) |
| Real calls in the list, a sound you were unsure about counts half | over 80% | 85% (range 79 to 90%) | **64% (range 58 to 71%)** |
| Real calls, only those you were sure of | | 80% | 49% |
| Entries per hour | | 22 | 9 |

- The short list (`--setting clean`) is 87% real in June. It finds 71% of the marked chirps and 60% of the trills.
- The earlier neural network needed 164,022 detections to find as much in June. This one needs 720.
- June's 186 marks sit in only 8 recordings. Allowing for that, chirp recall could be anywhere from 89 to 100%, trill recall from 94 to 100%.
- The April numbers are the better ones for a reason: every setting was chosen on April.

## June, by your ear

![Your verdicts on unmarked detections, April against June](figures/june_verdicts.png)

You judged 52 June sounds of version 1 that nobody had marked: 17 calls, 18 unsure, 17 not. Together with the marked ones, 61% of its list is real (90% range 54 to 67%). If every unsure sound is a mistake it is 47%, if every one is a call 74%.

- **Your doubts follow loudness.** Half of the unsure sounds peak below 12.5 dB above the background. Three quarters of the sounds you called calls peak above 15.3 dB.
- **They are not chance patterns.** I took the ten June recordings with the most unmarked detections, destroyed every tone in them and kept every snap and splash. The tool had listed 729 sounds there. Afterwards it listed none, in two tries. Ten April recordings gave the same answer ([table](data/scrambled.tsv)). So the sounds you rejected or doubted are most likely real tones. The question is only whose.
- **Mistakes and finds come in bunches.** Half of the unmarked detections are in four recordings. On 21 June at 21h nobody had marked anything. The tool lists 45 sounds there, and you confirmed all three that were drawn. On 22 June at 07h it listed a machine hum, and you rejected all three.
- **You heard nothing it had missed.** You heard no call in the seven random moments without a detection, and both chirps you added were already on its list. Seven moments are too few to say more.

## What versions 2 and 3 change

| | April: entries | chirps, trills found | real | June: entries | of these, while people handled the recorder | chirps, trills found | real, without those minutes |
|---|---:|---:|---:|---:|---:|---:|---:|
| Version 1 | 2,959 | 767, 218 | 84% | 923 | 157 | 115, 61 | 60% |
| Version 2 | 2,737 | 760, 218 | 86% | 735 | 107 | 115, 60 | 66% |
| **Version 3** | 2,748 | 772, 220 | 85% | 720 | **9** | 115, 61 | 64% |

- **In June version 3 has about 260 mistakes, version 2 had 320 and version 1 had 460.** The number of real calls is about 460 in versions 1 and 3 and 410 in version 2. That assumes that nothing in the minutes of handling is a dugong.
- Version 2 joined the parts of a call into one entry and left out machine tones and dolphins. Each step alone is in the [table](data/before_after.tsv).
- Version 3 was taught with 138 recordings from 18 places and trips without dugongs, and it measures what sounds beside each line.
- It drops 6 of the 17 sounds you rejected, 1 of the 18 you doubted, and 1 of the 17 that you called a call.
- The machine hum of 22 June, which you had rejected, is no longer listed as dugongs. 20 of its tones are listed as dolphins instead, which is wrong, too.
- I widened the rule for machine tones after seeing your verdicts, so June cannot confirm that part.
- Perlis-Kedah is never used as "not a dugong". Nobody has looked for dugongs there.

## What is not a dugong, learned without annotation

Nothing at Langkawi or Datai, on a boat trip or among dolphins far from your site is a dugong. That is all the tool was told. Everything it hears there is taught as "not a dugong", without a single label. This is what the default list holds there. Versions 2 and 3 are judged by models that had never heard the place or the trip:

| | Hours | Sounds heard | Version 1 | Version 2 | Version 3 |
|---|---:|---:|---:|---:|---:|
| Langkawi in three years, Datai | 82 | 17,752 | 9,375 | 1,053 | **164** |
| Trips on which people talk | 11 | 10,411 | 7,084 | 3,179 | **555** |
| Humpback dolphins, eight trips | 15 | 48,307 | 45,448 | 702 | **479** |
| Irrawaddy dolphins, two trips | 1.3 | 791 | 425 | 336 | **199** |

[Place by place](data/more_places.tsv). At the same share of April's marks found, the totals are 4,965 for version 2 and 1,320 for version 3 ([all checks side by side](data/scorecard.tsv)).

### People and fish

- **Most false dugongs were people talking on the boat, then grunting fish.** I looked at pictures of random entries. Nothing the tool measured until then described a voice.
- **Voices and grunts are stacks of lines 100 to 600 Hz apart. Dugongs and dolphins make single lines.** Version 3 measures how strong such a stack is beside each line, and in the minute around it. For 95% of your marked chirps that second number is below 1.7 dB. While people talk or fish sing in chorus it is 2 to 4 dB.
- **More places alone did not solve it.** Taught with all of them but without the new measurement, the tool still had two thirds of the false entries.
- **Heavier teaching with those places went wrong.** It cut the false entries to a quarter, but then only 27% of the chirps added during a fish chorus were listed. The model had gone by company instead of by the sound. So marked calls are also taught in the company of fish and voices.
- **What is left is a small loss.** Of added chirps as loud as typical marked ones, 84% are listed during a fish chorus (version 2: 92%), and 59% while people talk (89%) ([table](data/among_fish_and_people.tsv)). I accept the second, because it is the time when the recorder goes in or comes out.

### Dolphins

You will record where dolphins whistle, so the tool has to tell them apart. It lists them as a type of their own.

- **On eight trips with humpback dolphins, 92% of what it lists is named dolphin**, 6% "dolphin or dugong?" and 1.5% dugong. It had never heard these trips. They were made between 2020 and 2024 with two kinds of recorder.
- **Irrawaddy dolphins are harder.** Their whistles lie at 4 to 6 kHz, last about half a second, and look like trills. A quarter of their sounds are listed as dugongs, before 42%. The finished tool has heard both trips and should do better, but I cannot test that.
- **How it learned that.** A stretch with at least ten sounds a minute, 40% of them above 7 kHz, is taught as dolphins. None of the 2,089 marked whistles was used.
- **Company alone misleads.** An early attempt dropped runs of high dugong calls, because it went by the pitch of the sounds around. Now marked calls are also taught an octave higher and with dolphins around them, and whistles are also taught one at a time.
- **Runs of high calls are listed.** I moved known dugong chirps up to 7 to 10 kHz and added them to quiet recordings. 94% are listed as dugongs. At 9 to 12 kHz it is about half, and most others are "dolphin or dugong?" ([table](data/high_runs.tsv)).
- **Dugongs among whistling dolphins are mostly kept.** Of added calls as loud as a typical marked one, 64 to 84% of the chirps and 80 to 88% of the trills are listed as dugongs, and 80 to 93% and 88 to 95% together with "dolphin or dugong?". At most 5% are called dolphins ([table](data/among_dolphins.tsv)).
- **"Dolphin or dugong?" is short at your site:** 96 entries in April and 2 in June. A sound is listed there only if it is more likely than not one of the two animals.
- **13 April, 17h, at your site:** the tool lists about 105 sounds as dugongs, most of them at 7 to 10 kHz, and writes "dolphins?" next to the recording. They come every 0.4 to 0.45 seconds as dugong chirps do, and you once rated one of them a clear chirp. The annotator wrote only "possible whistle". Your ear decides.
- **Single low whistles still get in.** You say that the sounds marked "Whistle" at your site are dolphins. The tool hears 26 of them and lists 23 as dugongs. Most lie at 2 to 3 kHz with little around them, just like trills. In December you rated two of them as clear dugong calls, so the ear may not settle it either.

### Your answer about trills

**One heard line is one call.** For B you heard one long call, for C most likely one, and the tool follows each as one line. D stays open: the tool follows a faint line through the pause and lists one call. Since snaps can mask part of a call, a pause of up to half a second does not split a trill.

In A you heard more than one animal, and the numbers agree. The upper line runs at 1.67 times the pitch of the long lower one, so it is no harmonic, as my caption had claimed. This also exposed a fault in my first joining rule. It accepted a ratio of 1.5, but there is no peak there: the meaningless ratios next to it joined just as many pairs. At twice the pitch there is a clear one ([table](data/ratios.tsv)). The tool now joins lines only at the same, twice or three times the pitch.

### Sampling rate, other models, and dolphins as a class

Your questions of 27 December, tested.

- **The sampling rate does not matter from 44.1 kHz up.** Your site was recorded at 48 kHz, all other places at 384 kHz. Everything is converted to 48 kHz first. The same ten minutes stored at 44.1 to 384 kHz give the same list. At 32 kHz 6% of the calls are lost, at 16 kHz 14% ([table](data/rates.tsv)).
- **The model did not learn "converted" instead of "not a dugong".** Known dugong calls added to converted recordings from Perlis-Kedah are listed about as often as at your site ([there](data/how_loud_perlis.tsv), [here](data/how_loud_v3.tsv)).
- **Another kind of model would not help at your site.** Tested with the model of 27 December: larger trees, a random forest, a logistic regression and a neural network find 754 to 767 marked chirps in April and 114 or 115 in June, with the same share of real calls in June. In places they never heard, none beats the present trees clearly and two are much worse ([table](data/learners.tsv)). What limits the tool is what it is told about each sound and what it is taught with.
- **Dolphins as a class of their own are better than only rejecting them.** Fewer other sounds get in, and the tool can list the dolphins. This is built in now. It hears only about 70% of the marked whistles, because it listens up to 14 kHz and half of them reach about 19 kHz or higher.
- **The low whistles at your site are not like the dolphins of the two meetings in 2024.** Only 8% of them are more like those than like your site ([table](data/like_dolphins.tsv)).

![Typical sounds](figures/typical_sounds.png)

The light blue lines are from version 1. Versions 2 and 3 hear the same lines.

Listen: [clear chirps](examples/01_chirp.flac) · [run of chirps](examples/02_chirp_run.flac) · [long trill](examples/03_trill.flac) · [trill with harmonics](examples/04_trill_harmonics.flac) · [chirps nobody had marked](examples/05_unmarked_chirp.flac) · [audible, hardly visible](examples/08_faint.flac) · [snap taken for a chirp](examples/09_old_snap.flac) · [one trill, 89 entries](examples/10_old_pieces.flac) · [dolphins](examples/13_dolphins.flac) · [grunts](examples/14_grunts.flac) · [missed trill](examples/16_missed.flac)

## What worked, and why

![Marked calls among the best 1,233 detections, by round](figures/progress.png)

1. **Learning from synthetic calls instead of marks.** The detector learns to hear from computer-made calls mixed into real sea noise. That gives unlimited examples with exact truth. The marks are few, come in a handful of runs, and are incomplete. This step alone went from 436 to 549 without using a single mark.
2. **Following a line instead of judging a box.** A dugong call is one smooth line. Earlier detectors scored rectangles, so a snap inside the box counted as much as a call.
3. **Treating unmarked sounds as unknown, not as wrong.** Half of the unmarked sounds on the list are clear calls by your ear. Teaching a model that they are mistakes teaches it to reject calls.
4. **Two separate questions: is there a tone, and is it a dugong?** The first needs no marks. The second needs only about 30 of each type.
5. **A sealed exam.** All settings were frozen before June's marks were opened. That is why the June result can be believed.

## What did not work, and why

| Attempt | Result | Why |
|---|---|---|
| First tone detectors, November | June: 84% found with 2,871 unmarked detections per hour, or 41% with 6 | Hand-set measures cannot tell a faint tone from a chance pattern |
| Neural network on boxes | June: 90% found, 164,022 detections | A box credits everything inside it, snaps too ([listen](examples/09_old_snap.flac)) |
| A second network to check each box | 384 of 1,074 at best | Same boxes, same few marks, and real unmarked calls counted as mistakes |
| Joining the pieces of trills | 45 more in the best 1,233 | It helped, but treated a symptom: one trill had been listed 89 times ([listen](examples/10_old_pieces.flac)) |
| Released models that need few examples | 29 of 1,074 | Made for other sounds. Shuffled noise taught them as much as real noise |
| Training on the same noise with and without a call | Better on made-up sound, worse on real sound | It learned "something was added", not "a dugong" |
| Requiring a harmonic | Only 85 of 1,074 marked calls show one | Most calls here are a single line |
| Removing the snaps | Lost calls as well | The same treatment at the wrong moment removed even more false alarms |
| Cutting trills at quiet moments | Cut 260 of 400 calls that only faded, and 259 of 400 real pairs | One hydrophone cannot tell a fade from a pause |
| Shorter time windows | 3 more matches at the same list length | They did hear more short calls, but brought up to 130,000 extra candidates to sort |
| Two versions of the detector together | 17 to 24 more matches at the same list length | A small gain for twice the computing. Both hear the same recording |
| Phase tests, guessing hidden sound | No reliable gain over plain loudness | They measure the same faint sound again |
| Teaching other places ten times as strongly | A quarter of the false entries, but dugongs during a fish chorus lost | The model went by the company of a sound, not by the sound |

## What this review found

The numbers in this section are about version 1, unless they say otherwise.

### The marks made good detectors look bad

![Share of detections with a mark, and share you call clear, by rank](figures/ratings.png)

In April's best 1,233 detections the marks confirm 60%. You confirm 93%. The older detectors were judged by the same marks: of the best list before 12 December the marks confirm 31%, yet 77% of it touches a sure or likely call. Much of the work up to 12 December went into removing "false alarms" that were partly real calls.

### Weak lone calls are heard, then dropped

![How loud a call must be to be heard and to be listed](figures/how_loud.png)

I added known June calls to quiet recordings at set levels. At 12 dB the detector hears 88% of single chirps but lists only 26%. In a run of calls it lists 64%. The loss is in the second question, not in the hearing. Version 2 lost another half decibel. Version 3, in the picture, is better than both for faint calls: at 12 dB it lists 74% of the chirps in a run and 35% of single ones ([table](data/how_loud_v3.tsv)). Most marked calls are louder than this, so "92% found" describes calls loud enough for a person to have marked them.

### In other places it can fail badly

I ran version 1 on 16 random HydroMoth recordings from other places, and on the dolphin recordings. Langkawi has no dugongs. At Perlis-Kedah nobody has looked for them.

| Place | Hours | Detections | What I saw |
|---|---:|---:|---|
| Langkawi 2021 | 3.3 | 6 | |
| Perlis-Kedah 2022 | 3.3 | 84 | repeated grunts ([listen](examples/14_grunts.flac)), see [below](#perlis-kedah-all-39-recordings) |
| Langkawi 2023 | 3.3 | 246 | repeated grunts |
| Langkawi 2025 | 3.3 | 1,781 | grunts and dolphin whistles ([listen](examples/13_dolphins.flac)) |
| Dolphins 2024 | 2.8 | 7,463 | whistles |

Ten of the 16 recordings gave 0 to 6 detections, which is excellent. The others show one weakness. The tool trusts a sound more when similar sounds are near it, because dugong calls come in runs. Anything else that repeats gets the same bonus. Judged one at a time, the 2,117 detections of the first four rows fall to 238.

### Perlis-Kedah, all 39 recordings

**The strict list is empty.** In 32 hours no sound reaches the setting `clean`. At your site that list has 10 entries per hour in April and 3 in June. If dugongs had called at Perlis-Kedah as they did in June, it would hold about 85.

- **The tool is not deaf there.** I added known calls, as loud as June's marked ones, to the 14 quietest recordings from there. Of these the strict list holds about half of the chirps in a run and two thirds of the trills, as many as at your site.
- **The default list has 103 entries**, version 2 had 609. 30 are from the first five minutes, when people talk. The other 73 make 2.3 per hour, as in places without dugongs.
- **What version 3 dropped was a chorus of fish**: broad bursts every half second in the evening, and grunts. I looked at pictures of 40 random ones and saw nothing like a dugong.
- **One sound stands out.** On 8 June at 14:16 a regular double tone at 2 and 4 kHz sounds for ten seconds, once in all recordings. It looks man-made, but it is worth a look. It is the first entry in `best_sounds/`.

So the recordings give no sign of dugongs. That does not prove that there are none: they may have been silent in those two days, or too far away.

Two old Raven tables from there hold about 820 fish and 8 dolphin sounds. Dugongs were never annotated, so they say nothing about dugongs.

### Smaller findings

- **Mistakes come on certain days.** You rejected about 13 detections per hour on 8 April and 26 on 15 April, but 0 to 6 on the other six days. One deployment's error rate does not carry over to the next.
- **One detection in nine repeats another**, as a harmonic or a split call ([listen](examples/15_twice.flac)). Version 2 joins them.
- **The marks split trills that you hear as one call.** With pauses up to half a second joined in the marks as well, 16% of the marked trills still share one line of the tool with another mark. By your answers most of those are the annotator's splits, not the tool's mistakes. For activity, use seconds of calling.
- **Your ratings alone do not teach the detector much.** Adding them helped trills slightly on one version and did nothing on its twin.
- **The self-check of version 1 fails on a fresh clone**, because its example sound was taken out of git on 27 December. Version 2 draws its own test sounds. The README's precision figures came from an AI reader and were too high. They now carry your numbers.

## What the last four rounds added

They produced your 1,009 ratings, which made this review possible, and several useful "no" answers. They also wrote about 20,000 lines of code and 40,000 words, while the tool itself stayed as it was on 13 December. Their best gains were 13 more calls in a short list, 3 more matches from shorter windows, and tighter boxes around the same calls.

They stalled for three reasons. Every idea was judged on the same eight April days. The marks can no longer tell a good list from a better one. And much of the effort went into a trill count that depends on how the boxes were drawn.

## How far to trust this

- **April chose everything**, and June has now been looked at too: its marks when I tested the repairs, your verdicts when I widened the rule for machine tones. Only a new deployment can confirm version 3.
- **The places without dugongs chose the recipe of version 3.** Each was judged by a model that had never heard it, but I picked the recipe by their total. A place that took no part is the better witness. Perlis-Kedah took none, and there it lists about as little as at Langkawi.
- **The June verdicts are few.** 52 sounds give a range of about 7 points either way, and your doubts leave a wider one.
- **I looked at pictures and did not listen.** "Dolphin", "voice" and "grunt" are my reading of the shapes. Your ear may say otherwise.
- **Other dolphins have not been tested.** The checks cover humpback and Irrawaddy dolphins.
- **The loudness test uses calls the detector had heard once**, so it may be kind to it for odd shapes.

## Files

| What | Where |
|---|---|
| 21 sounds with pictures | `listen.html`, `examples/` (main machine only) |
| Listening test for June with your answers, and the second look | `vetting/` (main machine only) |
| Tables behind every number | `data/`. Tables that name recordings are on the main machine only |
| Scripts, one per question | `scripts/`. Run with `/home/spin/miniconda3/bin/python` |

Everything that is not in git can be made again with one command, except your answers in `vetting/june_reel.Table.1.selections_ABEL.txt`. Please keep a copy of that file. It needs the drive with the recordings, the GPU, and the local results of three earlier folders, which are named at the top of the script:

```bash
/home/spin/miniconda3/bin/python scripts/rebuild.py
```
