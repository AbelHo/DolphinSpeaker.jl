# Dugong detector: what works, what does not, and why

27 December 2026, updated on 28 December · [Plan](PLAN.md) · [Map of all files](../../../docs/dugong_research_map.md) · Sounds: open `listen.html` in a browser

**The detector finds over 90% of the marked calls, in April and in June. But by your ear only about 61% of its June list is real, against about 84% in April.** That is below the 65% line fixed before you listened. April's precision cannot be assumed for a new deployment.

Version 2 of the tool was built today. In June it lists a fifth fewer entries, finds the same marked calls, and about 65% of its list is real. It also leaves out groups of dolphins, which version 1 took for dugongs. It learned that [without any annotation](#dolphins-without-annotation).

Three things are still in the way:

1. **Version 2 drops runs of high chirps.** When all calls around are above 7 kHz, it takes them for dolphins, even if they are dugongs. I built that in on 27 December and found it a day later. A remedy is [tested](#sampling-rate-other-models-and-dolphins-as-a-class) but not built in yet.
2. **Faint sounds decide the precision.** You were unsure about 18 of the 52 June sounds, and those are the faint ones. If all of them are calls, 78% of version 2's June list is real. If none is, 51%.
3. **Single low whistles look like trills**, to the tool and perhaps to the ear. At your site they are rare, about 1% of the list.

Words used here. A **mark** is a box the annotator drew. An **entry** or **detection** is one line of the tool's list. A mark is **found** if a detection overlaps it by at least 0.30 in time, or runs through at least half of it. "You" is Abel. The sound files, the listening page and your answers are on the main machine only, not in git. The section [Files](#files) says how to make the rest again.

## Where it stands

| Version 2, default setting | Goal | April, marks of that date held out | June, never used for teaching |
|---|---|---|---|
| Marked chirps found | over 90% | 91% (759 of 834) | 93% (114 of 123) |
| Marked trills found | over 90% | 92% (221 of 240) | 97% (61 of 63) |
| Real calls in the list, a sound you were unsure about counts half | over 80% | 86% (range 80 to 90%) | **65% (range 58 to 71%)** |
| Real calls, only those you were sure of | | 82% | 51% |
| Entries per hour | | 21 | 9 |

- The short list (`--setting clean`) is 85% real in June. It finds 76% of the marked chirps and 67% of the trills.
- The earlier neural network needed 164,022 detections to find as much in June. This one needs 748.
- June's 186 marks sit in only 8 recordings. Allowing for that, chirp recall could be anywhere from 89 to 100%, trill recall from 94 to 100%.
- The April numbers are the better ones for a reason: every setting was chosen on April.

## June, by your ear

![Your verdicts on unmarked detections, April against June](figures/june_verdicts.png)

You judged 52 June sounds that nobody had marked: 17 calls, 18 unsure, 17 not. Together with the marked ones, 61% of the list is real (90% range 54 to 67%). If every unsure sound is a mistake it is 47%, if every one is a call 74%.

- **Your doubts follow loudness.** Half of the unsure sounds peak below 12.5 dB above the background. Three quarters of the sounds you called calls peak above 15.3 dB.
- **They are not chance patterns.** I took the ten June recordings with the most unmarked detections, destroyed every tone in them and kept every snap and splash. The tool had listed 729 sounds there. Afterwards it listed none, in two tries. Ten April recordings gave the same answer ([table](data/scrambled.tsv)). So the sounds you rejected or doubted are most likely real tones. The question is only whose.
- **Mistakes and finds come in bunches.** Half of the unmarked detections are in four recordings. On 21 June at 21h nobody had marked anything. The tool lists 39 sounds there, and you confirmed all three that were drawn. On 22 June at 07h it listed a machine hum, and you rejected all three.
- **You heard nothing it had missed.** You heard no call in the seven random moments without a detection, and both chirps you added were already on its list. Seven moments are too few to say more.

## What version 2 changes

| | April: entries | chirps, trills found | real | June: entries | chirps, trills found | real |
|---|---:|---:|---:|---:|---:|---:|
| Version 1 | 2,959 | 767, 218 | 84% | 923 | 115, 61 | 60% |
| + one entry per call | 2,646 | 767, 217 | 85% | 804 | 114, 61 | 61% |
| + machine tones left out | 2,616 | 767, 217 | 87% | 786 | 114, 61 | 64% |
| + taught with Langkawi | 2,643 | 758, 218 | 86% | 737 | 114, 61 | 65% |
| + dolphins left out = version 2 | 2,628 | 759, 221 | 86% | 748 | 114, 61 | 65% |

- It drops 4 of the 17 sounds you rejected, 2 of the 18 you doubted, and none that you called a call.
- The one June chirp it loses was never really found. Version 1 had a line at 2 kHz that happened to overlap a mark at 11 kHz in time.
- I widened the rule for machine tones after seeing your verdicts, so June cannot confirm that part.
- At Langkawi, tested on years the model had not heard, false alarms fall from 6 to 3 (2021), 246 to 9 (2023) and 1,781 to 175 (2025, with dolphins).
- Perlis-Kedah is not used as "not a dugong". Nobody has looked for dugongs there.
- It warns about recordings in which almost everything was listed only because similar sounds are near it. In April and June that picks out the two in which people put the recorder into the water.

### Dolphins, without annotation

You will record where dolphins whistle, so version 2 has to leave them out. Entries in recordings that the model had never heard:

| | Version 1 | Taught with dolphins | Version 2 |
|---|---:|---:|---:|
| Dolphins, 22 May 2024 | 4,399 | 194 | **48** |
| Dolphins, 14 May 2024 | 3,064 | 411 | **248** |
| Langkawi 2025, HydroMoth, with dolphins | 1,781 | 88 | **175** |
| Marked April chirps still found | 767 | 720 | **759** |

- **Whole recordings are enough.** Everything heard in a meeting with dolphins counts as "not a dugong". None of the 2,089 marked whistles was used.
- **Teaching alone costs too much.** It also throws away dugong chirps above 7 kHz.
- **The surroundings tell them apart.** Dolphins whistle in groups: 16 to 124 sounds a minute, half of them above 8 to 11 kHz. Your site has about one sound a minute, half of them above 4 kHz. So version 2 also measures how high the sounds within 1 and 10 minutes are. Other settings give the same picture.
- **It costs some dugong calls while dolphins are there.** I added known dugong calls to these three sets of recordings. Of calls as loud as a typical marked one, version 2 still lists about 60% of the chirps and 80% of the trills. Version 1 lists 94 to 99%, but among thousands of whistles. In the HydroMoth recording version 2 keeps 87% and 97% ([table](data/among_dolphins.tsv)).
- **13 April, 17h, at your site:** version 1 listed 78 sounds, version 2 lists two and writes "dolphins?" next to the recording. The 78 are chirps at 7 to 10 kHz with two long whistles at 9 to 10 kHz among them. The annotator marked only a "possible whistle". At first I took them for dolphins. Taken alone, though, they are no more like the dolphin recordings than your marked high dugong calls are ([table](data/like_dolphins.tsv)), they come every 0.4 to 0.45 seconds as dugong chirps do, and you once rated one of them a clear chirp. They may well be dugongs, and then version 2 is wrong here.
- **Runs of high chirps are lost.** I moved known dugong chirps up to 7 to 10 kHz and added them to quiet recordings. Version 1 lists 92 to 95% of them, version 2 only 0 to 8% ([table](data/high_runs.tsv)). High chirps among lower ones are kept: of your 78 marked calls above 7 kHz, version 1 lists 66 and version 2 64.
- **Single low whistles still get in.** You say that the sounds marked "Whistle" at your site are dolphins. The tool hears 26 of them and lists 24. Most lie at 2 to 3 kHz with little around them, just like trills. In December you rated two of them as clear dugong calls, so the ear may not settle it either.

### Your answer about trills

**One heard line is one call.** For B you heard one long call, for C most likely one, and the tool follows each as one line. D stays open: the tool follows a faint line through the pause and lists one call. Since snaps can mask part of a call, a pause of up to half a second does not split a trill.

In A you heard more than one animal, and the numbers agree. The upper line runs at 1.67 times the pitch of the long lower one, so it is no harmonic, as my caption had claimed. This also exposed a fault in my first joining rule. It accepted a ratio of 1.5, but there is no peak there: the meaningless ratios next to it joined just as many pairs. At twice the pitch there is a clear one ([table](data/ratios.tsv)). The tool now joins lines only at the same, twice or three times the pitch.

### Sampling rate, other models, and dolphins as a class

Your questions of 27 December, tested. None of this is built in yet.

- **The sampling rate does not matter from 44.1 kHz up.** Your site was recorded at 48 kHz, all other places at 384 kHz. Everything is converted to 48 kHz first. The same ten minutes stored at 44.1 to 384 kHz give the same list. At 32 kHz 5% of the calls are lost, at 16 kHz 29% ([table](data/rates.tsv)).
- **The model did not learn "converted" instead of "not a dugong".** Known dugong calls added to converted recordings from Perlis-Kedah are listed at least as often as at your site ([there](data/how_loud_perlis.tsv), [here](data/how_loud_v2.tsv)).
- **Another kind of model would not help at your site.** Larger trees, a random forest, a logistic regression and a neural network find 754 to 767 marked chirps in April and 114 or 115 in June, with the same share of real calls in June. In places they never heard, none beats the present trees clearly and two are much worse ([table](data/learners.tsv)). What limits the tool is what it is told about each sound and what it is taught with.
- **Dolphins as a class of their own are better than only rejecting them.** Fewer other sounds get in, and the tool could list the dolphins. A model taught with one meeting, without marks, recognises 88 to 99% of the marked whistles it hears in the other ([table](data/dolphin_class.tsv)). It hears only about 70% of the marked ones, because it listens up to 14 kHz and half of them reach about 19 kHz or higher.
- **High dugongs can be brought back.** Teaching with April calls moved up in pitch does it: in a first test 78 to 96% of the high runs are listed again. Together with the dolphin class, dolphins and other animals still stay out: 648 entries in places it never heard, against 9,496 in version 1.
- **The low whistles at your site are not like the dolphins of those two meetings.** Only 8% of them are more like the dolphin recordings than like your site.

![Typical sounds](figures/typical_sounds.png)

The light blue lines are from version 1. Version 2 hears the same lines.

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

## What this review found

The numbers in this section are about version 1, unless they say otherwise.

### The marks made good detectors look bad

![Share of detections with a mark, and share you call clear, by rank](figures/ratings.png)

In April's best 1,233 detections the marks confirm 60%. You confirm 93%. The older detectors were judged by the same marks: of the best list before 12 December the marks confirm 31%, yet 77% of it touches a sure or likely call. Much of the work up to 12 December went into removing "false alarms" that were partly real calls.

### Weak lone calls are heard, then dropped

![How loud a call must be to be heard and to be listed](figures/how_loud.png)

I added known June calls to quiet recordings at set levels. At 12 dB the detector hears 88% of single chirps but lists only 26%. In a run of calls it lists 64%. The loss is in the second question, not in the hearing. Version 2 is about as sensitive. It lists 5 to 7 points more of the faint chirps in a run, and 5 to 11 points fewer of the faintest lone trills. Everything else is within about 3 points ([table](data/how_loud_v2.tsv)). Most marked calls are louder than this, so "92% found" describes calls loud enough for a person to have marked them.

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

Version 2 lists 590 sounds in 32 hours. Half of them, 298, are in the first five minutes, when people talk while the recorder goes in. Most others lie in the fish choruses of the evenings, 20h to 24h. 17 recordings have no entry. On 8 June at 14:16 there is a very regular double tone at 2 and 4 kHz that looks man-made. I saw nothing that looks like a dugong, but I looked at pictures of 27 sounds only and did not listen.

Two old Raven tables from there hold about 820 fish and 8 dolphin sounds. Dugongs were never annotated, so they say nothing about dugongs. Only 2 of the 590 entries fall on a marked fish.

### Smaller findings

- **Mistakes come on certain days.** You rejected about 13 detections per hour on 8 April and 26 on 15 April, but 0 to 6 on the other six days. One deployment's error rate does not carry over to the next.
- **One detection in nine repeats another**, as a harmonic or a split call ([listen](examples/15_twice.flac)). Version 2 joins them.
- **The marks split trills that you hear as one call.** With pauses up to half a second joined in the marks as well, 16% of the marked trills still share one line of version 2 with another mark. By your answers most of those are the annotator's splits, not the tool's mistakes. For activity, use seconds of calling.
- **Your ratings alone do not teach the detector much.** Adding them helped trills slightly on one version and did nothing on its twin.
- **The self-check of version 1 fails on a fresh clone**, because its example sound was taken out of git on 27 December. Version 2 draws its own test sounds. The README's precision figures came from an AI reader and were too high. They now carry your numbers.

## What the last four rounds added

They produced your 1,009 ratings, which made this review possible, and several useful "no" answers. They also wrote about 20,000 lines of code and 40,000 words, while the tool itself stayed as it was on 13 December. Their best gains were 13 more calls in a short list, 3 more matches from shorter windows, and tighter boxes around the same calls.

They stalled for three reasons. Every idea was judged on the same eight April days. The marks can no longer tell a good list from a better one. And much of the effort went into a trill count that depends on how the boxes were drawn.

## How far to trust this

- **April chose everything**, and June has now been looked at too: its marks when I tested the repairs, your verdicts when I widened the rule for machine tones. Only a new deployment can confirm version 2.
- **The June verdicts are few.** 52 sounds give a range of about 7 points either way, and your doubts leave a wider one.
- **I looked at pictures and did not listen.** "Dolphin" and "grunt" are my reading of the shapes. Your ear may say otherwise.
- **The test at other places is small:** 16 of 127 recordings, two meetings with dolphins, one species.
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
