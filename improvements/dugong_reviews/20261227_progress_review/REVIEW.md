# Dugong detector: what works, what does not, and why

27 December 2026 · [Plan](PLAN.md) · [Map of all files](../../../docs/dugong_research_map.md) · Sounds: open `listen.html` in a browser

**The detector built on 12 and 13 December works and is close to the goal. The four rounds of research since then have not changed it.** At its default setting it finds 92% of the marked chirps and 91% of the marked trills in April, on dates whose marks it had not seen. By your own ratings, about 75 to 78% of what it lists are real calls. In June, which it had never seen, it found 115 of 123 chirps and 61 of 63 trills.

Three things are still in the way:

1. **Nobody has listened to its June list**, so its precision on new recordings is unknown. A 20-minute listening test is ready.
2. **It fails where other animals make tones.** It gives dolphin whistles its highest scores.
3. **Simple repairs are still open.** With three of them the April list gets 11% shorter and the June list 15% shorter, and almost no marked call is lost.

Words used here. A **mark** is a box the annotator drew. A **detection** is one entry in the tool's list. A mark is **found** if a detection overlaps it by at least 0.30 in time, or runs through at least half of it. A **clear call** is a sound you rated as one. "You" is Abel. The sound files, the listening page and the listening test are on the main machine only, not in git. The section [Files](#files) says how to make them again.

## Where it stands

| | Goal | April, marks of that date held out | June, never seen |
|---|---|---|---|
| Marked chirps found | over 90% | 92% (767 of 834) | 93% (115 of 123) |
| Marked trills found | over 90% | 91% (218 of 240) | 97% (61 of 63) |
| Detections that are clear calls | over 80% | about 78% (range 70 to 84%) | not known |
| Detections per hour | | 24 | 11 |

- I counted June again from the raw Raven table with new code. The numbers are the same.
- The earlier neural network needed 164,022 detections to find as much in June. This one needs 923.
- June's 186 marks sit in only 8 recordings. Allowing for that, chirp recall could be anywhere from 89 to 100%, trill recall from 94 to 100%.
- 13% of the April list was never in the pool you rated from. If those are like the weak end of the list, 78% becomes 75%.

![Typical sounds](figures/typical_sounds.png)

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

### The marks made good detectors look bad

![Share of detections with a mark, and share you call clear, by rank](figures/ratings.png)

In the best 1,233 detections the marks confirm 60%. You confirm 93%. The older detectors were judged by the same marks: of the best list before 12 December the marks confirm 31%, yet 77% of it touches a sure or likely call. Much of the work up to 12 December went into removing "false alarms" that were partly real calls.

### Weak lone calls are heard, then dropped

![How loud a call must be to be heard and to be listed](figures/how_loud.png)

I added known June calls to quiet recordings at set levels. At 12 dB the detector hears 88% of single chirps but lists only 26%. In a run of calls it lists 64%. The loss is in the second question, not in the hearing. Most marked calls are louder than this, so "92% found" describes calls loud enough for a person to have marked them.

### In other places it can fail badly

I ran the unchanged tool on 16 random HydroMoth recordings from places without dugong work, and on the dolphin recordings.

| Place | Hours | Detections | What I saw |
|---|---:|---:|---|
| Langkawi 2021 | 3.3 | 6 | |
| Perlis-Kedah 2022 | 3.3 | 84 | repeated grunts ([listen](examples/14_grunts.flac)) |
| Langkawi 2023 | 3.3 | 246 | repeated grunts |
| Langkawi 2025 | 3.3 | 1,781 | grunts and dolphin whistles ([listen](examples/13_dolphins.flac)) |
| Dolphins 2024 | 2.8 | 7,463 | whistles |

Ten of the 16 recordings gave 0 to 6 detections, which is excellent. The others show one weakness. The tool trusts a sound more when similar sounds are near it, because dugong calls come in runs. Anything else that repeats gets the same bonus. Judged one at a time, the 2,117 detections of the first four rows fall to 238.

### Smaller findings

- **Mistakes come on certain days.** You rejected about 13 detections per hour on 8 April and 26 on 15 April, but 0 to 6 on the other six days. One deployment's error rate does not carry over to the next.
- **One detection in nine repeats another**, as a harmonic or a split call ([listen](examples/15_twice.flac)). You asked for merging on 13 December.
- **The trill count is a question of definition.** 26 to 32% of the marked trills share one heard line with another mark. No method can settle whether that is one call or several. You can, with [these four sounds](listen.html#18_pieces_a).
- **Your ratings alone do not teach the detector much.** Adding them helped trills slightly on one version and did nothing on its twin.
- **The tool's own check fails on a fresh clone**, because its example sound was taken out of git on 27 December. Its README also still gives about 90% precision at the longest list. Your later ratings say about 75%.

## What the last four rounds added

They produced your 1,009 ratings, which made this review possible, and several useful "no" answers. They also wrote about 20,000 lines of code and 40,000 words, while the tool's own files last changed on 13 December. Their best gains were 13 more calls in a short list, 3 more matches from shorter windows, and tighter boxes around the same calls.

They stalled for three reasons. Every idea was judged on the same eight April days. The marks can no longer tell a good list from a better one. And much of the effort went into a trill count that depends on how the boxes were drawn.

## How far to trust this

- **April chose everything**, including the three repairs in the plan. June had already been opened when I tested them. Only new recordings can confirm them.
- **I looked at pictures and did not listen.** "Dolphin" and "grunt" are my reading of the shapes. Please check them by ear.
- **The test at other places is small:** 16 of 127 recordings. You confirmed on 27 December that Langkawi and Perlis-Kedah are free of dugongs.
- **The loudness test uses calls the detector had heard once**, so it may be kind to it for odd shapes.

## Files

| What | Where |
|---|---|
| 21 sounds with pictures | `listen.html`, `examples/` (main machine only) |
| Listening test for June | `vetting/` (main machine only) |
| Tables behind every number | `data/`. Tables that name recordings are on the main machine only |
| Scripts, one per question | `scripts/`. Run with `/home/spin/miniconda3/bin/python` |

Everything that is not in git can be made again with one command. It needs the drive with the recordings, the GPU, and the local results of three earlier folders, which are named at the top of the script:

```bash
/home/spin/miniconda3/bin/python scripts/rebuild.py
```
