# Dugong detector: plan

27 December 2026, updated on 28 December · Based on the [review](REVIEW.md)

**Version 2 is built, and from here on the tool improves without new annotation.** That is your decision of today. Your marks and ratings stay useful as a fixed check that nothing breaks. No new rating round is planned.

| | Step | State |
|---|---|---|
| 1 | Version 2 of the tool | done |
| 2 | Listen to June | done: 61% real (54 to 67%) |
| 3 | First results | done, [below](#first-results) |
| 4 | Leave out groups of dolphins, without annotation | done, part of version 2 |
| 5 | Name dolphins instead of dropping them, and bring back high dugongs | **next**, tested, not built in yet |
| 6 | Teach with far more of what is not a dugong | after that, about an hour of computing |
| 7 | Every deployment tests itself, without listening | after that |

## What your verdicts decided

The rule fixed before you listened said: under 65% real, rate 59 more sounds before any more development. The result was 61%. You decided against more rating, because it is too much human work and methods without annotation carry over better to new places. So these checks take the place of ratings. None of them needs anybody's ears:

| Check | What it tells | Version 2 now |
|---|---|---|
| Places without dugongs, a year or meeting the model never heard | how often other animals and machines get in | 483 entries where version 1 has 9,496 |
| The same recordings with every tone destroyed | how often noise alone gets in | none in 40 tries |
| Known calls added at set levels | how loud a call must be to be listed | about as version 1, a little better in runs, a little worse for the faintest lone trills |
| Known calls added among whistling dolphins | what the dolphin step costs | about 60% of typical chirps and 80% of typical trills are still listed |
| Runs of known chirps moved up to 7 to 10 kHz | whether dugongs that call high are lost | **fails: 0 to 8% listed**, version 1 more than 90% |
| The marks of April and June, as they are | that nothing broke | 91% and 92%, 93% and 97% found |

What they cannot tell is the share of real calls at a new place. Without listening, the honest answer is a range: between June (65%) and April (86%).

## How to use it now

- **For a list to work with directly**, use `--setting clean`. In June it is 85% real and finds 76% of the marked chirps and 67% of the trills.
- **For counting**, give two numbers: `clean` for the calls that are nearly certain, `balanced` for all that are likely.
- **For a new place**, `find_calls2.py best` puts the most dugong-like sounds into one file for a quick look.

The [manual](../20261212_signal_machine/USAGE.md) has the commands.

## Next steps, all without annotation

**5. Name dolphins instead of dropping them, and bring back high dugongs.** Version 2 silently drops runs of chirps above 7 kHz when nothing lower is around. Three changes, none needs annotation: dolphins become a class of their own, April calls moved up in pitch are added to the teaching material, and a sound that could be either is listed as "dolphin or dugong?" instead of vanishing. Tested so far: high runs come back (78 to 96% listed), April and June marks are found as before, and in places the model never heard 648 entries are left, against 9,496 in version 1 and about 490 now. For the dolphins themselves the tool also has to listen above 14 kHz.

**6. Teach with far more of what is not a dugong.** Version 2 learned from 12 Langkawi recordings and two meetings with dolphins. The drive holds 76 more from Langkawi and 9 hours from Datai. Everything heard there counts as "not a dugong", nothing has to be labelled. Kept only if a year that the model never heard gives fewer entries and the April and June marks stay above 90%.

**7. Every deployment tests itself.** One command that adds known calls, destroys the tones, looks for dolphins and people talking, and writes one page per deployment: how loud a call had to be, what noise alone gives, which recordings to distrust, and the two counts. The pieces exist (`scripts/how_loud.py any`, `scripts/scrambled.py`), but not yet in one command.

**8. Learn the background of each new place**, only if step 7 shows that calls there have to be much louder than here. The hearing part can be trained on unlabelled sound from the place itself, about an hour per place.

**Later: single low whistles.** At your site they are about 1% of the list. Neither pitch nor company tells them from trills. Dolphins also make clicks and burst pulses, and those near a whistle could give them away.

**Perlis-Kedah** is not used for teaching. The results and a file with the 59 most dugong-like sounds are ready for you to look at, and you decide what follows.

## First results

Version 2 on all three deployments, corrected with your ratings of the same month. The minutes when people handled the recorder are left out.

| | Hours | Entries | Probably real (90% range) | Real calls per hour | Seconds of calling per hour |
|---|---:|---:|---:|---:|---:|
| 8 to 11 April | 60.7 | 1,040 | 865 (805 to 905) | 14 | 5.1 |
| 12 to 15 April | 62.6 | 1,585 | 1,335 (1,240 to 1,395) | 21 | 5.6 |
| 18 to 22 June | 82.2 | 650 | 410 (365 to 450) | 5 | 3.5 |

| Real calls per hour | 00h to 06h | 06h to 12h | 12h to 18h | 18h to 24h |
|---|---:|---:|---:|---:|
| 8 to 11 April | 37 | 8 | 8 | 5 |
| 12 to 15 April | 36 | 8 | 10 | 32 |
| 18 to 22 June | 8 | 0.4 | 2 | 10 |

- **Most calls come in a few bursts.** The five busiest recordings of each deployment hold about two thirds of its calls. An average per hour therefore rests on a handful of events.
- **Mornings are quiet in both months.** Between 07h and 12h there were 3 real calls per hour in April and 0.3 in June, against 23 and 6 at other times. The busiest hours were at night. Four or five days are too few to call that a daily rhythm.
- **June has far fewer calls than April, but only a third less calling.** The number of calls per hour is about a quarter of April's, the seconds of calling about two thirds, because a larger share of June's calls are trills.
- **13 April 17h counts as nothing here, and that may be wrong.** Version 1 lists 78 chirps at 7 to 10 kHz there. If they are dugongs, April has about 75 real calls more, and the afternoon of 12 to 15 April 15 per hour instead of 10.
- **The June number depends on your doubts.** 410 counts each unsure sound as half a call. If none is a call it is about 325, if all are about 495.

Full table: [first_results.tsv](data/first_results.tsv). Raven tables: `/media/spin/anas2/data_res/dolphin/marecet/drc/dugong_calls_20261227_v2/`.

![Calling diary](figures/calling_diary.png)

## Decided by you on 27 December

- **Trills.** One heard line is one call. A pause of up to half a second does not split it. Lines at unrelated pitches at the same time are different animals.
- **Whistles.** Sounds marked "Whistle" at your site are dolphins, apart from slips. Your recordings will contain dolphins.
- **Places.** Langkawi has no dugongs. At Perlis-Kedah dugongs were never annotated, so nobody can say. It is neither used for teaching nor counted as false alarms.
- **Annotation.** No more rating rounds.

## What to stop

- Splitting trills, shorter windows, two versions at once, larger networks, phase tests.
- New rankings judged on April's or June's marks. The marks cannot tell good lists apart any more.
- Drawing boxes or rating sounds as part of the plan.

## Working rules

1. **One scoreboard.** Every version reports the checks above.
2. **April and June are for checking that nothing broke**, not for proving that something is better.
3. **Every round ends in the tool or in a written "no".**
4. **Plain names in reports**, so that you can read them without a key.

## What could prove this plan wrong

- Step 6 gives fewer entries at Langkawi but costs marked calls at your site. Then more material does not help, and the tool stays as it is.
- A new place has a sound that none of the others had. The tool says so if that sound repeats, but not if it is rare.
