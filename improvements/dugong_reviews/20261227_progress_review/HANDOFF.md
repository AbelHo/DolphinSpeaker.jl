# Handoff: where the dugong work stands

State on 28 December 2026, 04:15. Read [PROGRESS.md](PROGRESS.md) and [PLAN.md](PLAN.md) first, [REVIEW.md](REVIEW.md) for the evidence, and the [map](../../../docs/dugong_research_map.md) for files.

## Done

- **Version 2 of the tool is finished** (`../20261212_signal_machine/find_calls2.py`, step 5): types chirp, trill, dolphin, "dolphin or dugong?". Accepted, committed, results on the drive refreshed.
- **June listening test**: 61% real (54 to 67%). Abel's answers are in `vetting/june_reel.Table.1.selections_ABEL.txt`.
- **All other recordings of the drive are being heard**, with their lines, into `artifacts/more/` (`scripts/more_places.py`): Langkawi 88, Datai 13, humpback dolphins on six dates, Irrawaddy dolphins on two, "no animals", porpoises, pingers, 135 in all. They run as `more_places_0` and `more_places_1` of the tool's `job.py` (`python job.py list`) and should end around 05:00. If they stopped, start the same command again: finished files are kept.

Abel is away for some hours and wants the work to go on without questions, with a report in PROGRESS.md at each milestone. He pushes himself.

## Next: step 6, version 3

Abel's words: finish a version, then add the Langkawi and Datai recordings in the next version.

1. **Material.** `recipe.teach(held, elsewhere)` takes a list of recordings without dugongs: what was heard, measurements, weight of each sound, and whether it is a trip with dolphins. `teach.elsewhere()` builds it from the 12 + 5 recordings of version 2. For version 3 add an arm that builds it from `artifacts/more/` and the two trips of 2024. Each recording counts with the square root of what was heard in it.
2. **Test only by leaving out** a whole year at Langkawi, Datai, or a whole trip. Version 2 on the same recordings is the comparison (`data/more_places.tsv`).
3. **Irrawaddy dolphins** whistle at 4 to 6 kHz, about half a second, trill-like. They do not pass the rule for a whistling stretch (40% above 7 kHz), so their crowded minutes have to be taught as dolphins because of the trip. Two dates: teach with one, test on the other. Danger: dugong trills look alike. If trills suffer, prefer "dolphin or dugong?" for them.
4. **Faint chirps.** Version 2 lost half a decibel through its first estimate of which unmarked sounds are calls: the annotator marked loud calls, so the estimate learns "faint means no call". Try that estimate without the loudness measurements (`peak_db`, `mean_db`, `odds_*`, `log_score`).
5. Accept only if a left-out year or trip gives fewer entries and the April and June marks stay above 90%. Otherwise version 2 stays, with a written "no".
6. New weights as `names_v3.npz`, version 2 stays available through `--names`. Then the same round as for version 2: `version2.py make store` and `accept`, all reports, DRC and Perlis-Kedah refreshed, documents, commit.

Chance alone (other random seeds) moves the entries in never-heard places by about 25, April's marks by about 5, and the among-dolphins figures by 0.01.

## Waiting for Abel, nothing depends on it

| What | Where the answer comes from |
|---|---|
| What he makes of Perlis-Kedah | he looks at `best_sounds/` and decides. Never teach with this place |
| Are the high chirps of 13 April 17h dugongs or dolphins? | his message. Version 2 lists about 110 as dugongs with the remark "dolphins?" |

`vetting/june_second_look.*` holds the 18 June sounds he was unsure about, with more around them. It was made before he decided against more rating. Do not ask for it. If he fills it in anyway, `scripts/vetting.py count` shows both results.

## Decided by Abel

- **No new annotation, no rating rounds.** Work with methods that need none. Existing marks and ratings are a fixed check.
- One heard line is one call. A pause of up to half a second does not split a trill. More than one animal can call at once, so lines at unrelated pitches stay apart.
- Dolphins stay in the output as their own type. What could be either is listed as "dolphin or dugong?".
- Sounds marked "Whistle" at the dugong site are dolphins, apart from slips. The other marks there are right.
- Langkawi has no dugongs. At Perlis-Kedah dugongs were never annotated, so missing labels prove nothing.

## How version 2 is put together

| Part | Where |
|---|---|
| Joining lines into calls, machine tones | `one_call.py` in the tool's folder, checked by `test_rules.py` |
| Dugong, dolphin, either or neither | `who` in `name.py`. Listed is what reaches the setting as a dugong, or is more likely than not one of the two animals. `calls` in `find_calls2.py` names a call after its most dugong-like line |
| How high the sounds around a sound are, and the remark "dolphins?" | `around.py` in the tool's folder |
| How the naming model is taught | `scripts/recipe.py`, run by `scripts/teach.py run version2` for every date and place held out |
| Settings and chance in percent | `scripts/version2.py make store`. Settings are heard lines per hour in April: 10, 26, 40 (`fixes.RATES`). The two chance curves are fitted to the ratings of April and the verdicts of June |
| Measured numbers | `scripts/fixes.py`, with the tool's own sorting and joining |
| Best sounds, listening test | `rate.py`, used through `find_calls2.py best`, `test` and `count` |
| Checks with added calls and scrambled sound | `scripts/added.py` and the four scripts that use it. They hear once (`hear`, GPU, kept in `artifacts/added/`) and judge any model in seconds (`report`) |
| Self-check | `example.py` draws the sounds, no recording needed |

Measure the surroundings of a sound on the whole recording, before any minutes are cut. Otherwise the numbers differ from the tool's (the acceptance test caught this once).

Whole recordings of 50 minutes take 8 GB of GPU memory each. Run at most two of them side by side, or three scripts that work on 13-minute pieces.

Tried and not worth repeating: teaching with the ratings (no reliable gain), a rule that each sound must be believable alone (costs recall in April), the calling rate of the whole recording as a hint, joining at the pitch ratio 1.5 or 4 (no peak there, `data/ratios.tsv`), other kinds of models for the naming step (`data/learners.tsv`), dolphins as a class without the taught copies (dugongs among dolphins are lost), unmarked sounds of the dugong site counted partly as dolphins (the busy bout of 13 April 20h drifts to "dolphin").

## Rules from Abel

- No large files and no private data in git: recordings, clips, tables that name recordings, his answers. The `.gitignore` here denies everything not listed. `typical_sounds.png` and `calling_diary.png` are allowed exceptions.
- Files kept out of git must be reproducible: `scripts/rebuild.py` makes all of them except his answers. Add new outputs to it. It was changed on 28 December, and every step was run on its own. The whole script has not been run from an empty copy since. Do that once at the end of version 3.
- Commit only this work, by explicit path. Do not push.

## Open, only if he asks

84 data files from earlier dugong folders that name recordings are on GitHub, some of them private: his ratings (`20261226_owner_audit/results/panels.tsv`, `changed90.tsv`), his verdicts of 14 April, the April marks (`references.tsv`, twice), detection lists and blind-test keys. `20261226_owner_audit/inputs/owner-20261218.json` holds the raw ratings. Some scripts read these files, so keep the local copies if they leave git.
