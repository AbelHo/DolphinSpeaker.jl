# Handoff: where the dugong work stands

State on 28 December 2026. Read [PLAN.md](PLAN.md) first, [REVIEW.md](REVIEW.md) for the evidence, and the [map](../../../docs/dugong_research_map.md) for files.

## Done

- **June listening test.** Abel's answers are in `vetting/june_reel.Table.1.selections_ABEL.txt`: 61% real (54 to 67%).
- **Version 2 of the tool**: `../20261212_signal_machine/find_calls2.py`, with groups of dolphins left out. Accepted: the tool's own run gives the numbers in `data/before_after.tsv` (`scripts/version2.py accept`). Version 1 is unchanged and still works.
- **Runs of version 2**, both on the drive under `data_res/dolphin/marecet/`: `drc/dugong_calls_20261227_v2/` (all three deployments) and `perlis/dugong_calls_20261227_v2/` (all 39 recordings, with `best_sounds/`). The run of version 1 is in `drc/dugong_calls_20261227/`.
- **First results**: table in PLAN.md, `figures/calling_diary.png`.

Abel pushes himself.

## Next

**Version 2 has a fault:** it drops runs of high chirps (above 7 kHz) when nothing lower is around, `scripts/high_runs.py`. Step 5 of the plan repairs it: arm "both" of `scripts/learners.py`, that is dolphins as a class of their own plus 5% April calls moved up in pitch. To build it in, `N.pack` and `N.score` need a third class, the table a type "dolphin" and a type for "either", and `scripts/version2.py`, `fixes.py`, `among_dolphins.py`, `high_runs.py` and the results on the drive have to be made again. Abel has not said go yet.

Step 6 of the plan: teach with all 88 Langkawi recordings and the 9 hours from Datai, without annotation. `scripts/other_places.py` listens to a drawn sample of four per place, so it needs a list of all files. Everything heard goes through `scripts/teach.py` as before (`FREE`, each recording weighted by the square root of its count).

## Waiting for Abel, nothing depends on it

| What | Where the answer comes from |
|---|---|
| What he makes of Perlis-Kedah | he looks at `best_sounds/` and decides. Never teach with this place |
| Are the high chirps of 13 April 17h dugongs or dolphins? | his message. Version 1 listed 78, version 2 lists two. By the sound alone they are no more like dolphins than marked high dugong calls |

`vetting/june_second_look.*` holds the 18 June sounds he was unsure about, with more around them. It was made before he decided against more rating. Do not ask for it. If he fills it in anyway, `scripts/vetting.py count` shows both results.

## Decided by Abel

- **No new annotation, no rating rounds.** Work with methods that need none. Existing marks and ratings are a fixed check.
- One heard line is one call. A pause of up to half a second does not split a trill. More than one animal can call at once, so lines at unrelated pitches stay apart.
- Recordings will contain dolphins. Sounds marked "Whistle" at the dugong site are dolphins, apart from slips. The other marks there are right.
- Langkawi has no dugongs. At Perlis-Kedah dugongs were never annotated, so missing labels prove nothing.

## How version 2 is put together

| Part | Where |
|---|---|
| Joining lines into calls, machine tones | `one_call.py` in the tool's folder, checked by `test_rules.py`. `scripts/repeats.py` and `scripts/fixes.py` measure the same code |
| How high the sounds around a sound are, and the note "dolphins?" | `around.py` in the tool's folder |
| Naming model, cuts, chance in percent | `weights/names_v2.npz`, made by `scripts/teach.py run version2` and `scripts/version2.py make store`. The two chance curves are fitted to the ratings of April and the verdicts of June |
| Best sounds, listening test | `rate.py`, used through `find_calls2.py best`, `test` and `count` |
| Checks without annotation | `scripts/scrambled.py`, `scripts/how_loud.py`, `scripts/among_dolphins.py`, and the `without_X` models of `scripts/teach.py` |
| Self-check | `example.py` draws the sounds, no recording needed |

Measure the surroundings of a sound on the whole recording, before any minutes are cut. Otherwise the numbers differ from the tool's (the acceptance test caught this once).

Tried and not worth repeating: teaching with the ratings (no reliable gain), a rule that each sound must be believable alone (costs recall in April), the calling rate of the whole recording as a hint, teaching with dolphins without the surroundings (April chirps fall to 86%), joining at the pitch ratio 1.5 or 4 (no peak there, `data/ratios.tsv`), other kinds of models for the naming step (`data/learners.tsv`: the same at the dugong site, none clearly better elsewhere).

## Rules from Abel

- No large files and no private data in git: recordings, clips, tables that name recordings, his answers. The `.gitignore` here denies everything not listed. `typical_sounds.png` and `calling_diary.png` are allowed exceptions.
- Files kept out of git must be reproducible: `scripts/rebuild.py` makes all of them except his answers. Add new outputs to it.
- Commit only this work, by explicit path. Do not push.

## Open, only if he asks

84 data files from earlier dugong folders that name recordings are on GitHub, some of them private: his ratings (`20261226_owner_audit/results/panels.tsv`, `changed90.tsv`), his verdicts of 14 April, the April marks (`references.tsv`, twice), detection lists and blind-test keys. `20261226_owner_audit/inputs/owner-20261218.json` holds the raw ratings. Some scripts read these files, so keep the local copies if they leave git.
