# Find dugong calls in your recordings

Give it a folder of recordings. It gives back one Raven table per recording with the chirps and trills it found, and a chance in percent for each. Dolphins are listed, too, as a type of their own. Nothing leaves your computer.

This is version 2, from 28 December 2026. Version 1 still works: replace `find_calls2.py` by `find_calls.py`. [What changed](#what-changed-in-version-2)

## Set up, once

You need Python 3.10 or newer. Open a terminal in this folder and run:

```bash
pip install -r requirements.txt
python find_calls2.py check
```

`check` draws twenty calls with the computer, looks for them, and should end with `OK. Everything works.` An NVIDIA graphics card is used if there is one. A 50-minute recording then takes about 5 seconds. Without one it takes about 8 minutes.

## Find calls

```bash
python find_calls2.py run "MY_RECORDINGS" "MY_RESULTS"
```

`MY_RECORDINGS` is a folder, searched with its subfolders, or a single `.wav` or `.flac` file. Recordings from different recorders can be mixed: everything is converted to 48 kHz first. Any sampling rate from 44.1 kHz up gives the same list. At 32 kHz about 5% of the calls are lost, and 16 kHz is too low. Keep the quotes if a name contains spaces.

`MY_RESULTS` then holds:

| File | What it is |
|---|---|
| `NAME.Table.1.selections.txt` | Raven table for `NAME.wav` or `NAME.flac` |
| `calls.csv` | all calls from all recordings in one list |
| `summary.csv` | per recording: chirps, trills, how many of them are probably real, seconds of calling, dolphins, sounds that could be either, and a remark such as "one repeating sound?" |
| `heard/` | what the detector heard. Keep it: it makes the next run fast |

You can stop and start again at any time. Finished recordings are not repeated. Use a new results folder for each set of recordings.

### The four types

| Type | Meaning | Counted as a dugong call |
|---|---|---|
| `chirp`, `trill` | a dugong call. Has a chance in percent | yes |
| `dolphin` | a dolphin is at least five times as likely as a dugong | no |
| `dolphin or dugong?` | one of the two, but the tool cannot tell which. Please look at these yourself | no |

### Choose how careful it should be

```bash
python find_calls2.py run "MY_RECORDINGS" "MY_RESULTS" --setting clean
```

| Setting | When to use it | Marked calls found in June | Listed per hour in June | Really calls: April / June |
|---|---|---|---:|---|
| `clean` | a short list to work with directly | 70% of chirps, 62% of trills | 3 | 98% / 90% |
| `balanced` (default) | normal use | 93% of chirps, 95% of trills | 9 | 86% / 66% |
| `complete` | missing a call is worse than checking extra ones | 94% of chirps, 98% of trills | 14 | not measured |

"Really calls" is by Abel's ear, and a sound he was unsure about counts half. `--chance 70` lists everything with a chance of at least 70% instead. Trying another setting on the same results takes seconds.

### What the chance means

It is the average of two months that Abel judged by ear. The same score meant more in April than in June: of the sounds with 80%, about 92% were real in April and about 68% in June. So use it to sort, and expect a new deployment to lie somewhere between the two. It also assumes that there are dugongs. At Langkawi, where there are none, the default list still holds about 12 entries per hour.

For a count without any listening, give two numbers: `clean` for the calls that are nearly certain, `balanced` for all that are likely.

## Look for dugongs at a new place

```bash
python find_calls2.py best "MY_RECORDINGS" "MY_RESULTS"
```

This puts the sounds most like a dugong into one file, best first, with a Raven table that names the recording, the type and the time of each. At most six come from one recording. Add `--without NAME` to leave a recording out, for example the one in which people put the recorder into the water.

## Optional: measure the share of real calls by ear, in about 20 minutes

```bash
python find_calls2.py test "MY_RECORDINGS" "MY_RESULTS"
```

This draws 52 random sounds from the list and 7 moments where nothing was heard. They come mixed in one sound file of about seven minutes with a Raven table, in `MY_RESULTS/listening_test/`. Write `chirp`, `trill`, `no` or `?` in the Notes column, save, and then:

```bash
python find_calls2.py count "MY_RESULTS"
```

It prints the share of real calls with its uncertainty. Do not open the key in that folder before you are done. If you saved the table under another name, add its path at the end.

## Look at the result in Raven

1. Open the recording.
2. Choose *File > Open Selection Table* and pick the matching `.Table.1.selections.txt`.
3. Use a Hann window of 1024 samples with a hop of 256 at 48 kHz. For faint or steep chirps switch to 512, for trills to 2048. Faint calls are often clear in only one of them.

The `Notes` column is empty for your own remarks.

## How calls are counted

- **One heard line is one call.** Harmonics belong to their call.
- **A pause of up to half a second does not split a trill**, because snaps often mask part of it.
- **Two lines at different pitches at the same time are two animals.**

`seconds_of_calling` in `summary.csv` does not depend on these rules. Use it when you compare calling activity.

## What to expect

- **People are voices too.** Talking and handling noise while the recorder goes in or comes out of the water gives false calls. Leave those minutes out.
- **Read the warning at the end of a run.** It names recordings in which almost everything was listed only because similar sounds are near it. That was typical of people talking, machine tones and grunting fish.
- **Humpback dolphins are recognised.** On seven trips that the tool had never heard, about 1% of the sounds were taken for dugongs and 5% listed as `dolphin or dugong?`. On an eighth trip 11% were taken for dugongs, mostly noises from after the dolphins had left.
- **Irrawaddy dolphins are not.** They whistle low, as dugongs do, and the tool lists about half of their sounds as dugong calls.
- **High calls.** Most runs of dugong chirps at 7 to 10 kHz are listed as dugongs. Higher up, about half become `dolphin or dugong?`. When a recording has many high calls within ten minutes and the tool takes them for dugongs, it writes "dolphins?" into `summary.csv`. Please look at those yourself.
- **Single low whistles still get in.** Whistles at 2 to 3 kHz without company look like trills. At the dugong site they make up about 1% of the list.
- **Dugongs calling among dolphins are mostly kept.** In a test with added calls, 75 to 88% of typical chirps and 87 to 93% of typical trills were listed as dugongs while dolphins whistled around them.
- **Weak single calls are often left out**, even when they were heard. In a run of calls they are kept.
- **Only tonal calls.** It does not find clicks, pulses, barks or grunts.
- It has been tested on one site.

## Long runs

For many hours of sound, use the runner. It keeps going after you close the terminal, limits memory, and writes errors to `docs/error.log`. It needs Linux with systemd.

```bash
python job.py start my_run --memory 16 -- python find_calls2.py run "MY_RECORDINGS" "MY_RESULTS"
python job.py list
```

## If something goes wrong

| What you see | What to do |
|---|---|
| `CUDA out of memory` | add `--minutes 10 --batch 1`. This needs under 2 GB. A few borderline calls may differ |
| the computer runs out of memory | add `--minutes 10` |
| a recording says `FAILED` | it is skipped and the rest goes on. Usually the file is empty or damaged |
| `weights/... is damaged` | run the `git checkout` command it prints |
| `NOT OK` from `check` | install the package versions noted in `requirements.txt` |
| results look odd on a stereo file | the first channel is used. Choose another with `--channel 2` |

## What changed in version 2

| | Version 1 | Version 2 |
|---|---|---|
| One call listed twice | about one entry in nine | joined into one entry |
| Almost level machine tones | listed as trills | left out |
| What is not a dugong | learned only from what nobody had marked | learned also from Langkawi, where there are none |
| Dolphins | listed as chirps with a high score | named `dolphin`, or `dolphin or dugong?` if it cannot tell |
| How sure is it | a raw score | a chance in percent |
| June list | 923 entries, 60% real | 735 entries, 66% real. One marked trill fewer |
| Faint chirps | | must be about half a decibel louder to be listed |
| Self-check | needs a recording that is not in git | draws its own calls |

The hearing itself is the same. [How each step was measured](../20261227_progress_review/REVIEW.md)

## What is in `weights/`

| File | What it is |
|---|---|
| `ear_april.pt` | **the detector.** Trained on synthetic calls mixed into April background sound. No annotation was used |
| `names_v2.npz` | **decides which voices are dugongs** in version 2, chirp or trill, and the chance. Learned from 1,041 annotated April calls, 12 recordings made at Langkawi, and two meetings with dolphins. No annotation of the last two was used |
| `names_april.npz` | the same for version 1, learned from April only |
| `ear_june.pt` | the detector trained on June background sound. It gave the April results and the dolphin test in README.md |
| `contours_april.npz`, `contours_june.npz` | call shapes heard without labels, mixed into the synthetic calls. Needed only to train again |
| `SHA256SUMS` | checksums, verified by `check` |

How it works and where it is weak: [README.md](README.md). To train an ear on background sound from another place, see [`train.py`](train.py). No annotation is needed for that step.
