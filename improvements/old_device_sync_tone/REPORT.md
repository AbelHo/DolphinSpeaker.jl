# Old-device sync tone: which recordings can be synced, and is the detector too strict?

Study of 2026-12-27: 30 sessions from 2021-04 to 2026-12, 66 full-length recordings (very short end-of-session files
left out), run through the current Julia sync and a patched copy. Nothing under `src/` or `test/` was changed.

## Short answer

- **The detector is too strict in one specific way.** It stops as soon as the *start* burst fails, even when the *end*
  burst is loud and clear. Using the end burst recovers most of the "faint" recordings: 29 → 41 of 66 now sync.
- **The other failures are not faint tones.** The camera simply did not record the signal (May and June 2021, March
  2024, early May 2023), or the recorder's copy of it is unusable (January 2024). No threshold change helps those.
- **Recommendation: apply `proposal.patch`.** Every recording that syncs today gives exactly the same result.

## Per session

SNR is the matched-filter peak over the median; "ratio" is peak over the second peak. Today a burst needs SNR ≥ 8 and
ratio ≥ 2.5. Values are medians. Offset = camera time minus recorder time, for the recordings that sync with the patch.

| session | rec. | tone in camera | start SNR / ratio | end SNR / ratio | offset s | drift ppm | syncs now → patched |
|---|---|---|---|---|---|---|---|
| 2021-04-23 | 2 | present | 87 / 14 | 25 / 13 | -0.31 … -0.30 | -20 … -16 | 2 → 2 |
| 2021-05-18 | 4 | **absent** | 3 / 1.1 | 3 / 1.0 | – | – | 0 → 0 |
| 2021-05-20 | 4 | **absent** | 4 / 1.1 | 3 / 1.0 | – | – | 0 → 0 |
| 2021-05-21 | 4 | **absent** | 4 / 1.2 | 3 / 1.1 | – | – | 0 → 0 |
| 2021-06-02 | 2 | **absent** | 4 / 1.1 | 4 / 1.1 | – | – | 0 → 0 |
| 2021-09-16 | 2 | present | 33 / 5 | 36 / 8 | -0.51 … -0.30 | -74 … -30 | 2 → 2 |
| 2021-11-02 | 2 | start absent, end faint/clear | 4 / 1.0 | 9 / 4.5 | -0.30 … -0.18 | – | 0 → **2** |
| 2021-11-18 | 5 | start faint, end clear | 7 / 1.4 | 14 / 7 | -1.17 … -0.27 | -89 … -64 | 1 → **5** |
| 2021-12-14 | 2 | start faint, end clear | 11 / 2.2 | 21 / 10 | -2.16 … -0.31 | -99 … -92 | 0 → **2** |
| 2022-02-25 | 2 | start absent, end faint | 5 / 1.1 | 8 / 4.1 | -0.33 | – | 0 → **1** |
| 2022-06-02 | 2 | start faint, end clear | 11 / 2.1 | 47 / 17 | -0.44 … -0.32 | – | 0 → **2** |
| 2022-07-12 | 5 | present | 42 / 6 | 11 / 7 | -0.58 … -0.25 | -98 … -38 | 5 → 5 |
| 2022-11-16 | 2 | present | 23 / 5 | 42 / 18 | -0.30 … -0.28 | -72 … -43 | 2 → 2 |
| 2023-02-21 | 2 | present | 93 / 27 | 144 / 55 | -0.31 | -43 | 2 → 2 |
| 2023-05-05 | 2 | **absent** (recorder copy also 50× weak) | 3 / 1.1 | – | – | – | 0 → 0 |
| 2023-05-11 | 5 | **absent** (recorder copy 300× weak) | 2 / 1.1 | 2 / 1.0 | – | – | 0 → 0 |
| 2023-06-29 | 2 | present (recorder copy 30× weak) | 176 / 42 | – | -0.33 … -0.17 | – | 1 → **2** |
| 2023-09-12 | 2 | present | 175 / 33 | 117 / 53 | -0.33 … -0.23 | -46 … -9 | 2 → 2 |
| 2023-11-13 | 2 | present | 303 / 99 | 144 / 49 | -1.24 … -0.69 | +29 | 2 → 2 |
| 2024-01-09 | 1 | present, but recorder copy lost in mains hum | – | – | (-0.31) | – | 0 → 0 |
| 2024-03-15 | 2 | **absent** | 2 / 1.0 | 2 / 1.0 | – | – | 0 → 0 |
| 2024-09-11 | 2 | present | 104 / 17 | 75 / 37 | -0.20 … -0.14 | -52 … -44 | 2 → 2 |
| 2024-11-22 … 2026-01-02 (5 sessions) | 5 | present | 28–141 | 38–106 | -0.75 … -0.11 | -87 … -53 | 5 → 5 |
| 2026-03-31, 08-07, 12-16 | 3 | present | 106–427 | 89–294 | -0.16 … -0.15 | +19 … +29 | 3 → 3 |

The `After foam/.../2. 20_05_2021` folder is a second copy of 2021-05-20 with the same result, so it is counted once.

## 1. Per failing session: absent, faint, shifted, clipped, other frequency?

**May 2021 (18, 20, 21 May), 2 June 2021, 15 March 2024, 5 and 11 May 2023: absent from the camera sound.** Checked:

- no burst at any lag in the whole file (not only ±30 s), with mains hum removed;
- start burst, end burst and the recorder's DC pulse searched *together* (all except 5 May 2023, where the recorder's
  end burst is too weak): the best score is no higher than when the end burst is deliberately placed at impossible times;
- a fake signal added to the same camera sound is still found at 0.009 of full scale (often 0.003). Where the tone
  works it arrives at about 0.05. So anything there is more than about 6× (usually 15×) below normal.

In most of them the camera sound is also unusually quiet (RMS about 0.04 against 0.1–0.2), which fits an unplugged
input, though I cannot prove that from the files. The user's idea that these are "just faint" does not hold for them.
In 2023-05 and 2023-06 the recorder's own channel 4 is also 30–300× weaker than normal: check that wiring.

**18 November 2021, the other case in the task: faint at the start, clear at the end.** The tone is there.

- The end burst passes the current rule in 4 of 5 recordings; the fifth has SNR 4.8, ratio 2.8.
- The offset differs per recording (-1.17 to -0.27 s), all inside the ±30 s search.
- The DC pulse shows in all 5 (ratio 2.8–4.9), and agrees with the end burst to within about 0.1 s.
- The start burst sits under a loud broadband noise that begins with the pulse.

The same pattern explains 2021-11-02, 2021-12-14, 2022-02-25 and 2022-06-02. Nothing points to another frequency (the
DC pulse, which has no single frequency, is missing wherever the tone is) or to clipping (the camera level in the May
2021 files peaks near 0.1 of full scale).

**9 January 2024: the other way round.** The camera has a clear start burst (SNR 106, ratio 39, offset -0.31 s), but
the recorder channel is so full of mains hum that the code cannot find its own tone there. Not fixed by this patch.
Only one recording was checked.

**A code bug found on the way.** When the recorder channel has a DC level (May and June 2023), resampling leaves a
spike at the very first sample, and the burst finder picks that spike instead of the tone (message "burst length
0.003 s"). The patch fixes it; it recovers one recording of 2023-06-29 and gives the others the correct message.

## 2. Another cue when the tone is absent?

**No.**

- Loud sounds shared by hydrophones and camera (envelopes in three bands, and the waveform): on 13 recordings whose
  offset is known, the best method landed within 0.1 s of it only 2 times. On the failing sessions the peaks do not
  stand out.
- The DC pulse is a good cue where the tone is *faint* (strong in 2021-11 to 2022-06), but it is missing wherever the
  tone is missing. Its timing is only good to about 0.1 s, so it can confirm a match but should not set the time. It
  would additionally confirm one refused recording (2022-02-25, first file). I did not add it.

## 3. Which change makes faint tones usable without accepting false ones?

The patch changes only what happens **after the start burst has failed**:

1. Use the end burst if it passes the current rule.
2. If it does not, still use it when ratio ≥ 2.5, SNR ≥ 4 and the offset is within ±5 s.
3. If a start burst that failed on its own lies where the end burst puts it (implied drift within 130 ppm, SNR ≥ 4),
   use it as a second mark, so the drift is measured.

Plus the first-sample spike fix. The thresholds for the start burst and the recorder are unchanged.

**False accepts** (2382 searches of real camera sound with the true sync signal cut out):

| rule | false accepts |
|---|---|
| current: SNR ≥ 8 and ratio ≥ 2.5 | 0 of 2382 (under 0.13% with 95% confidence) |
| SNR ≥ 8 alone, without the ratio | 4 of 2382 |
| faint end burst (ratio ≥ 2.5, SNR ≥ 4, within ±5 s) | 0 of 1968 in end and middle windows (under 0.15%); 2 of 414 near the recording start, where this rule is not used |
| agreeing start burst, by chance | about 0.02% |

The ratio is what protects against false matches, not the SNR.

**Timing error**

| case | median | worst seen |
|---|---|---|
| burst that passes today (injected, known time) | 2.5 ms | 14 ms |
| faint end burst (injected) | 3 ms | 9 ms |
| agreeing start burst (injected) | 4 ms | 16 ms |
| end burst only, drift from the session's other recordings (error at the start of the file) | 7 ms | 17 ms |
| end burst only, no measured drift in the session | 15 ms | 32 ms |

The last case applies to 2021-11-02, 2022-02-25 and part of 2022-06-02. The reported uncertainty covers it (±100 ppm
drift prior ≈ ±33 ms). If the campaign's drift is known, setting `sync.drift_ppm` removes most of that error.

**Sessions that work today give the same result:** all 29 recordings and all 16 fully working sessions have identical
offset, scale and number of marks. The existing tone tests pass (`test_t29_v4`, `test_t29_generic`), and the new test
fails on the current code.

**Not recommended**

- Lowering `min_mf_ratio`: chance peaks reach 2.8.
- Lowering `min_tone_ratio` (recorder side): it would add an end mark in 2023-06-29, but on the other recording of that
  day the recorder's noisy end burst gives a wrong frequency and a match 0.2 s off (SNR 38, ratio 2.0).

**One risk in the current rule, not changed here.** The DC pulse, 0.2 s before the start burst, has a sharp edge that
reaches the 3 kHz band. If a start burst were buried, the search could lock onto that edge and be 0.1–0.2 s wrong. It
did not happen in any accepted result here. A check that start and end offsets agree would catch it; the existing check
only catches the larger errors.

## 4. A failing pair inside a good session: borrow from the others?

**Offset: no. Drift: yes.**

- The offset is new in every recording. Within one session it differed by up to 0.54 s among recordings that sync
  today, and by 1.85 s on 2021-12-14 (-2.16 against -0.31 s). A borrowed offset would be silently wrong.
- The drift is stable enough to borrow, and the code already does this (7 ms median error above).
- So a pair with no usable burst must be left out (or marked by hand with a clap). Today one failing pair also makes the
  whole session `needs_sync`, so the recording has to be removed from the session for the rest to run.

## Limits

- Network sessions have 1–3 recordings each (5 for the failing ones), so a session marked "present" may still have a
  bad recording.
- The before/after comparison used compact stand-ins of the recorder files (channel 4, first 32 s and last 62 s,
  resampled), run through the real Julia functions, not the original 500 kHz files. The recorder-spike bug was
  confirmed on an original file.
- The new thresholds (SNR 4, ±5 s, 130 ppm) were chosen after seeing this data. The false-accept test does not depend
  on the failing recordings, but the recovered count (12 recordings) is not an independent test.
- The false-accept test could not contain every kind of noise; a single loud click can still produce a high ratio.
  That is equally true of the current rule.

## Files

`proposal.patch` (`git apply` from the repo root): `sync_generic_2.jl`, a test in `test_t29_v4.jl`, three lines in
`docs/calibrate_rig_sync.md`.

Scripts, in the order used (set `OLDSYNC_CACHE` and `OLDSYNC_MATS`; run the analysis ones from a scratch folder with
`PYTHONPATH` pointing here):

| script | what it does |
|---|---|
| `extract.py CACHE local\|net` | copies the needed parts of the recordings (read-only on the data) |
| `lib.py`, `det.py res` | current rule, hum-free burst search, whole-signal search |
| `pulse.py`, `joint.py`, `inj.py` | DC pulse; joint start+end+pulse test; how faint would still be found |
| `q2.py` | shared-sound cue |
| `null.py`, `nullsum.py` | false-accept rates |
| `err.py` | timing error by injection |
| `mkmat.py`, `run.jl REPO OUT.json` | run the Julia sync of any checkout on the cache |
| `summary.py cur.json new.json` | the tables behind this report |
