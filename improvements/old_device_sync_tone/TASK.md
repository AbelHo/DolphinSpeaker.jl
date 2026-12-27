# Task: old-device sync tone: which recordings can be synced, and is the detector too strict?

Repo: /home/spin/Documents/GitHub/DolphinSpeaker.jl (branch dev2). The lead session is working in this working tree right now.
Investigate and propose; do NOT edit files under src/ or test/, do not commit, do not touch other people's pending changes.

## Background
Old device = IP camera (.mkv, 20 fps, 8 kHz sound) + NI recorder (.mat HDF5, `data` samples x 4 channels, 500 kHz, `_1.mat` + `_2.mat`
halves). Recorder channel 4 carries the sync signal (DC pulse + Hann burst 3000 Hz near 1.9 s at the start, 2000 Hz burst about
27 s before the end); the same signal is wired into the camera's sound input. rigs/calf_hk_old.json has the sync settings.
Code: src/clicker_calibration/sync_generic_2.jl: pg_sync_from_tone_mf_2, pg_mf_find_burst_2, pg_mf_time_burst_2, pg_camera_audio_2 and the
defaults (min_mf_snr, min_mf_ratio, camera_search_s, ...). scripts/flac_video_sync_drift.py is the earlier study of the same method.

## What was seen (matched filter, start burst)
- Works: 2023-11, 2025, 2026 sessions (offsets -0.09 to -0.30 s, drift constant per campaign, +20..-85 ppm).
- "Not found in the camera sound", all 5 pairs, SNR about 3: /media/spin/anas2/data/calf/5 MALES Coop/mat&videos/2. 20_05_2021/Acoustics.
  Probably the same: .../old/After foam/5 MALES Coop/mat&videos/1. 18_05_2021/Acoustics. The recorder channel is clean there.
- Possibly weak or absent in the camera: .../data2/Coop/Raw videos/Four-way/Quatro-loops/An, Ao, Do, To, Ra/1. 11_05_2023/Acoustics
  (there channel 4 also has only 0.07 rms instead of 0.18) and .../X-shape/7 females/6. 18_11_2021/Acoustics.
- Clear 3 kHz tone in both: .../data2/Altruism/7 females/2022/Step_1/1. 12_07_2022/Acoustics.

## Questions
1. Per failing session: is the tone truly absent from the camera sound, or only faint, shifted (offset outside camera_search_s),
   clipped, or at another frequency? The user suspects many are just faint. Use evidence that can tell these apart: coherent averaging
   over the recordings of a session (they share an almost constant offset and drift), a wide lag search, start and end burst agreeing
   with a plausible drift, and a null distribution from times or lags where no tone can be.
2. Is there another usable cue when the tone is absent (for example loud sounds that hydrophones and the camera sound share)? Say so
   only if it holds up against the null distribution.
3. Which rule or threshold change makes faint tones usable WITHOUT accepting false ones? A wrong sync is worse than a refusal. Give
   the false-accept rate and the timing error for the current and the proposed rule. All sessions that work now must give the same result.
4. In a session where some pairs fail and others are good, can the failing pair be synced safely from the others, or must it be left out?

## Data and limits
- Local: /media/spin/anas2/data/calf (fast). More years: /home/spin/Documents/data/beluga/mnt/data2/{Coop,Altruism} and .../mnt/data/{Coop,Altruism};
  file list in /home/spin/Documents/data/beluga/mnt/results/echo_mkv.csv and rissos_mkv.csv (use only the Coop and Altruism rows). That is a SLOW
  network mount: one file at a time, read only the first and last ~60 s of the .mat (h5py slices); copy small .mkv files locally first.
- Data folders are READ-ONLY for you: never write, rename or delete there. Local free disk is limited: keep temporary copies under 20 GB and
  remove your own copies afterwards.
- Stay under 20 GB RAM. No sub-agents. Sample about 25 sessions spread over 2021-2026 rather than all of them.

## Deliver in improvements/old_device_sync_tone/
- REPORT.md: short, plain language: table per session (tone present / faint / absent, SNR, offset, drift), answers to 1-4, recommendation.
- the scripts you used, and proposal.patch: the smallest change to sync_generic_2.jl (against the current working tree) that implements the
  recommendation, with a test. Say if no change is justified.
