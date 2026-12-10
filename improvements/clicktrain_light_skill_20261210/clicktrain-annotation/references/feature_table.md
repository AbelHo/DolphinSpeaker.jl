# The inputs: detection label file and click feature table

## What the method needs

1. **A detection label file**: an Audacity label file, one line per detected impulse,
   `start<TAB>end<TAB>label`, in time order, with no spectral-selection lines (lines starting with a backslash).
   On the D3 recordings this is `combined_impulse__audacity.txt`, written by the impulse detector (`detect_impulse`
   in DolphinSpeaker.jl; it ran on ch5).
2. **The click feature table made from that file**: `<label file without extension>__features.csv`, one row per
   label line in the same order, written by `extract_click_features` in DolphinSpeaker.jl `src/click_features.jl`.

`profile_input.py` checks that the two line up (same length, `idx` = 1..n, peak times within 1 ms of the label times).

## Columns the scripts read

| Column | Used for |
|---|---|
| `idx` | line number in the label file (checked) |
| `peak_time_s` | click time (the Hilbert-envelope peak on the reference channel) |
| `pp_db` | level on the reference channel (review lists) |
| `pp_db_ch<ref>`, `pp_db_ch<a>`, `pp_db_ch<b>` | level per hydrophone: mean level and channel level pattern |
| `tdoa_ch<a>_smp`, `tdoa_ch<b>_smp` | TDOA of the two other hydrophones against the reference (samples, positive = later) |
| `xcorr_ch<a>`, `xcorr_ch<b>` | how reliable each TDOA is |
| `bp_<lo>_<hi>k_db` (all of them) | band-spectrum shape |
| `dur_10db_us` | tonal test (long, narrowband events) |
| `centroid_khz` | fragment joins |

`<ref>` is the config's `ref_channel`, `<a>` and `<b>` its `tdoa_channels`. On the D3 device the feature table was
made with reference ch5 and TDOA channels ch3 and ch4.

## Making the feature table (DolphinSpeaker.jl, Julia)

From the repository root, with the project environment:

```julia
include("src/click_features.jl")
# explicit settings (the D3 hydrophones are ch3-ch5; the detector ran on ch5):
df = extract_click_features("<recording>.WAV", "<detections>__audacity.txt";
                            channels=3:5, ref_channel=5, band_pass=[5000, Inf])
# writes <detections>__features.csv next to the label file
```

Run it as a script so it survives a long run, for example
`julia --project=. -e 'include("src/click_features.jl"); extract_click_features(ARGS[1], ARGS[2]; channels=3:5, ref_channel=5, band_pass=[5000, Inf])' <wav> <labels>`.
It reads the whole recording (RF64 files over 4 GB go through ffmpeg) and takes minutes for a 30-minute,
5-channel, 192 kHz file. Its docstring defines every column.

Set the config to match: `ref_channel` = the `ref_channel` used here, `tdoa_channels` = the other two hydrophones,
`sample_rate_hz` = the file's rate, `max_tdoa_samples` = largest hydrophone spacing / sound speed (about
1,540 m/s) × sample rate (the 0.18 m D3 triangle: 22.4 at 192 kHz).

If the user has only audio and no detections, the detector has to run first; that is outside this skill.
