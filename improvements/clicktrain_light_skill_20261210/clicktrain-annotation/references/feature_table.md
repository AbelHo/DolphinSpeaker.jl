# The inputs: detection label file and click feature table

Read this file when the requester has no feature table yet, when the input check fails on a column, or when you set
`array` and `features` values for a new device.

## What the method needs

1. **A detection label file**: an Audacity label file, one line per detected impulse,
   `start<TAB>end<TAB>label`, in time order, with no spectral-selection lines (lines starting with a backslash).
   The impulse detector (`detect_impulse` in DolphinSpeaker.jl, `src/detector_impulsive.jl`) writes one.
2. **The click feature table made from that file**: one row per label line in the same order, written by
   `extract_click_features` in DolphinSpeaker.jl, `src/click_features.jl` (by default
   `<label file without extension>__features.csv`; gzip, `.csv.gz`, is read as well).

`profile_input.py` (SKILL.md step 3) checks that the two line up: same length, `idx` = 1..n, peak times within 1 ms of
the label times. It also stops when fewer than `inputs.min_detections` detections remain or fewer than 4 band-power
columns are usable.

## Columns the scripts read

The array has a reference channel `<ref>` (`array.ref_channel`) and TDOA channels `<c>`: every other sensor in
`[[array.sensors]]`. `common.required_columns` lists exactly these:

| Column | Per | Used for |
|---|---|---|
| `idx` | detection | line number in the label file (checked) |
| `peak_time_s` | detection | click time (the Hilbert-envelope peak on the reference channel) |
| `pp_db` | detection | level on the reference channel (review lists) |
| `dur_10db_us` | detection | tonal test (long, narrowband events) |
| `centroid_khz` | detection | fragment joins |
| `pp_db_ch<ref>` | reference | level per sensor: mean level and channel level pattern |
| `pp_db_ch<c>` | TDOA channel | as above |
| `tdoa_ch<c>_smp` | TDOA channel | TDOA against the reference, in samples at the recording's rate (positive = later than the reference) |
| `xcorr_ch<c>` | TDOA channel | how reliable that TDOA is |
| `bp_<lo>_<hi>k_db` | band (all of them) | band-spectrum shape |

Example: a 4-sensor array with channels 1-4 and reference 4 needs `pp_db_ch1` ... `pp_db_ch4`, `tdoa_ch1_smp`,
`tdoa_ch2_smp`, `tdoa_ch3_smp` and `xcorr_ch1` ... `xcorr_ch3`. On the D3 device the table was made with reference
ch5 and TDOA channels ch3 and ch4.

## Choosing the settings

- **Channels and reference.** `channels` = every sensor of the array; `ref_channel` = the channel the detector ran on
  (usually the one with the best signal). Use the same numbers in `[[array.sensors]]` and `array.ref_channel`.
- **Lag search, `max_tdoa_s`.** It must be at least the array's aperture (the largest distance between two sensors)
  divided by the sound speed, with some margin: a TDOA outside the search range cannot be measured. 1.15 × aperture /
  c works. Put the same value in the job file, in ms: `features.max_tdoa_ms`. The method treats a TDOA at the last
  lag of the search as a failed estimate; that edge is `ceil(max_tdoa_s × rate) − 0.1` samples
  (`array.lag_search_edge_samples = "auto"`). D3: 0.15 ms at 192 kHz, edge 28.9 samples for a 22.4-sample array.
- **Band edges, `band_edges_hz`.** The default edges run to 80 kHz and then fs/2, which suits 192 kHz. At a lower
  rate keep only the edges below fs/2 and end with fs/2, as `regression/make_scenarios.jl` does:
  `edges = [filter(<(fs / 2), [0, 5e3, 10e3, 20e3, 30e3, 40e3, 50e3, 60e3, 70e3, 80e3]); fs / 2]`. Bands that are
  empty in every row (as happens below 160 kHz with the default edges) are dropped by the method, but a band with
  edges in the wrong order is not. The spectrum cue needs at least 4 usable bands (the lowest is skipped by
  `features.skip_first_bands`).
- **High-pass, `band_pass`.** `[5000, Inf]` for dolphins (D3). For a species with lower-frequency clicks, lower it;
  use the same band pass for the detector and the features.
- **Sample rate.** Whatever the file has: set `array.sample_rate_hz` to it. TDOAs are rescaled to 192 kHz inside the
  method.

## Making the feature table (DolphinSpeaker.jl, Julia)

**If the detections come from the full-dataset runner** (`run_contiguous_folders_multitdoa_2`), the runner can write
the table itself: `click_features=true` (or `--click-features` in `src/run_multitdoa_3.jl`) writes
`combined_impulse__audacity__features.csv` next to `combined_impulse__audacity.txt`, with the D3 settings below for
rigs A and B. It reads one recorder file at a time plus a margin of its neighbours, so the table equals one made from
the joined recording. `click_trains=true` also runs this skill's pipeline on it.

Otherwise, from the repository root, with the project environment:

```julia
include("src/click_features.jl")
df = extract_click_features("<recording>.WAV", "<detections>__audacity.txt";
                            channels=1:4, ref_channel=4, band_pass=[5000, Inf],
                            max_tdoa_s=0.19e-3)           # >= aperture / sound speed (here 0.25 m / 1540 m/s)
# writes <detections>__audacity__features.csv next to the label file
```

D3 device: `channels=3:5, ref_channel=5, band_pass=[5000, Inf]` (the default `max_tdoa_s` of 0.15 ms fits its 0.18 m
triangle).

Run it as a script so it survives a long run, for example
`julia --project=. -e 'include("src/click_features.jl"); extract_click_features(ARGS[1], ARGS[2]; channels=1:4, ref_channel=4, band_pass=[5000, Inf], max_tdoa_s=0.19e-3)' <wav> <labels>`.
It reads the whole recording (RF64 files over 4 GB go through ffmpeg) and takes minutes for a 30-minute,
5-channel, 192 kHz file. Its docstring defines every column.

## Making the detections first

If the requester has only audio, the detector has to run first. That is outside this skill's scripts, but
`regression/make_scenarios.jl` (next to this skill, in the improvements folder) is a working example from audio to
both input files:

```julia
include("src/detector_impulsive.jl")   # detect_impulse, audacity_label
include("src/click_features.jl")       # extract_click_features, read_audacity_labels, read_audio_for_features
data, fs, scale = read_audio_for_features(wav)
res = detect_impulse(("name", Float64.(data) .* scale, fs), nothing; band_pass=[5000, Inf], ref_channel=4,
                     dist=round(Int, 77 * fs / 192000),     # 0.4 ms minimum spacing
                     window=-50:50, threshold=nothing, impulsive_autothreshold_median_ratio=9,
                     return_datafilt=false)
audacity_label(res.pind_good ./ fs, "detections__audacity.txt")
feat = extract_click_features(data, fs, read_audacity_labels("detections__audacity.txt");
                              scale=scale, channels=1:4, ref_channel=4, band_pass=[5000, Inf],
                              band_edges_hz=edges, max_tdoa_s=max_tdoa_s)
```

`threshold=nothing` sets the threshold automatically (9 × the 0.75 quantile of the envelope), so it follows the
noise level of each file. Give `ref_channel` explicitly: the detector's default is a device setting.
