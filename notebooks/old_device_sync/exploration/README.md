# Exploration scripts (scratch work behind the notebook)

These are the throw-away scripts used to find out what the signals look like and which timing method is trustworthy,
kept for the record. The notebook `../old_device_sync_guide.ipynb` reproduces everything from scratch and is the reference.

| script | what it did |
|---|---|
| `lib.py` | decode FLAC channel 4 (ffmpeg `pan`), decimate to 20 kHz; decode video audio with decoded-frame timestamps; band-pass/envelope helpers |
| `meas.py` | first multi-method offset measurement (50 % envelope onset, envelope xcorr, waveform xcorr, impulse) |
| `meas2.py` | same for all five 6-min recordings plus a (poor) DC-pulse edge detector |
| `robust.py` | sensitivity to band width / order / window (aborted by a bug for recordings 2-5; superseded by `mf.py`) |
| `mf.py` | matched filter with ideal Hann-tone templates, pre-filter width test |
| `final.py` | matched-filter offsets + Monte Carlo timing error + half-template distortion test for the 5 recordings |

Paths inside the scripts point at the scratchpad of the session that produced them; run the notebook instead.
