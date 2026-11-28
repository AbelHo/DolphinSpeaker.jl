# HydroMoth tonal detector experiment

The two-April training protocol selected a multiresolution ridge detector with
a local waveform path test and a small tree score. On whole held April files
it matched 668 targets with 1,084 Raven-unmatched candidates across 123.32 h.
The original ridge summary score matched 464 targets at comparable workload
with 1,071 unmatched. The independent June test missed both target gates at
both operating points. The Julia integration is an experimental opt-in
backend for review.

## Scientific results

| Split and setting | Audio hours | Target events | TP | Unmatched | FN | Recall | Raw precision | Unmatched/h |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| D1_080426 held-file review | 60.74 | 555 | 265 | 999 | 290 | 47.75% | 20.97% | 16.45 |
| D1_120426 first independent recall first | 62.58 | 555 | 497 | 718,776 | 58 | 89.55% | 0.0691% | 11,485.36 |
| D1_120426 first independent review | 62.58 | 555 | 307 | 3,381 | 248 | 55.32% | 8.32% | 54.03 |
| Both April folders, held-file recall first | 123.32 | 1,110 | 1,000 | 262,279 | 110 | 90.09% | 0.380% | 2,126.84 |
| Both April folders, held-file review | 123.32 | 1,110 | 668 | 1,084 | 442 | 60.18% | 38.13% | 8.79 |
| D1_180626 final independent recall first | 82.17 | 188 | 158 | 235,935 | 30 | 84.04% | 0.0669% | 2,871.31 |
| D1_180626 final independent review | 82.17 | 188 | 78 | 521 | 110 | 41.49% | 13.02% | 6.34 |

The table uses one-to-one temporal IoU ≥0.30 over every available recording
hour. The stage artifacts contain IoU ≥0.50, F1, Jaccard, per-file and
per-reference-class results, faint subsets, chance controls, timing errors,
prediction tables and exact scores. Scores on folds sharing the April
deployments are grouped development evidence. The first D1_120426 result was
preserved before reuse. June was evaluated once with the April-frozen score
and settings. Follow-up June processing compared implementation outputs
without selecting parameters.

- [Full 50-minute pilot, D1 tuning and same-band baseline](D1_REPORT.md)
- [First independent April validation](D2_VALIDATION.md)
- [Grouped April improvement and matched-load comparison](APRIL_FALLBACK.md)
- [Adjacent phase experiment and selection](PHASE_SUPPORT.md)
- [Final June test and review coverage](JUNE_FINAL_TEST.md)
- [Methods, data scope and matching](METHODS.md)
- [Reproduction commands](LAUNCH.md)

The audits cover 249 inventoried FLAC files. Two April Raven targets refer to
one missing recording. One more April recording has unknown recorded duration
and zero decodable PCM samples. Independent waveform reads established that
zero analyzed duration, and valid audio bytes were unchanged by the I/O
adapter. June has 50 files with zero Raven rows. Unmatched remains a
Raven-relative burden measure. The samples exposed clear tonal fragments and
transient clutter, especially in partially annotated files. Source-specific
false alarms and exhaustive negative precision require independently
reviewed continuous audio. The saved PAMGuard configuration was available.
A runnable and scored PAMGuard comparison was unavailable.

## Native verification

The shipped profile contains the 96 exact frozen trees, the same feature
order, the fixed 3.5 review cutoff and −1.5 recall-first cutoff. Julia reads
the selected stream through FFmpeg and performs FFT, path following, ranking
and event suppression without Python. A separate launch with only FFmpeg and
FFprobe on its PATH, using copied native source and profile, returned the same
69 events on the 36-second field clip. [Packaged profile receipt](native_profile_identity.json)

| Public invocation | Setting | Python events | Julia events | Exact sample-boundary and scale pairs | Python Raven TP / unmatched / FN | Julia Raven TP / unmatched / FN |
| --- | --- | ---: | ---: | ---: | --- | --- |
| Full April pilot, streaming | Review | 575 | 580 | 574 | 267 / 308 / 54 | 267 / 313 / 54 |
| Full April pilot, streaming | Recall first | 3,796 | 3,800 | 3,795 | 310 / 3,486 / 11 | 310 / 3,490 / 11 |
| Full April pilot, combined | Review | 575 | 580 | 574 | 267 / 308 / 54 | 267 / 313 / 54 |
| Full April pilot, combined | Recall first | 3,796 | 3,800 | 3,795 | 310 / 3,486 / 11 | 310 / 3,490 / 11 |
| April field excerpt, combined | Review | 69 | 69 | 69 | 31 / 38 / 2 | 31 / 38 / 2 |
| April field excerpt, combined | Recall first | 194 | 194 | 194 | 33 / 161 / 0 | 33 / 161 / 0 |
| Full June file, streaming | Review | 59 | 59 | 59 | 12 / 47 / 61 | 12 / 47 / 61 |
| Full June file, streaming | Recall first | 1,650 | 1,650 | 1,650 | 55 / 1,595 / 18 | 55 / 1,595 / 18 |

Every paired onset and offset in those captures agreed exactly. The full
April pilot retains a few different suppression outcomes. A focused trace
identified identical 543 proposal times and scales in the affected core.
For members of one competition cluster, one Float32 ULP in accumulated
context strength crossed an exactly equaled tree split. That changed
event ranks and which overlapping proposals survived. The native code keeps
the fixed rules and thresholds. The April pilot's TP and FN were the same in
both implementations. [Pilot parity](native_pilot_parity.json) · [Roundoff diagnosis](native_path_roundoff.json) · [June file parity](native_june_parity.json)

A public suite passed 16 assertions covering empty waveform and file,
silence, end-of-file calls, 24/44.1/96 kHz dimensions, a call crossing a
32-second core, overlapping tones with a transient, and supported trace
points. The actual legacy and combined ridge checks used the ordinary
impulse, train and boat procedures. All four custom legacy hooks were
invoked. Saving at one ridge threshold kept the other threshold runnable
and the exact prior ridge result skippable. The 36-second combined run
returned 4,089 impulse detections and 78 boat detections at both ridge cuts.

On this workstation, the streaming public calls took 21.43 s and 12.49 s for
the 50-minute April pilot at review and recall-first, respectively. The
first call includes JIT compilation. GNU time measured 1,775,160 KiB
peak process RSS and 158.29 s including Julia package loading and both
calls. The stream held a 37-second maximum waveform window, 1,682 context
proposals and at most 370 pending scored proposals. The complete June
streaming file took 22.19 s and 14.02 s, with 1,796,588 KiB maximum process
RSS. The 36-second combined calls took 17.24 s and 1.19 s, with
1,621,304 KiB maximum process RSS including loading. The complete combined
50-minute file took 45.29 s and 26.02 s and peaked at 6,253,092 KiB, with
195.64 s total process wall time. Both combined settings executed the actual
impulse, train and boat branches and returned 339,057 impulses and 7,331 boat
detections. Their ridge event CSVs matched the corresponding streaming
outputs byte for byte. The existing HydroMoth preset and signal smoke tests
passed 38 assertions. A separate atomic JLD2 roundtrip and isolated runtime
probe passed. [Native runtime receipt](native_runtime_benchmarks.json)

Use the production options in [the HydroMoth usage guide](../../docs/hydromoth_dugong_tonal.md).

The receiver-selection follow-up passed 44 public assertions. A two-channel
fixture contained a tonal signal on physical channel 2 only. Excluding that
receiver removed the candidate in both filename and tuple calls. Enabling
it restored detections with channel 2 preserved. The combined path used the
same geometry, and output identities distinguished eligible channels and
reference changes. Both original mono pilot event CSVs and both mono
combined excerpt CSVs reproduced byte for byte. [Receiver-selection receipt](native_receiver_selection.json)
