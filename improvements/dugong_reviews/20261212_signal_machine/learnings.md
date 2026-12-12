# Learnings

Scientific and engineering findings that should outlive this experiment. Newest sections last.

## What the old numbers were really measuring

- **The reference is incomplete, and the top of every old queue is full of real calls.** A random 36 of the 438 "distant" 10/h alerts contained textbook arch chirps that nobody annotated (April 12 15:00 at 1785.6 s, April 13 01:00 at 2077.2 s, April 13 20:00 at 1866.0 s) and long harmonic calls. Raven precision understates a good detector, and it understates a better detector more.
- **Hard-negative mining is unsafe on unlabelled audio.** With random misses by the annotator, a classifier of "annotated vs everything else" still ranks correctly, because unannotated calls only scale the odds. Mining breaks that: it concentrates weight on exactly the unannotated calls.

## Physics of the detection problem

- Chirps here are ∩-shaped arches, 60–150 ms, usually one visible line at 3–5 kHz. Trills are one long wavering line. Both are a single smooth oscillator. Nearly everything else is broadband snaps, low-frequency bumps and damped bubble tones.
- **Phase scrambling is a label-free null.** Random sign flips about every 0.7–1.5 ms leave |x| untouched, so every snap and swell stays, but no oscillator survives. Detections on the scrambled copy give the false-alarm rate of the same minutes. Very strong calls leave a smeared residue, so use 0.7 ms or less.
- **Weight samples by 1/instantaneous noise power, taken as the median over sub-bands.** A snap fills all sub-bands and a tone fills one, so snaps lose weight without touching the call. Scoring the weighted window by its own noise sum keeps unit-mean noise power.
- **Cap the evidence of one look.** With a pure exponential noise model a single loud 21 ms frame scored 180 nats in scrambled audio. Admitting one outlier look per thousand, and normalising by the louder sideband, cut the strongest false path from 180 to 27 nats and the count above 10 nats by five.
- **A hand-built path tracker pays for curvature.** Dynamic programming over (frequency, chirp rate) charges an arch for every change of rate, so only its tip scored and time overlap failed. Cheap bends instead let paths cross 300 ms of noise and chain neighbouring chirps into one 2 s event. The prior over whole contours matters more than the transform.

## Learning from dreamed sounds

- **A network trained only on synthetic voices in unlabelled sea noise transfers to real dugong calls.** The teacher is a renderer (smooth contour, harmonics, envelope, multipath, SNR) plus distractors (bubbles, bursts, steady lines). Truth is exact at every time-frequency cell, positives are unlimited, and no unverified negative is needed.
