# Why the dugong chirp and trill detector loses precision

The released CNN assigned similar scores to many short patches of noise and to genuine chirps. On 123.32 hours of April recordings held out by date, lowering its cutoff from 0.11437 to 0.10669 recovered the eight additional chirps needed to cross 90% chirp recall. It added **50,454 unmatched detections** and recovered zero additional trills. Seven of the eight new matches had their predicted center frequency inside the Raven band. For the eighth, the CNN placed the box at 10.85–13.64 kHz while Raven marked 2.92–4.51 kHz. Only one of the eight was labeled faint. The exact eight selections and boxes are in the [diagnostic summary](summary.json).

The best tested improvement combined a score for a continuous frequency trace with evidence from nearby, independently detected events in a similar band. At roughly ten reviews per hour it more than doubled the number of annotated calls found. At the original high-recall requirement it removed 68,739 unmatched detections, leaving 245,062. At 974 matches, **at most 243 unmatched** are compatible with precision strictly above 80%. That remaining gap is about a factor of 1,000. [April context comparison](../precision_followup/CONTEXT_RESULTS.md)

## Where the detections came from

| Published April detections without a Raven chirp/trill match | Count | Share |
|---|---:|---:|
| Distant from targets in a target-containing file, or in a file without a target annotation, after accounting for other annotated overlaps | 310,387 | 98.91% |
| Eligible extra boxes or detections within 250 ms of a target | 2,754 | 0.88% |
| Overlapped another annotated category | 660 | 0.21% |

The short-duration output produced 245,830 of the 313,801 unmatched detections. Across both outputs, 202,372 unmatched boxes lasted 80–160 ms, a bin that also held 656 real matches. Likewise, 171,411 unmatched boxes and 661 matches had midpoint frequencies of 2–4 kHz. A duration or frequency veto in those ranges would discard much of the target population. Duplicate suppression or a more forgiving timing tolerance could affect only a small fraction of the burden. [April counts by duration, band and score](../precision_followup/RESULTS.md)

In the frozen June benchmark, 76,365 predictions fell in 50 files with no Raven rows. Even setting all of them aside leaves **87,489 unmatched**. Even restricting the calculation to the eight files known to contain labeled chirps or trills leaves **14,669 unmatched for 168 matches**. Some unmarked calls are plausible. The false-alert burden also occurs within known calling recordings. As a separate check, rotating the original predictions in time yielded 24–49 matches across five offsets versus 168 at their real times. Requiring a predicted center inside the annotation's frequency band yielded 17–40 shifted matches versus 164 at the real times. These are controls for coincidental overlap. All follow-up fitting and model selection used April. [Frozen June counts and shift controls](summary.json)

## What the boxes contain

One reviewer inspected 48 shuffled April spectrograms before seeing the file name, score or Raven match status. Each had a wide context view and a zoomed per-frequency contrast view. The random sample was drawn uniformly from unmatched detections, so its denominator is detections rather than hours. [Blinded case notes](blind_read.tsv)

| April sample | Clear isolated tonal contour | Possible | No visible isolated contour |
|---|---:|---:|---:|
| 24 random unmatched, from 20 files | 0 | 2 | 22 |
| 12 additional unmatched from the highest-scoring 1%, from 12 files | 1 | 4 | 7 |
| 12 hidden matched controls, six chirps and six trills | 10 | 2 | 0 |

Sixteen of the 24 random unmatched boxes were dominated by broadband transients, six by diffuse energy and two by stationary or repeating bands. Some true chirps visibly passed through pulses. High-score unmatched case 12 contained a short narrow contour more than 290 seconds from the nearest Raven selection in that file. Its source remains unresolved. This visual sample supports broadband interference as a common confusion and supplies no reliable species labels for individual pulses. [Six examples with the detector boxes](examples.jpg)

### Does removing pulses fix the score?

On a separate random sample, each April held-date CNN processed the original waveform, a version with local broadband pulses attenuated by up to 20 dB, and a control with the same gain pattern moved by 73 ms. The measurement required a prediction overlapping the original box in both time and frequency. Each candidate survived on its original waveform.

| Original candidate | Original | Pulse attenuation | Shifted attenuation |
|---|---:|---:|---:|
| Unmatched | 128/128 | 74/128 | 61/128 |
| Matched chirp | 64/64 | 59/64 | 57/64 |
| Matched trill | 64/64 | 58/64 | 56/64 |

Pulse-aligned attenuation removed 54 unmatched detections. The shifted control removed 67. The aligned treatment also lost 11 of the 128 matched controls. Random unmatched candidates started much closer to the cutoff than the controls. This test establishes sensitivity to editing the local waveform, and gives no evidence that blanket pulse attenuation is a selective remedy. These counts describe survival of existing boxes. Whole-recording precision and recall would require a separate rescan. [Paired waveform results](summary.json)

## What improved performance on held April dates

| Method and operating point | Chirps / 834 | Trills / 240 | Unmatched | Raven-relative precision |
|---|---:|---:|---:|---:|
| Released mined CNN, up to 10 reviews/h | 82 | 70 | 1,030 | 12.86% |
| Acoustic reranker, up to 10 reviews/h | 252 | 78 | 903 | 26.76% |
| Acoustic reranker with neighboring events, up to 10 reviews/h | 267 | 78 | 888 | **27.98%** |
| Released mined CNN, pooled cutoff giving both recalls >90% | 751 | 223 | 313,801 | 0.309% |
| Acoustic reranker with neighboring events, pooled cutoff giving both recalls >90% | 751 | 223 | 245,062 | **0.396%** |

The review cutoffs use the score distribution and the available review slots. The two high-recall cutoffs were identified retrospectively using held labels. Cutoffs chosen on training dates for the acoustic reranker yielded 681/834 chirps (81.65%) and 218/240 trills (90.83%) on held dates. A real deployment would need independent calibration. The underlying generator's median score for matched proposals fell from 0.404–0.430 on its training dates to 0.207–0.291 on held dates. Even the released CNN's best nonempty April cutoff by precision found just 14 targets in 61 predictions (22.95%). [Training-calibrated results](../precision_followup/RESULTS.md) · [Released score analysis](summary.json)

The strongest evidence for an improvement came from the sound inside each proposed box. At **exactly 1,228 reviews of the same base-model proposals**, the base CNN score found 45 targets, box geometry plus CNN outputs found 165, and adding an independently measured frequency path, sidebands, broadband energy and persistence found 330. The gain held across all four April date folds. Neighbor context added a further 15 hits at the ten-per-hour budget. Shifting the neighbor evidence within the recording produced 308 hits versus 345 for real neighbors and 330 using local acoustics alone. Real context also displaced seven isolated calls at that budget. [Matched-budget ablation](../precision_followup/RESULTS.md) · [Neighbor and shift experiment](../precision_followup/CONTEXT_RESULTS.md)

A fixed half-acoustic, half-context allocation at ten reviews per hour found 343 targets, including 20 isolated calls. The acoustic score alone found 26 isolated calls and the context score found 19. Splitting the review list restored one isolated call at that workload. The larger opportunity remains improving the score of the individual chirp or trill. [Equal-allocation experiment](../precision_followup/REVIEW_MIX_RESULTS.md)

## Where to invest next

1. **Train a second-stage verifier to recognize the contour in the proposed box.** Keep the permissive proposals and give the verifier two views of the recorded signal. One should resolve a short curved trace, its gaps and energy in neighboring frequency bins. The other should show the surrounding seconds, including simultaneous bursts across distant bands and machinery tones that continue through the box. A frame-level trace or a few expert-marked contour points on representative calls would supervise what the model must find. Include calls that cross pulses, weak and high-band chirps, isolated calls and long trills. The existing CNN learns from box centers. Its short output sees local structure and a preceding noise average, while the long output alone receives the dilated sequence features. [CNN architecture](../detector.py)
2. **Build the verifier's negative set from its actual mistakes.** Sample high-scoring and randomly selected proposals across April dates. Review them blind alongside known calls, keep confirmed pulse-only, persistent-tone and diffuse cases as negatives, and adjudicate plausible unmarked calls separately. Pair weak chirps with confusers of similar score, duration and frequency, including examples from the same recording. Check some entire uniformly sampled windows for missed calls and annotation coverage. This gives independent evidence about both Raven agreement and the real acoustic false-alert rate.
3. **Calibrate on recordings excluded from both stages of training.** Report the single fixed cutoff, per-type recall, unmatched/hour, isolated and high-band recovery. Use nearby calls as supporting evidence and preserve a route for a strong isolated contour. For the engineering decision, compare false alerts at the same per-type recall and the same review budget. Use fresh, exhaustively reviewed continuous audio for a new claim of generalization. The existing June numbers remain the benchmark for the released CNN.

## Reproduction

From the chirp/trill experiment directory, use the Python/CUDA environment and local April artifacts in the [experiment reproduction notes](../REPRODUCE.md). The full-resolution plots, unblinding key and paired score CSV are under `artifacts/precision_review/`. The six-example figure and compact counts travel with this report.

```sh
python precision_review/audit.py
python precision_review/pulse_probe.py
python precision_review/evidence_summary.py
```

The [April follow-up commands](../precision_followup/README.md) reproduce the ranking experiments and their per-recording Raven tables.
