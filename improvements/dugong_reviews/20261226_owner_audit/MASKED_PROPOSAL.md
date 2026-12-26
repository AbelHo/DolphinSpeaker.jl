# Strongest next test

**Try predicting the missing sound from its surroundings, then test that prediction on audio the search never saw.** Keep a complete listening contour and a separate estimate of the intervals an annotator would mark. Do this first on a small benchmark with the existing recordings and interventions. A larger training run does not yet have enough evidence behind it.

## Why this is the next question

The old detector searches for an unusually coherent moving tone. The same time-frequency samples then supply many of the measurements used to verify it. An accidental ridge has already won a search. Measuring its strength again can overstate the evidence. The two current front ends listen to the same waveform and share training history, so their agreement is also imperfect evidence.

There are two different limits in the new results.

* **Source evidence.** Each broad detector has ten time-and-band compatible trills the other lacks, before one-to-one conflicts. Only about a quarter of extra predicted trills in the survey were rated clear. Hard agreement would throw away rare supported examples.
* **Counting.** Even perfect single-interval trimming of every available parent could match only 211 or 210 trills. The nine tested policies together still cannot reach 217 jointly matched trills on either broad list. Changing a cutoff or learning which trough looks deepest leaves little headroom.

The next experiment has to earn its advantage on the waveform and then on natural recordings. More agreement with annotation boxes alone is insufficient.

## 1. Predict short missing blocks

Work on April using the existing groups. Use no new owner ratings or June labels. Freeze a development subset of uniformly sampled windows, archived high-confidence and difficult calls, the earlier sham and injection pairs, and repetitive machine and impulsive backgrounds. Keep these populations separate in reporting. A diagnostic restricted to annotated calls cannot estimate false alarms per hour.

1. First use sustained contours, where enough sound remains on both sides of a short gap. Define a deterministic grid of hidden blocks independent of detections. Run a small local ridge search on the visible samples **after hiding the block**. Respect analysis-window overlap. Exclude every analysis frame whose support touches hidden samples. Estimate whitening and local background from visible samples too. The historical full-audio path may identify examples for diagnosis. It cannot supply the candidate's hidden pitch, exact gap, endpoints or ranking in the predictive test.
2. Use a narrow family of continuations. Fit local frequency and slope from the left and right flanks. Allow a smoothly changing pitch and optional harmonics with slowly varying amplitudes. Include separate models for a fixed tone, broadband impulse, background alone and unrelated voices on the two sides. Use matched complexity or an explicit penalty for extra tracks. Marginalize plausible pitch errors. Do not carry a precise phase across a long, weak stretch.
3. Before revealing the block, save a distribution over its frequency and harmonic support. On the held samples score how much more energy lies on that distribution than on matched displaced curves. Include a local off-frequency and a time-displaced control, and repeat after exchanging the right flanks of similar events. Aggregate once per parent. Multiple windows on one event share information.
4. Preserve a route for short, isolated sounds where the test has no useful context. Missing evidence is unknown. A fade below the instrument's noise can be indistinguishable from silence. Report that category explicitly. Reconstruct or reconnect a line only if its prediction beats a matched nuisance model. Preserve competing alternatives while the evidence remains weak.

A small test can use a deterministic grid with 32 and 64 ms hidden blocks and one common fit recipe. The first check is whether the method distinguishes continuous fades from stops on the existing 400 paired interventions more often than chance with a paired uncertainty interval above chance on both front ends. Include the stop, fade and unresolved rates at fixed retained coverage. If it helps identify a tonal signal but cannot distinguish stops, use it only for detection. A truly hidden block with no measurable signal cannot identify a biological endpoint.

## 2. Measure the gain before learning to rank

Generate candidate paths from both views and the supported continuations. Keep actual observed frequency support. Do not fill a gap just to get traversal credit. Collapse equivalent paths for review and keep their competing intervals within the same parent. Recompute the [compatibility and assignment bounds](results/oracle.tsv) on fit dates before fitting a selector.

I would require visible headroom beyond the goal before a larger model. A useful screening target is at least 95% compatible one-to-one support for each subtype on development dates at time IoU .30 and band IoU .10, including competition between candidates. On the full April denominator this would be 793 chirps and 228 trills. This is a proposed engineering margin. The field targets are unchanged. If most additional support disappears under the shifted controls or requires near-exhaustive review, stop.

## 3. Learn what gets marked separately from what emitted sound

Only if the new path set supplies headroom, use existing Raven marks on the fit dates. Within parents that have a compatible mark, compare evidence for one continuous span, separated audible spans and an uncertain interval. A small duration model or dynamic program can score sequences of nonoverlapping intervals by measured ridge support, noise level and how long each gap persists. Learn boundary evidence from within-recording contrasts. An unmarked bout is not a negative example. A marked loud patch does not prove that the source stopped outside it.

Return one stable parent for playback. Show the measured core, alternatives and any unresolved gap. Count each exported interval against the event budget. Call an output a biological event only if the intervention and independent evidence justify it. Otherwise it is an estimate of annotation extent.

## 4. What would change the decision?

* Run fixed whole-date rotations, transfer numerical cutoffs, and compare against the existing switch, score plus peak, conservative cuts and matched-count timing controls. Report rows, merged listening seconds, one-to-one time and joint matches, stricter .50 matches, isolation, duplicates and unmatched rows.
* Claim a meaningful improvement only if both subtypes improve at a comparable workload, the gain survives time-and-band testing, and it is not driven by one recording or by splitting continuous fades. Keep the December human ratings as an external description of the old sample. A new queue outside that support cannot inherit its clear fraction.
* No new human annotation is needed for this development test. Final evidence for >90% recall per subtype and >80% verified precision at one setting requires a frozen model on genuinely new recordings, randomly chosen continuous listening windows including quiet periods, and a blinded representative sample of detections. Existing April and June comparisons cannot do that job.

The main risk is identifiability. With one hydrophone, weak traces can support multiple physically plausible explanations. A successful method may improve detection and localization while leaving some counts unresolved. That is a useful outcome if it is reported honestly.
