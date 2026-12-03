# Dugong chirp and trill detector learnings

## Evidence from the pilot annotations before fitting

- Raven selections 633 and 634 in `20260411_020000.flac` have centers 3.1 ms apart, yet their frequency boxes are 6.08–7.96 kHz and 9.74–12.89 kHz. A detector on a 4 ms time grid must retain frequency to represent both calls. This pair provides a direct check on target encoding and duplicate suppression.
- The pilot contains 313 chirps and eight trills. The trills occur in three bouts, containing two, five and one respectively under the 30-second gap definition. A pooled recall score can hide the loss of every trill; the pilot's strict trill-recall gate requires eight hits. These counts describe the pilot, not transfer to another recording.

The source for these observations is the pilot recording's rows in `D1_080426/20260408_090547.Table.1.selections.txt`. Add subsequent measured findings with a link to the relevant report or experiment.

## Verified pilot implementation behavior

- Selections 633 and 634 encode into separate short-head cells `(100, 33)` and `(101, 20)` in the same test crop. Joint temporal and frequency suppression retained both original Raven boxes and removed their exact duplicate copies. This verifies representability and decoder behavior on the measured geometry.
- The pilot's background partitions cover exactly 144,000,000 samples. After removing eight seconds on the training side of each held boundary, the singleton training sets retain all their targets and 860.144 s, 902.560 s, and 917.296 s of raw support. The strict preceding two-second features agreed to `1e-6` for identical sample support processed at different chunk positions. See [pilot splitting and feature code](corpus.py).
- Local-grid float32 offset addition shifted absolute times by up to 1.954 μs when the same real excerpt used 16 s or 32 s cores. Computing the integer absolute frame sample before adding the sub-grid offset gave exact parity across 384 raw proposals and 229 retained detections in the tested 64 seconds at 2,240–2,304 s. The bounded read buffer returned the same PCM as direct reads at the held boundaries.

## Measured pilot

- The 3,000 s held-bout pool failed the gate with both fits. At temporal IoU 0.30, mining changed chirp matches from 224/313 to 235/313 and trill matches from 2/8 to 1/8. Unmatched detections fell from 6,708 to 4,810, including a reduction from 3,633 to 2,561 in the first 29 minutes. The base and mined thresholds were selected separately on their inner folds, so these are operating-point changes rather than a fixed-cutoff ablation.
- At the 0.05 proposal floor, the mined held-bout fit matched 294 chirps and two trills both before and after suppression. The final cut discarded a possible match for 60 of 85 misses. Duplicate suppression caused no net lost matches in this fit. Six of eight held trills still lacked a valid IoU 0.30 assignment at the proposal floor, and no trill matched at IoU 0.50 at the selected cuts.
- The mined whole-file replay matched 309/313 chirps and all eight trills, with 1,153 unmatched detections and 21.56% precision. The gap from the held folds limits what the single-recording fit says about transfer to new bouts. The redetection and miss ledgers are in the [pilot report](PILOT_REPORT.md).


## Measured joint April development

- All four date folds covered both April folders, with 150 recordings and 123.31889 analyzed hours. The known empty FLAC was retained in the inventory at zero frames. The baseline mined fit found 818/834 chirps and 235/240 trills before suppression at confidence 0.05. Suppression changed those counts to 816 and 234. At the selected cutoff, 75 of its 99 misses had a valid match below threshold. This points to inference confidence and false positives as the larger April bottleneck.
- Stronger mining used closer-spaced, lower-score candidates and greater negative weight. At separately chosen cutoffs, the revision kept 751/834 chirps, changed trill matches from 224/240 to 223/240, and reduced unmatched detections from 316,989 to 313,801. Its precision was 0.3094%, at 2,544.63 unmatched detections per hour. Both recall gates passed, while precision fell far short of 80%.
- The frozen revision matched 77/106 faint targets on the held April dates, with 53/78 faint chirps and 24/28 faint trills. The revision and cutoff were selected using April only, followed by a fresh fit on all April audio. See [held-date results and the frozen threshold](APRIL_DEVELOPMENT.md).


## Independent June benchmark

- The frozen April CNN covered all 99 June recordings and 82.16995 analyzed hours. At confidence 0.10669060051441193 and temporal IoU 0.30 it recovered 110/123 chirps and 58/63 trills, with 163,854 unmatched detections and 0.1024% Raven-relative precision. Trill recall cleared the gate. Chirp recall was one match short and precision fell below the gate. The Julia integration gate remained closed.
- On the same 186 targets and hours, the frozen CNN had 11 more temporal matches and 72,082 fewer unmatched detections than ridge primary. At IoU 0.30, median absolute onset/offset error was 30.15/28.37 ms for the CNN and 42.60/30.88 ms for ridge primary, among their respective matches. Ridge review yielded 521 unmatched detections with 78 matches. All three settings missed the joint gate. See the [independent benchmark and verified prediction archive](JUNE_BENCHMARK.md).


## April precision follow-up

- On 123.32 hours of April held dates, 98.91% of the published CNN's 313,801 unmatched detections were far from a target interval or in a recording without chirp/trill annotations. Timing-compatible extras and near-target intervals accounted for 0.88%. Incomplete labels prevent assigning source identities to those categories. The original generator's matched score medians were lower on held dates (0.207–0.291) than on its own training dates (0.404–0.430), with a smaller shift in the unmatched P90 scores.
- At exactly 1,228 reviews on the same stored base proposals, CNN confidence recovered 45 targets (3.66%), a metadata ranker recovered 165 (13.44%), and adding independent acoustic features recovered 330 (26.87%). The latter improved over the base CNN in all four held folds. At retrospective joint recall above 90%, it reduced 657,623 unmatched detections to 320,902. The training-selected cut recovered 681/834 chirps and 218/240 trills, so the retrospective point did not transfer. High-band recall at the retrospective point was 38/47 compared with the CNN's 40/47. See [results and verified Raven inspection tables](precision_followup/RESULTS.md).

- One fixed 15 s same-band independent-neighbor boost added 15 matches at 10 reviews/h (330 to 345), while a 37% within-file shift lost 22 (330 to 308). The real boost displaced seven isolated and two high-band matches at that budget. At retrospective joint recall above 90%, real context reduced unmatched detections from 320,902 to 245,062 while retaining 751 chirps and changing trill matches from 226 to 223. These are held-label threshold-search results. Precision at that point remained 0.396%. See the [predeclared context comparison](precision_followup/CONTEXT_RESULTS.md).

- In a blinded April spectrogram review, broadband transients dominated 16/24 uniformly sampled unmatched boxes. None of those 24 displayed a clear isolated tonal contour, while 10/12 hidden matched controls did. One of 12 additional upper-score unmatched boxes displayed a clear contour. In a separate waveform trial, targeting detected pulses removed fewer existing unmatched boxes than the same attenuation shifted by 73 ms (54 versus 67 of 128). Visual co-occurrence with pulses alone does not justify a pulse veto. [Blinded examples and paired waveform trial](precision_review/REPORT.md)
- Raising held April chirp recall from just above 89% to just above 90% with the released CNN recovered eight chirps at a cost of 50,454 additional unmatched detections. Seven had predicted center frequency inside the Raven box and only one was labeled faint. Weak model scores extend to ordinary annotated chirps. [Selection-level evidence](precision_review/summary.json)
