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
