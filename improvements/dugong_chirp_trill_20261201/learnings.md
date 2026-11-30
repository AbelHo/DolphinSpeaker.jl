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
