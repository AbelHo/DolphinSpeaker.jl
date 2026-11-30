# Dugong chirp and trill detector learnings

## Evidence from the pilot annotations before fitting

- Raven selections 633 and 634 in `20260411_020000.flac` have centers 3.1 ms apart, yet their frequency boxes are 6.08–7.96 kHz and 9.74–12.89 kHz. A detector on a 4 ms time grid must retain frequency to represent both calls. This pair provides a direct check on target encoding and duplicate suppression.
- The pilot contains 313 chirps and eight trills. The trills occur in three bouts, containing two, five and one respectively under the 30-second gap definition. A pooled recall score can hide the loss of every trill; the pilot's strict trill-recall gate requires eight hits. These counts describe the pilot, not transfer to another recording.

The source for these observations is the pilot recording's rows in `D1_080426/20260408_090547.Table.1.selections.txt`. Add subsequent measured findings with a link to the relevant report or experiment.
