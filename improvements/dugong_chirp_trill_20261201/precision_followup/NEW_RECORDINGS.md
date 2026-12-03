# Scan new recordings and review detections in Raven

## Which detector to use

The current acceptance criteria are above 90% recall for each call type and above 80% Raven-relative precision at one cutoff. Every tested model fell short of the joint criteria. Use the following as human-review tools.

| Option | Measured behavior | Role |
|---|---|---|
| CNN + acoustic reranker | 330 matches at exactly 1,228 reviews on held April dates. Metadata alone found 165 and the same CNN confidence found 45. | Default review queue. It recovered more isolated and high-band targets than context at 10 reviews/hour. |
| CNN + acoustic reranker + same-band context | Highest April match count of the compared systems at up to 10 reviews/hour. It found 345 in 1,233 reviews, compared with 330 in 1,233 for acoustic alone and 152 in 1,182 for the released mined CNN. | Review queue when overall yield takes priority over isolated and high-band calls. |
| Frozen mined CNN | Independently tested on 82.17 June hours. Recovered 110/123 chirps and 58/63 trills with 0.1024% Raven-relative precision. | Reproduce the published CNN operating point on new audio. Expect a large candidate list at its fixed cutoff. |
| Julia ridge review | Independently tested on the same June targets. Recovered 35/123 chirps and 43/63 trills with 13.02% Raven-relative precision. | Existing Julia review option with relatively few alerts and limited recall. |

The April acoustic results pool the held predictions from four matched CNN–ranker pairs. The follow-up did not produce a single all-April trained acoustic ranker, and these review results have no independent June estimate. The command below defaults to pair 1 for reproducibility. There is no evidence that this individual pair is best on new recordings. Changing the pair selects both its CNN and its matching ranker.

At the retrospectively selected April point with both recalls above 90%, contextual ranking had 0.396% precision. The threshold used held labels to locate that point and is unsuitable as a preselected production threshold. See the [same-pool April experiment](RESULTS.md), [context experiment](CONTEXT_RESULTS.md), [frozen June benchmark](../JUNE_BENCHMARK.md), and [public Julia ridge commands](../../../docs/hydromoth_dugong_tonal.md#experimental-ridge-backend).

### ROC and review burden

The reports include candidate ROC and event FROC for [acoustic](RESULTS.md#acoustic-reranker-roc-and-froc), [contextual](CONTEXT_RESULTS.md#contextual-reranker-roc-and-froc), and [frozen-cnn](../JUNE_BENCHMARK.md#frozen-cnn-roc-and-froc). Both [Julia ridge presets](../../tonal_ridge_20261128/JUNE_FINAL_TEST.md#ridge-roc-and-froc-for-chirps-and-trills) appear on the same curve. Candidate AUC summarizes the ranking within each archived pool. Compare review burden using event recall and unmatched detections per hour because the April and June pools differ.

Rebuild the figures and their compact metrics from the repository root with the saved score archives:

```sh
python improvements/dugong_chirp_trill_20261201/precision_followup/plot_roc.py
```

## Scan audio

Run from the DolphinSpeaker.jl repository root using the existing research Python environment. It uses PyTorch, NumPy, SciPy, Numba, SoundFile, joblib, and scikit-learn 1.9.1 for the archived ranker weights. For this workstation's CUDA setup, see the [environment commands](../REPRODUCE.md#dugong-chirp-and-trill-experiment). The script auto-selects CUDA when available. Pass `--device cpu` or `--device cuda` to select explicitly.

The CNN expects **48 kHz mono** audio. Give it a WAV or FLAC file, or a directory to walk recursively. Choose the receiver channel explicitly before making a mono copy of a multichannel recording. Use a new or empty output directory.

```sh
python improvements/dugong_chirp_trill_20261201/precision_followup/scan_recordings.py \
  /path/to/recordings --output /path/to/review-session \
  --method acoustic --detections-per-hour 10
```

- `--detections-per-hour 10` caps the review list across the folder's total audio duration. Score ties stay together, so the list can be shorter. A recording can contribute more or fewer than 10 selections per hour under a pooled budget.
- Use `--top 20` for up to twenty selections on a short file, or `--cutoff SCORE` to select by a known cutoff. Score scales differ by method.
- `--method contextual` adds the tested neighboring-event score to the same acoustic ranker. `--fold 1` through `--fold 4` choose a matched base CNN and acoustic ranker pair.
- `--method frozen-cnn` loads the independently benchmarked all-April CNN. With no review budget or cutoff override, it uses the published cutoff of `0.10669060051441193`.

Each input recording yields these files. Subfolder names are carried through for a directory input.

| Output | Contents |
|---|---|
| `proposals/<recording>.npz` | Raw detector peaks above 0.05, proposals after overlap suppression, scored proposals, score arrays, and acoustic features when ranking is enabled. |
| `detections/<recording>.tsv` | All scored candidates, with bounds, estimated subtype, CNN confidence, review rank score, head, and a Raven selection flag. The reranker uses CNN candidates above 0.075. |
| `raven/<recording>.Table.1.selections.txt` | Selected boxes in Raven format, including score and estimated type. |
| `manifest.json` | Method, input paths, duration, model weights and digests, score cutoff, output paths, and counts. |

Open the corresponding audio recording in Raven and import its selection table. Times are local to each recording. The estimated subtype is a separate CNN output. Benchmark recall uses time overlap with annotated calls.

## Code and weights

Paths in this table are relative to `improvements/dugong_chirp_trill_20261201/`.

| Component | Code | Saved weights |
|---|---|---|
| New-recording batch runner | [precision_followup/scan_recordings.py](scan_recordings.py) | Resolves and checks the exact local pairs below |
| CNN generator for ranked review | [detector.py](../detector.py) | `artifacts/april/mining/foldN/base.pt`, where `N` is 1 through 4 |
| Acoustic ranker | [ranker.py](ranker.py), [evidence.py](evidence.py) | `precision_followup/artifacts/models/acoustic/foldN.joblib` for the same `N` |
| Same-band context | [context.py](context.py) | Fixed rule using acoustic scores |
| All-April frozen CNN | [detector.py](../detector.py), [frozen_april.json](../frozen_april.json) | `artifacts/april/refit/mining/mined.pt` |

Weights are local research artifacts excluded from Git. Keep the [ranker metrics file](artifacts/ranker_metrics.json) with the fold pairs. The runner uses its digests to verify the CNN and joblib weights before loading them. Training and benchmark workflows are in [REPRODUCE.md](../REPRODUCE.md), and ranked-review experiments are in the [follow-up README](README.md).

## Software verification

The new-recording command reproduced all 7,787 proposals and acoustic scores on one complete held April recording with pair 1, then exported eight selections at the ten-per-hour budget. With pair 4 and context enabled, it reproduced 3,481 proposals and contextual scores on a second complete held recording and exported 25 selections. The frozen-CNN CPU path also completed a directory test with two WAVs sharing a basename in different subfolders, including an input with zero detections. These checks verify the scanner and file outputs.
