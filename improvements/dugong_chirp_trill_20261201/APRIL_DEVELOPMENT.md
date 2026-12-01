# Joint April chirp and trill development

Both April folders contributed 150 files, 123.31889 analyzed hours, 834 chirps, and 240 trills. All continuous audio was scored on held dates, including files with no Raven selections. The four held sets paired April 8+15, 9+14, 10+13 and 11+12. Training, augmentation and hard-negative mining used the remaining dates of each fit.

Verified zero-frame inventory entries `D1_120426/20260415_120000.flac`.

## Matched held-date results

| Model or split | Chirps | Trills | TP / unmatched / FN | Precision | Unmatched/h |
|---|---:|---:|---:|---:|---:|
| baseline/base before suppression | 810/834 | 236/240 | 1046 / 3562605 / 28 | 0.03% | 28889.37 |
| baseline/base after suppression | 808/834 | 236/240 | 1044 / 2363951 / 30 | 0.04% | 19169.42 |
| baseline/base selected IoU 0.30 | 751/834 | 224/240 | 975 / 657623 / 99 | 0.15% | 5332.70 |
| baseline/base selected IoU 0.50 | 709/834 | 201/240 | 910 / 657688 / 164 | 0.14% | 5333.23 |
| baseline/mined before suppression | 818/834 | 235/240 | 1053 / 2982956 / 21 | 0.04% | 24188.96 |
| baseline/mined after suppression | 816/834 | 234/240 | 1050 / 2037483 / 24 | 0.05% | 16522.07 |
| baseline/mined selected IoU 0.30 | 751/834 | 224/240 | 975 / 316989 / 99 | 0.31% | 2570.48 |
| baseline/mined selected IoU 0.50 | 708/834 | 190/240 | 898 / 317066 / 176 | 0.28% | 2571.11 |
| mining/base before suppression | 810/834 | 236/240 | 1046 / 3562605 / 28 | 0.03% | 28889.37 |
| mining/base after suppression | 808/834 | 236/240 | 1044 / 2363951 / 30 | 0.04% | 19169.42 |
| mining/base selected IoU 0.30 | 751/834 | 224/240 | 975 / 657623 / 99 | 0.15% | 5332.70 |
| mining/base selected IoU 0.50 | 709/834 | 201/240 | 910 / 657688 / 164 | 0.14% | 5333.23 |
| mining/mined before suppression | 814/834 | 235/240 | 1049 / 2683308 / 25 | 0.04% | 21759.10 |
| mining/mined after suppression | 812/834 | 233/240 | 1045 / 1835397 / 29 | 0.06% | 14883.34 |
| mining/mined selected IoU 0.30 | 751/834 | 223/240 | 974 / 313801 / 100 | 0.31% | 2544.63 |
| mining/mined selected IoU 0.50 | 710/834 | 195/240 | 905 / 313870 / 169 | 0.29% | 2545.19 |

## Evidence-driven revision

The baseline mined model's permissive unsuppressed recall was 98.08% for chirps and 97.92% for trills. Suppression changed matches by −2 chirps and −1 trills.
The `mining` revision used the same four held-date inventories and matched seeds.
Miss-stage counts for the baseline mined fit were `{'below threshold': 75, 'no proposal': 19, 'misplaced boundaries or competing match': 2, 'duplicate suppression': 3}`.

## Folder, faint-call, and held-date breakdown

| Model or split | Chirps | Trills | TP / unmatched / FN | Precision | Unmatched/h |
|---|---:|---:|---:|---:|---:|
| baseline/base D1_080426 | 339/391 | 121/135 | 460 / 315481 / 66 | 0.15% | 5194.22 |
| baseline/base D1_120426 | 412/443 | 103/105 | 515 / 342142 / 33 | 0.15% | 5467.10 |
| baseline/base fold 1 | 161/167 | 19/19 | 180 / 114851 / 6 | 0.16% | 5324.50 |
| baseline/base fold 2 | 120/149 | 64/74 | 184 / 146915 / 39 | 0.13% | 3672.88 |
| baseline/base fold 3 | 183/192 | 41/42 | 224 / 318187 / 10 | 0.07% | 7954.68 |
| baseline/base fold 4 | 287/326 | 100/105 | 387 / 77670 / 44 | 0.50% | 3571.26 |
| baseline/mined D1_080426 | 336/391 | 121/135 | 457 / 141504 / 69 | 0.32% | 2329.78 |
| baseline/mined D1_120426 | 415/443 | 103/105 | 518 / 175485 / 30 | 0.29% | 2804.08 |
| baseline/mined fold 1 | 164/167 | 19/19 | 183 / 78193 / 3 | 0.23% | 3625.03 |
| baseline/mined fold 2 | 122/149 | 62/74 | 184 / 63948 / 39 | 0.29% | 1598.70 |
| baseline/mined fold 3 | 182/192 | 41/42 | 223 / 116450 / 11 | 0.19% | 2911.25 |
| baseline/mined fold 4 | 283/326 | 102/105 | 385 / 58398 / 46 | 0.65% | 2685.14 |
| mining/base D1_080426 | 339/391 | 121/135 | 460 / 315481 / 66 | 0.15% | 5194.22 |
| mining/base D1_120426 | 412/443 | 103/105 | 515 / 342142 / 33 | 0.15% | 5467.10 |
| mining/base fold 1 | 161/167 | 19/19 | 180 / 114851 / 6 | 0.16% | 5324.50 |
| mining/base fold 2 | 120/149 | 64/74 | 184 / 146915 / 39 | 0.13% | 3672.88 |
| mining/base fold 3 | 183/192 | 41/42 | 224 / 318187 / 10 | 0.07% | 7954.68 |
| mining/base fold 4 | 287/326 | 100/105 | 387 / 77670 / 44 | 0.50% | 3571.26 |
| mining/mined D1_080426 | 337/391 | 120/135 | 457 / 140108 / 69 | 0.33% | 2306.80 |
| mining/mined D1_120426 | 414/443 | 103/105 | 517 / 173693 / 31 | 0.30% | 2775.45 |
| mining/mined fold 1 | 164/167 | 19/19 | 183 / 83480 / 3 | 0.22% | 3870.14 |
| mining/mined fold 2 | 121/149 | 61/74 | 182 / 61504 / 41 | 0.30% | 1537.60 |
| mining/mined fold 3 | 182/192 | 41/42 | 223 / 114764 / 11 | 0.19% | 2869.10 |
| mining/mined fold 4 | 284/326 | 102/105 | 386 / 54053 / 45 | 0.71% | 2485.35 |

| Model and folder | Faint chirps | Faint trills | All faint |
|---|---:|---:|---:|
| baseline/base both | 53/78 | 24/28 | 77/106 |
| baseline/base D1_080426 | 19/37 | 17/21 | 36/58 |
| baseline/base D1_120426 | 34/41 | 7/7 | 41/48 |
| baseline/mined both | 54/78 | 23/28 | 77/106 |
| baseline/mined D1_080426 | 19/37 | 16/21 | 35/58 |
| baseline/mined D1_120426 | 35/41 | 7/7 | 42/48 |
| mining/base both | 53/78 | 24/28 | 77/106 |
| mining/base D1_080426 | 19/37 | 17/21 | 36/58 |
| mining/base D1_120426 | 34/41 | 7/7 | 41/48 |
| mining/mined both | 53/78 | 24/28 | 77/106 |
| mining/mined D1_080426 | 18/37 | 17/21 | 35/58 |
| mining/mined D1_120426 | 35/41 | 7/7 | 42/48 |

## Frozen detector

The choice was **mining/mined** at **0.10669060**. Its held-date result **missed** the strict three-part gate. A fresh fit on all April recordings supplied the June weights. The same cutoff applies to both subtypes.

[Freeze manifest](frozen_april.json) records sources, recipe, preprocessing, decoder and exact checkpoint digest.

- Weights `artifacts/april/refit/mining/mined.pt` with SHA-256 `d18ca1c1a774b3e97ca6b8cc41ebab0e3ed70aed2514c3eeb6e936d94ef25e52`.
- [Audio coverage and Raven dispositions](artifacts/april/coverage.json).
- Held batteries, model digests, scope and results are under `artifacts/april/` in per-recipe folders.
- Execute `python run_job.py runs/april.log python -u experiment.py april`.
