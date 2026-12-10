# Full-file DRASDIC qualification pilot

The [official release](https://github.com/earthspecies/drasdic_api/tree/2c5a4ae51db093142f2c9b9852e9f1cb98c87c8a) loaded on CPU and GPU. Strict tensor loading verified the 116,146,941 parameters of the released model. The original FLAC `D1_080426/20260411_020000.flac` supplied a full 3,000 seconds of April query. Each speed used the same five chirp and five trill shots from other recordings in the rotation's fitting groups B and C. Both streams were scored over the whole file at both speeds.

| Model seconds per source second | Source frame grid | Query windows | DSP | Inference | Peak allocated GPU memory |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 20 ms | 599 | 2.10 s | 40.79 s | 2,138 MiB |
| 2 | 10 ms | 1,199 | 2.28 s | 81.85 s | 2,182 MiB |

FP32 shared-query inference agreed with the release API on the first and last 20 model seconds under each transform. Maximum absolute difference across both speed comparisons and both streams was below `3e-6` logits. BF16 passed all prescribed parity limits with worst p99 absolute deviations of `0.0246` logits and `0.00210` probabilities. A first full-file FP16 pass produced nonfinite logits despite passing its opening excerpt. That run was discarded. Both BF16 full arrays passed finiteness and exact source-frame checks.

The measured two-speed projection was 10.44 GPU hours for both the calibration and held matrix over all 150 April entries. The screen-only condition did not apply. The full-duration score archives remain local, with hashes in the tracked pilot receipt.
