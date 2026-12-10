# What a negative example does in the released DRASDIC interface

The public `load_support_long()` creates one prompt at each start of positive activity. Adding display 05 with its explicit `NEG` row to an existing display 01 trill prompt created **zero new prompts**. The 500 raw logits for a separate 10-model-second display 08 query were byte-identical before and after, in both the native and half-speed probes. The duration heuristic still reads the shortest interval of *all* supplied annotations. Adding the NEG row reduced its stored minimum from 1.168 to 0.068 model seconds at native speed, and from 2.335 to 0.136 at half speed. In a separate synthetic decoder-only test, the identical six-frame active interval was discarded before that call and retained after it at both speeds. This is a genuine output change without a change in acoustic classification. The correction protocol holds the physical call-duration rule fixed.

I ran the authors' inference methods locally with the release weights on CPU. Revision `2c5a4ae51db093142f2c9b9852e9f1cb98c87c8a` and checkpoint SHA-256 `446140a40ad1893b4bc6da1f0a37b65a0418299717b3f8a195d3a53e7885f91e` were verified. Across the 150 CPU parameter tensors, 149 exactly matched the saved values. The release omits the auxiliary `feat_encoder.type_enc` parameter constructed on CPU. The released configuration uses audio only. A hook that raises on execution of that auxiliary branch remained untriggered through every probe. This difference does not affect these audio paths.

## A separate one-example water query

I marked the owner-verified interval of display 05 as the *positive example of water* for a second binary query. This uses DRASDIC to detect resemblance to that event. It makes no claim that water was a learned negative class in the call predictor. Each probe read one 30-model-second prompt and an independent 10-model-second query directly from the original FLAC. I compared this with the same prompt audio and marked interval after phase randomization of only that event. The neutral comparison preserves its Fourier magnitude and duration. The benchmark used the official support interface, sliding query, FP32 CPU execution, torchaudio anti-alias resampling and DC elimination. Each value below is the mean sigmoid score over output-frame centers inside the owner's event interval. These are model scores without field probability calibration.

| Held owner display | Observation | Native water cue / phase control | Half-speed water cue / phase control |
|---|---|---|---|
| 02 | Other recording, verified water | .0021 / .0040 | .0285 / .0326 |
| 07 | Chirp | .0313 / .0016 | .0245 / .0364 |
| 08 | Trill | .0061 / .0089 | .0161 / .0221 |
| 09 | Diffuse noise | .0075 / .0069 | .0107 / .0250 |
| 12 | Chirp | .0067 / .0058 | .0285 / .0550 |

One real water cue scored the other water example lower than its phase control at both speeds. At native speed it also scored all three marked true calls higher than the other water sample. This pair gives no positive evidence of water-specific transfer. The true and phase-control logits and the bounded call-score adjustment are preserved in [the probe receipt](negative_api_receipt.json). This short single-exemplar check uses a distinct crop alignment and torchaudio resampling; it is not a substitute for all-hours performance or a test of the multi-positive base. No threshold or prompt was chosen on these observations.

## Reproduce

Build the pinned local environment and acquire the released weights as in the main experiment. From this subdirectory:

```bash
python make_panel.py
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 ../.venv/bin/python probe_negative.py --output /tmp/dugong-drasdic-negative-check.json
```

[Fixed decision and scoring rules](CORRECTIONS.md) · [Panel and query exposure](correction_panel.json) · [Released interface](https://github.com/earthspecies/drasdic_api/blob/2c5a4ae51db093142f2c9b9852e9f1cb98c87c8a/drasdic/inference/interface.py)
