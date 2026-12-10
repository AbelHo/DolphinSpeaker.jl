# DRASDIC experiment learnings

- The released model scores binary time activity under an acoustic support prompt. Different support banks can provide originating subtype labels, while a model output carries no measured frequency limits.
- Reusing release query embeddings across support prompts preserves the frozen computation to FP32 precision within the tested excerpts. BF16 completed both full pilot scans while FP16 produced nonfinite logits beyond its opening parity excerpt. Validate accelerator precision across complete recordings, especially when strong transients or near-silent spans occur.
- The release silently drops the final incomplete query window and may mishandle positive runs at the first or last frame. Aligned right padding and clipping to original source duration preserve that exposure. Retain original-rate sample coordinates through time stretching.
- An explicit NEG-only support row can leave the released frame scores unchanged while changing the support-duration filter. Keep that filter fixed when estimating the effect of local feedback. [Independent release API check](lead/API_CHECK.md)
