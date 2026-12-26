# Can phase separate the lower-ranked alerts?

The review shows a large drop in clarity on predicted trills beyond rank 1,233. A strong moving tone should make a testable prediction about its waveform. The old [gap experiment](../20261213_contour_identity/DIAGNOSTICS.md) found extreme sensitivity to a small pitch offset carried across a long gap. A local statistic can cancel an offset.

Let z(t) be the unit phasor of the waveform after demodulation along its detected pitch. Use the real part of

```
z(t - h) z(t + h) conjugate(z(t))²
```

A constant phase and a linear phase ramp both cancel. With 48 kHz sample rate, 256-sample hop and h = 4 hops, the three 1,024-sample analysis windows have disjoint support. The average over centers reuses samples. Adjacent terms are dependent. Noise in the estimated trajectory can spoil cancellation. The trajectory itself was selected using the recording, so this is a diagnostic of coherence on that path, never an independent detection test. Local agreement cannot resolve continuity across a long fade.

## Diagnostic before looking at these scores

1. Use only the probability sample from the extra R28 rows on each detector, keeping the dedicated short list separate. Count the weights for every draw as before. Compare the rank ordering of clear vs everything else and, as a sensitivity check, clear vs no call. Report the predicted-trill subset and the full extra list. Repeat excluding rows close to an existing annotation. Do not use the outcome to fit a score or adjust any list.
2. Compare the original score, mean and peak power, replication and relative power against nearby side bands. Compare lag-one phase concentration, the triplet statistic alone and a power-weighted version. For the latter take the geometric mean of the three noise-normalized central-bin powers, cap each at 100 (20 dB), and average its product with the phase statistic. Include the identical power factor alone. Compare against independent random phases with the amplitudes unchanged. Score short records without a triplet neutrally. Keep a two-window-lag sensitivity check.
3. Use the original inverse-probability weights for the descriptive paired ordering fractions (AUC). Use recording-block variation for the added value of phase over its exact amplitude control. Inspect whether the effect survives restricting to weaker, unmarked material. Signed paired changes compare the same sampled cases. These are small, reused samples. No held precision or binary species claims.
4. A serious phase trial requires a consistent advantage over the corresponding amplitude control in both pools, including predicted trills. Otherwise prefer the simpler acoustic explanation. No new training or image reading is needed.
