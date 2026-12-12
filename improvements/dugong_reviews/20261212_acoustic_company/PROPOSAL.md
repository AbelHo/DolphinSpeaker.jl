Committed as **`5643d74`** on `dev2`. All 100 files passed verification, including the code, experimental results, detection tables and audio examples.

[Research report](improvements/dugong_reviews/20261212_acoustic_company/README.md) · [Scientific learnings](improvements/dugong_reviews/20261212_acoustic_company/learnings.md)

# My strongest proposal now

I would build a **physics-based acoustic discovery system with learned source identification**, using the signal-machine detector as its foundation.

My confidence in this direction is substantially higher than it was for paired-source learning.

## 1. The architecture

```mermaid
flowchart TD
    A[Continuous hydrophone audio] --> B[Physical oscillator detector]
    B --> C[Frequency trajectories]
    C --> D[Contour demodulation]
    D --> E[Event segmentation]
    E --> F[Acoustic fingerprint]
    F --> G[Unsupervised sound families]
    G --> H[Source identification]
    H --> I[Encounter inference]
    I --> J[Classified acoustic events]
    A --> K[Independent weak-call detector]
    K --> I
```

### Stage A — Detect physical sound sources

Use the signal-machine agent's synthetic-trained detector.

A tonal animal vocalization can be approximated by a moving oscillator:

\[
x(t)=\sum_{k=1}^{K}a_k(t)
\cos\left(k\phi(t)+\theta_k\right)+n(t)
\]

The instantaneous fundamental frequency is:

\[
f(t)=\frac{1}{2\pi}\frac{d\phi(t)}{dt}
\]

The detector learns to identify these structures using unlimited synthetic examples mixed into real underwater backgrounds.

This is already exceptionally promising. The signal-machine agent's latest independent experiments also report **87% detection of annotated humpback dolphin whistles using the same weights**, with half-speed playback and no retraining.

### Stage B — Follow the sound and reconstruct events

Use the contour demodulation and segmentation method I just implemented.

Once we know the approximate trajectory, transform it into a stationary signal:

\[
z(t)=\operatorname{LPF}\left[x(t)e^{-i\phi(t)}\right]
\]

This exposes the amplitude envelope, interruptions, phase stability and modulation of the source.

We can then separate successive vocal gestures using physically meaningful changes along that trajectory.

This has already demonstrated measurable improvements on natural recordings.

### Stage C — Learn the acoustic fingerprint of each source

**This is where I would invest the next major research effort.**

For every detected event, extract:

- Frequency trajectory, velocity and curvature.
- Amplitude envelope and modulation.
- Harmonic relationships and phase consistency.
- Onset, attack, decay and interruption patterns.
- Calling rhythm and relationships with nearby events.

Train a small encoder to recognize the same underlying sound under different noise levels, propagation conditions, gain and interference.

The supervision comes automatically from alternative renderings of the same estimated physical trajectory.

The key experiment is whether this representation can distinguish genuinely different sources that produce superficially similar tonal shapes.

### Stage D — Discover sound families automatically

Cluster the learned fingerprints, allowing an unknown category.

Ideally, the system discovers recurring acoustic families corresponding to dugong chirps, trills, dolphin whistles, machinery, speech, fish sounds and other tonal sources.

Existing Raven annotations provide initial names for clusters.

For genuinely unknown families, we could eventually present you with a handful of representative examples per high-impact cluster. One judgment could inform hundreds of detections.

My initial clustering experiment was relatively weak, so this remains a research hypothesis.

### Stage E — Infer encounters probabilistically

Allow neighboring calls to provide evidence about the active source.

A faint event surrounded by several acoustically compatible calls should receive a different probability from an isolated ambiguous event.

I would explicitly model competing explanations, including repetitive machinery and other vocalizing animals, while retaining an independent route for isolated calls.

## 2. Why I think this direction is worth pursuing

The measured progression is substantial.

| Method | Matches at 50 reviews/h |
|---|---:|
| Archived acoustic extent | 702 |
| Previous two-neighbor method | 802 |
| Synthetic-trained signal machine | 923 |
| Signal machine with my segmentation | 1,005 |
| Hybrid with independent trill recovery | **1,016** |

At the transferred high-recall operating point, the hybrid recovered **94.2% of chirps and 93.3% of trills**.

The remaining problem is predominantly source identification and specificity.

There is also increasing evidence that the existing annotations are incomplete. The signal-machine agent's recent blind visual inspection identified numerous plausible unannotated calls. That makes indiscriminate negative mining particularly dangerous.

## 3. What I would implement next

In order of priority:

| Experiment | New human annotation | Purpose |
|---|---:|---|
| Physical fingerprint encoder | None | Learn source-specific invariances |
| Contrastive synthetic confusers | None | Separate biological calls from similar interference |
| Automatic acoustic family discovery | None | Identify recurring sources and nuisance families |
| Probabilistic encounter inference | None | Recover weak calls and reject incompatible sequences |
| Targeted cluster adjudication | Optional, approximately 20–40 judgments initially | Resolve the most consequential ambiguities |

I would assess these against the newly established hybrid baseline, including independent controls for whether the learned representation genuinely contributes beyond duration, pitch and calling density.

## 4. My honest assessment

I think we have made a genuine breakthrough in **detecting vocalizations**.

I am less certain about achieving fully autonomous species identification with the existing mono recordings. Our transferred result still contains 6,021 unmatched alerts, corresponding to 14.4% Raven-relative precision. Correct subtype recognition also remains weaker for trills.

Nevertheless, the physics-based approach has demonstrated enough improvement to justify further investment.

**My recommendation is to implement the physical fingerprint encoder and automatic sound-family discovery next**, retaining the current hybrid detector as the frozen baseline. This offers the strongest opportunity to address the remaining precision problem while creating something reusable across many acoustic species and environments.