# Reproduce the December 26 analysis

Run commands from this folder. The default path uses files in Git. It does not require the original Downloads directory, user browser state, GPU, sound playback, new labels or network access. The earlier [contour study](../20261213_contour_identity/REPRODUCE.md) supplies the detector outputs and protocols. The scientific starting point is `550298d`. The checkout had the later viewer changes through `b72e426`.

## Offline rebuild and checks

Tested with Python 3.12.2, NumPy 2.3.5, SciPy 1.18.1 and NetworkX 3.5. Use a normal interpreter with assertions enabled. The runner pins native thread counts to one per process. It writes only in this experiment's results directory and uses temporary directories for isolation tests. The optional raw-audio path also writes a local PCM cache.

```bash
python -B run.py
python -B clean_replay.py
```

The first command rebuilds the analysis and dashboard, runs nine regression tests and several independent checks. Add `--verbose` for per-method output. The second command repeats the build in a fresh temporary tree, seeds it with the archived inputs listed in [clean_replay.py](clean_replay.py), and compares every resulting file by SHA-256 with the local result. It symlinks the older study's results read-only by convention. Small floating-point or serialization changes on other library versions can produce different file hashes.

* [verify.py](verify.py) independently parses the original frame and reader text files, uses exact fractional stratum weights, recomputes the score-plus-peak cut with sorted scalar comparisons, rebuilds trajectory overlap and traversal from raw track arrays, and uses a general-graph matching algorithm. [Receipt](results/verification.json) covers 48 original rating proportions, 19,190 held decisions, 71 list estimates and 355 reference hit vectors.
* [verify_intervals.py](verify_intervals.py) rematches 640 pairs of chirp/trill counts across the interval tests and recounts 312 intervention totals from 20,800 rows. [Receipt](results/verify_intervals.json)
* [verify_support.py](verify_support.py) checks the 42 fragment optimization cases independently using binary interval-to-mark assignments and simultaneous overlap constraints, instead of first enumerating feasible reference sets. It also recomputes the masked waveform orderings and AUCs by pairwise comparisons. [Receipt](results/verify_support.json)
* [verify_without_review.py](verify_without_review.py) runs queue generation and the two interval generators without the review, audit keys, evaluation tables or reference files. It denies reads of the archived track label array. Twenty-four products are byte-identical. This checks inference dependencies. It does not make the historical naming fits unsupervised or eliminate the influence of exploratory research choices. [Receipt](results/without_review.json)

The stand-alone [comparison](results/index.html) works as a local file. Its panel links open the earlier comparison viewer. The earlier viewer's local WAVs are optional and remain ignored. The dashboard test opens a fresh headless browser, checks filters and links, and asserts that the dashboard loaded no external assets. With Playwright installed, run `node test_dashboard.cjs`. The local runtime used here was

```bash
env NODE_PATH="$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules" \
    CHROMIUM_PATH="$HOME/.cache/ms-playwright/chromium_headless_shell-1254/chrome-headless-shell-linux64/chrome-headless-shell" \
    node test_dashboard.cjs
```

## Raw waveform and intervention replay

```bash
python -B run.py --replay-pairs --waveforms raw
python -B run.py --waveforms cache
```

The first command additionally uses the earlier study's ignored `artifacts/injections` and the original 48 kHz recordings. Set `DUGONG_AUDIO` to the directory containing `D1_080426` and `D1_120426` if it is not mounted at an existing signal-machine location. It uses the same Python environment as the earlier experiment including SoundFile 0.13.1, PyTorch 2.11.0 and scikit-learn 1.9.1. The intervention script reads cached scans and regenerates the mixtures on CPU. It checks 9,600 original grown-detector outcomes before comparison. The optional path with `cache` uses this folder's ignored centered PCM cache plus the committed remote spectra. Neither path trains a model or revisits June.

`prepare_mask.py` reads real PCM from 98 recordings and assembles the synthetic pairs and their matched beds. It preserves the 2,085 centered inputs locally in `artifacts/masked_input.npz`. `background.py` measures remote noise power. `masked.py` and `masked.py --corrected` record both sets of complete block scores. Each has a companion hash receipt and 882 checks that replacing hidden samples cannot change its predictor. The default offline rebuild starts from the two saved block score files and reruns the statistical checks.

## File map

* [inputs/owner-20261218.json](inputs/owner-20261218.json) is the exact completed export. Its hash and sheet digest are pinned in [shared.py](shared.py). [review.py](review.py) validates all 41 JPEG hashes without rendering them. It rejects wrong, duplicate, missing or malformed IDs. [panels.tsv](results/panels.tsv) preserves the original 0-based panel numbers. No edit to the earlier reader or viewer files is required.
* [screen.py](screen.py), [transfer.py](transfer.py) and [fuse.py](fuse.py) select alerts. [evaluate.py](evaluate.py), [check_transfer.py](check_transfer.py), [check_fusion.py](check_fusion.py), [estimates.py](estimates.py) and [sensitivity.py](sensitivity.py) evaluate the frozen outputs. Masks in each front end's NPZ use the exact UID order in the prior `results/rank/<pool>/predictions.npz`. The fusion order concatenates main then repeat. A file's `held_group` identifies the fit and calibration rotation.
* The broad decision tables include numeric score, peak dB, threshold decisions and original rank for every R28 candidate. The score-plus-peak tables preserve full precision subject to end-of-recording clipping. [Main](results/june_b2/broad_decisions.tsv) · [Repeat](results/april_b/broad_decisions.tsv). These are analysis exports, not models trained for a new field deployment.
* [capacity.py](capacity.py) computes upper bounds and lists through-only witnesses. [highlights.py](highlights.py), [visibility.py](visibility.py) and [check_highlights.py](check_highlights.py) measure the fixed-parent interval tests. In the highlights and visibility tables the three reduced masks are **pooled**. The later [nine-policy oracle](oracle.py) and [multi-duration bound](support.py) use **transferred** masks. [companions.py](companions.py) lists the secondary line observations and matched controls. A `score_peak` value of 1 in either companion table identifies a retained parent.
* [coherence.py](coherence.py) calculates the phase and amplitude controls directly from archived complex projections. [analyze_masked.py](analyze_masked.py) evaluates the masked scores. Raw and corrected results remain separate. [dashboard.py](dashboard.py) embeds the aggregate data and text table in the offline viewer.

All population estimates require the original draws. A selected TSV, list of conflicts or hand-picked examples is not a fresh precision sample.
