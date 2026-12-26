# Reproduce the multi-resolution study

Run from `improvements/dugong_reviews/20261226_multiresolution/`. The input studies are [contour identity](../20261213_contour_identity/REPRODUCE.md) and [the December 26 support study](../20261226_owner_audit/REPRODUCE.md) through Git revision `81fb480`. Code in this directory leaves the original detector, raw audio and historical decisions untouched.

## Offline analysis

The CPU replay uses Python 3.12.2, NumPy 2.3.5, SciPy 1.18.1, Numba 0.65.0 and NetworkX 3.5 in the tested environment. Use normal assertion-enabled Python. Keep this folder in its repository layout. No review ratings, model refits, GPU, original FLACs, network calls or human responses are required for the following checks.

```bash
python -B pipeline.py
python -B clean_replay.py
(cd baseline && python -B -m unittest -v test_baseline)
```

The first command rebuilds the derived files in place. Use `--verbose` for per-method output or `--skip-checks` for a quicker rebuild. The second builds a separate temporary copy with the code and acquisition inputs, links the two prior studies' results and compares the complete output tree by SHA-256. The baseline command checks the independently constructed attribution ledgers. See [baseline instructions](baseline/BASELINE.md) to regenerate those ledgers.

The immutable inputs include per-file scan arrays, per-file physical features, frozen local-score predictions, controlled and restricted acquisition results, and numeric intensity maps for the viewer. The replay includes the harmonic ablation. Byte identity was tested with this environment. Numerical library or compressor changes may alter bytes.

## What runs where

| Stage | Implementation and artifacts |
|---|---|
| Detection | [scan.py](scan.py) and [ridge.py](ridge.py) use two frozen networks. [links.py](links.py) keeps the same sparse ridge tops and applies the earlier dynamic program. File `results/scan/NNN.npz` corresponds to the zero-based position in [scan_index.json](results/scan_index.json). Each prefix gives real/null, view and detector. Each event has offsets, core, frames, frequency bins, log odds, cell slopes, accumulated score and order. [Raw counts and timings](results/time.tsv) |
| Clock conversion | [tracks.py](tracks.py) preserves every eligible observed frame. A time center is frame times hop plus the grid offset. The physical pitch is (bin + first bin) times 48,000 divided by window length. Original full lines and groups come first. `results/<pool>/lines.npz` contains flat clock, frequency and odds arrays, with half-open per-line offsets. `file_index` points into the 149 nonempty files. The earlier zero-frame file is still represented in each Raven archive. |
| Selection | [families.py](families.py) anchors alternatives on existing or stronger new lines. [physical.py](physical.py) uses one 32-feature record per newly accepted trajectory, with the old frozen six-model ensemble for each rotation. [select_rows.py](select_rows.py) constructs the masks before any use of edge data. Files `families.npz`, `masks.npz`, `promotion.npz` and `cuts.json` are aligned with the line arrays. A new activation uses the strongest new-line score. No votes or reference proximity enter it. |
| Feasibility | [pieces.py](pieces.py) enumerates measured fragments. [graph.py](graph.py) first introduces the reference boxes. [assign.py](assign.py) constructs attainable disjoint intervals within each family, combines families sharing references, and tracks jointly attainable class counts. [evaluate.py](evaluate.py) produces [all results](results/ceilings.tsv) and per-reference witnesses, with `-1` for infeasible assignments. Five historical fragments per ear extend past the final sample boundary by 128 samples. After clamping, all 602,510 original fragments reproduce exactly. |
| Sensitivity | [harmonic_audit.py](harmonic_audit.py) holds the selected families fixed and varies which lines can contribute. [diagnostics.py](diagnostics.py) builds individual witnesses, paired date resamples and strata. [controls.py](controls.py) transfers the real numerical cuts unchanged. [cost.py](cost.py) traces the fixed score order and the neighborhood restriction. [local_scan.py](local_scan.py) rechecks that restriction by actually running only selected tiles. |
| Fixed output | [concrete.py](concrete.py) retains the protected lead and uses the promoting line on a new activation. It matches the resulting single intervals at maximum cardinality, then maximum summed time IoU. The TSV files next to the [Raven archives](README.md#research-exports) hold the chosen alerts and all linked members. Join by family, or use the integer track to index the same pool's line archive. These are retrospective analysis products. |
| Controlled tests | [challenge.py](challenge.py) builds the sweeps and matched interventions. [assess_challenge.py](assess_challenge.py) checks ground truth only after the outputs are saved. [Grouped sweeps](results/sweeps.tsv), [individual sweeps](results/sweep_trials.tsv.gz), [grouped gaps](results/gaps.tsv), [individual gaps](results/gap_trials.tsv.gz). Trial rows include the two paired-view unions. They are not independent replicates. |
| Audit | [verify_inputs.py](verify_inputs.py) checks timing and source hashes, reconstructs transfer decisions, and uses general graph matching on six exported Raven archives. [certify.py](certify.py) independently verifies feasible counts by interval-conflict binary optimization. [test_science.py](test_science.py) also compares the main solver to exhaustive small examples. [Decision](results/decision.json) |

## Result keys

* `june_b2` is main and `april_b` is repeat. Both are applied to April. `old` is the initial archive. The other cases keep the earlier archive and add `short256`, `short512`, both (`short`), two long repeats (`long`), sign-scrambled additions (`null` or `null_long`), or displaced additions (`shift`). `old_shift` moves only the historical companions.
* `all` means all eligible candidate parents. `peak` and `R28` keep the original selected parents and their attached measurements. `S_cut` adds external families to the former using numerical thresholds. `S_size` uses the same calibration-based ordering to a pooled 3,450. `R28_size` protects R28 and uses the remaining slots for the new measurements. `confidence` replaces the physical score with core acoustic evidence. `cost` rows use the old order at exactly the comparison workload. The `local` suffix restricts attached evidence to existing clips. `neighborhood` includes other candidate families in those clips and charges them as rows.
* `joint` has time IoU ≥.30 and band IoU ≥.10. `strict` increases time IoU to .50. `observed` and `three` additionally require one or three physical in-band centers at .30. `half` requires at least half the marked duration in observed, in-band frame cells. `whole` permits only an entire measured line. Independent maxima can compete. Use `total_max`, `trill_if_793` and the full frontier to check simultaneous reachability. A value of −1 in the conditional count means the chirp floor itself was infeasible.
* The review threshold was applied before the experimental cost sweeps. The latter show reference-informed feasibility along a fixed order, without tuning a production score. A few trajectories change when the sparse linker lacks the context of the full scan. The [restricted run](results/restricted.json) measures the difference.

## Optional GPU acquisition

Only needed to regenerate the archival inputs. Requires access to the original recordings and the [previous study's cached models and intervention beds](../20261213_contour_identity/REPRODUCE.md). The tested machine has an RTX 4090, PyTorch 2.11.0 with CUDA 13.0, SoundFile 0.13.1, scikit-learn 1.9.1 and joblib 1.6.0. Set `DUGONG_AUDIO` to the directory containing both April deployments if the standard mounts are absent. The historical source loader recovers pinned code from Git. No new model training occurs.

```bash
source env.sh
python -B pilot.py
python -B scan.py
python -B physical.py
python -B tracks.py
python -B physical.py --merge
python -B families.py
python -B select_rows.py
python -B local_scan.py
python -B challenge.py
python -B assess_challenge.py --clocks
python -B listen.py --audio
python -B pipeline.py
```

The scanner, feature extractor, restricted scan and controlled scans validate existing checkpoints before skipping completed files. To regenerate from scratch, work in a separate checkout with the earlier upstream inputs and a fresh result directory. For the optional listening step, run the offline analysis first if the edge files are absent. The separate [feature replay record](results/feature_replay.json) documents equality of IDs, scan digests and feature arrays on all 149 files in two executions.

For a detached local run with systemd, `python -B launch.py NAME` starts the checkpointed scanner and `python -B launch.py OTHERNAME physical --follow` starts its independent per-file measurement worker. Supply distinct names. Outputs go to `artifacts/logs/`. The source contracts are pinned for reuse. The worker started after measuring the GPU requirement. Serial execution is fine. [runlog.py](runlog.py) appends failures to the repository's `docs/error.log`. The service also records abnormal exits it observes. A hard kill or power loss may prevent application logging. Check the individual file receipts before resuming.

## Offline viewer

Open [results/index.html](results/index.html). It is read-only. The intensity maps and observed line coordinates are embedded. To regenerate the local, ignored WAVs use `python -B listen.py --audio`. The primary clip spans exactly the marked interval. Wider context adds one second to each side at identical gain. Space starts target playback outside focused controls. No votes are requested or saved.

Run `node test_listen.cjs` with Playwright and a browser installed. The test reads DOM and audio state only. The local version was run with

```bash
env NODE_PATH="$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules" \
    CHROMIUM_PATH="$HOME/.cache/ms-playwright/chromium_headless_shell-1254/chrome-headless-shell-linux64/chrome-headless-shell" \
    node test_listen.cjs
```
