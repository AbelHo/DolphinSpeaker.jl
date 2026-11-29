# Recorder–camera clock drift study

## Quickstart

Run the complete study twice, first using only same-folder pairs and then allowing the `GoPro/` plus sibling `Recorder/` layout. Both commands inventory the source, fit dense anchors, calculate statistics, generate plots, and build Markdown and standalone HTML reports. They write outputs only to the requested `/tmp` directories:

```sh
.venv/bin/python -I tools/sync_drift_pipeline.py run --out /tmp/sync_drift_rerun/same_folder --julia-executable "${JULIA_BIN:-julia}"
.venv/bin/python -I tools/sync_drift_pipeline.py run --out /tmp/sync_drift_rerun/with_sibling --allow-sibling-pairs --julia-executable "${JULIA_BIN:-julia}"
```

`JULIA_BIN` is optional. The source is selected in order from `--source`, `SYNC_DRIFT_SOURCE`, or the source recorded in the original study's `manifest.json`. For a different dataset, pass `--source /path/to/recordings`. Settings such as `--spacing-s 30`, `--window-s 6`, `--band-high-hz 8000`, and `--recorder-channel 1` can be supplied to either command.

Regenerate every applicable chart and the embedded reports from saved CSVs without re-reading the media:

```sh
.venv/bin/python -I tools/sync_drift_pipeline.py --report-only --output-dir /tmp/sync_drift_rerun/with_sibling
```

To recreate the three-way comparison after both reruns finish:

```sh
.venv/bin/python -I tools/sync_drift_compare.py calibration_runs/sync_drift_study /tmp/sync_drift_rerun/same_folder /tmp/sync_drift_rerun/with_sibling --out /tmp/sync_drift_rerun
```

## Pairing rules and ambiguity

Same-folder pairing is always preferred and remains the default. With `--allow-sibling-pairs` (or the Python setting `allow_sibling_pairs=True`), a video folder named `GoPro` may use a direct sibling folder named `Recorder` when there is no same-folder take. Folder names are compared without case; eligible recorder files are original uppercase Zoom takes matching `YYMMDD_TTT.WAV` or `YYMMDD_TTT_NNNN.WAV`. Split files in the same take are concatenated in suffix order, not by BEXT time. A same-folder take prevents sibling fallback, even if its waveform match later fails.

Each inventory, job, per-recording summary, and anchor row records `pairing_rule` as `same_folder` or `sibling` when paired. Missing pairs use `none`; multiple sibling Recorder folders with eligible files are labeled `ambiguous_sibling_folders` and refused. All candidate takes in the chosen folder are attempted separately. If more than one candidate produces a valid dense fit, the recording is labeled `ambiguous_multiple_takes`, all candidate anchors are retained, and no take is selected for the statistical conclusions. An automatically found sibling is only a candidate; waveform matching must still succeed. `candidate_recorder_takes`, candidate statuses, and recorder paths are retained for inspection.


`run_sync_drift_study(folder)` inventories original GoPro chapters, pairs co-located Zoom takes, obtains waveform anchors, and optionally performs the statistical analysis and makes plots. It reads the source media without modifying it. The default output is a deterministic folder-specific subdirectory of `calibration_runs/sync_drift_study/reproducible/`. Append-only failure reporting goes to `error.log` in the selected output directory.

From the repository root, with the project dependencies installed:

```python
import sys
sys.path.insert(0, "tools")
from sync_drift_pipeline import run_sync_drift_study

result = run_sync_drift_study("/path/to/recordings")
print(result["report"])
```

Or use the CLI:

```sh
.venv/bin/python -I tools/sync_drift_pipeline.py /path/to/recordings --output-dir /path/to/study-output
```

Output may be outside the source tree or inside its `results/` subdirectory, but cannot be written alongside source recordings. The path must be writable. Julia must be available as `julia`; `--julia-executable`, `--ffmpeg` and `--ffprobe` select other executables when needed. The code does not install dependencies.

For a header-only scan, pass `inventory_only=True` to the function or `--inventory-only` on the CLI; this does not decode audio. Use `recording_ids=["GH2051"]` or repeat `--recording GH2051` to select recordings. The selection acts on camera recording IDs or exact candidate job IDs. The inventory still covers the entire folder and identifies unprocessed recordings.

Optional waveform settings are passed as a dictionary. Defaults are six-second windows, 25-second spacing, 200–10,000 Hz dense matching, score 0.08, ambiguity ratio 1.15, 15 ms affine residual limit, and recorder channel 1:

```python
result = run_sync_drift_study(
    "/path/to/recordings",
    output_dir="/path/to/study-output",
    settings={"spacing_s": 30, "window_s": 6, "dense_band_high_hz": 8000},
    analyses=["curvature", "prediction"],
    plots=False,
)
```

The equivalent CLI options include `--spacing-s`, `--window-s`, `--band-high-hz`, `--min-score`, `--min-ambiguity`, `--residual-limit-s`, `--recorder-channel`, and repeatable `--analysis curvature`, `--analysis prediction`, `--analysis boundaries` or `--analysis temperature`. If no `--analysis` is supplied, all four run. Linear fit and autocorrelation summaries are always computed when sufficient anchors exist. `--no-plots`, `--no-report`, `--no-analysis`, and `--no-sync` suppress the named stages. `--no-sync` permits analysis of existing per-take checkpoints. Optional band and window sensitivity is enabled with `sensitivity_ids=["GH2051"]` or repeatable `--sensitivity GH2051`; `--sensitivity all` processes all available candidate checkpoints. It is disabled by default and requires the waveform stage to have produced usable anchors.

Each candidate take has a JSON checkpoint; independent takes are tried separately and multiple valid candidates are treated as ambiguous. `inventory.csv` describes the scan, `anchors.csv` contains coarse, production and dense measurements including rejected anchors, `recordings.csv` has one row per video recording, `recording_summaries/` has one JSON per recording, and `failures.csv` enumerates missing and failed cases. Plots and `report.md` summarize completed analyses, with figures embedded in the Markdown at the relevant findings. If Pandoc is available, the pipeline also produces a standalone `report.html` with the figures embedded as data, so the HTML can be opened without separate image files. Check per-recording JSON for the attempted but unselected takes and detailed production diagnostics. A recording with missing/corrupt chapters or no audio will remain a failure, not a clock measurement.

`manifest.json` records the source folder, settings and hashes of measurement source and dependency files. `input_snapshot.json` records source paths, sizes and modification times; this detects ordinary changes but is **not** a cryptographic integrity check on the media bytes. The study records file path, size, modification time, and media metadata by default. If stronger byte-level identity is needed, `hash_media=True` or `--hash-media` reads all media bytes and records SHA-256 hashes, checkpointing after each file; `verify_media=True` or `--verify-media` rereads and verifies previously recorded hashes. An inventory-only run is header-only by default. `runtime_versions.json` records available software versions and `code_snapshot.zip` contains the relevant source and dependency declarations. A resume refuses changed inputs or incompatible measurement settings/code. To intentionally change those, use a new output directory. For a historical replay after workspace sources have changed, extract the saved `code_snapshot.zip` to a separate directory and set up its recorded dependencies. Analysis settings may be changed on resume; do not confuse older plot files remaining in an existing directory with the newly selected analyses.

To regenerate every applicable chart and both report formats from saved result CSVs, without re-reading the media or rerunning synchronization, use:

```python
from sync_drift_pipeline import generate_sync_drift_report

generate_sync_drift_report("/path/to/study-output", report_path="/path/to/report.md")
```

Or run `.venv/bin/python -I tools/sync_drift_pipeline.py --report-only --output-dir /path/to/study-output --report-path /path/to/report.md`. The resulting HTML uses the same stem and embeds the figures. The anchor figures plot dense and production matches alongside the fitted line for each usable recording; their offsets are subtracted so the drift is visible. The residual charts magnify departures from those fits. Report-only regeneration preserves the historical measurement code in the study snapshot even if the current workspace has changed.

The optional temperature analysis extracts up to 20 distinct GPMF `TMPC` values from the first five seconds per first chapter and reports their median as a device-temperature proxy. The source sensor identity is not established; it is neither a validated ambient measurement nor a time-weighted mean.

The scientific conclusions are conditional on successful waveform matches. The 15 ms inlier filter, ±0.3 s fine search, finite anchor windows, chapter-timeline definition, propagation and waveform changes can hide or mimic some clock behavior. The quadratic F tests have independent-error assumptions; the additional block-wild bootstrap and HAC intervals require their own dependence assumptions. First-half prediction measures extrapolation only on observed accepted windows, while evenly spaced sparse-anchor tests interpolate within the observed span. None proves a universal drift bound or guarantees errors in unobserved gaps. Full output limitations and study-specific results are in the generated report.
