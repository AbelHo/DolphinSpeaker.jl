# Run the contour verifier experiment

For the completed owner-review comparison, see the [paired results](REVIEW_COMPARISON_20261209.md)
and [recount commands](HANDOFF.md#recount-the-completed-run).

Run from the repository root. The primary experiment uses all 150 inventory
entries in the two April folders. The historical CNN, April follow-up and June
evidence remain in their original directories. Generated recordings, proposals,
weights, scores and review returns stay in ignored local directories.

```bash
run=improvements/dugong_contour_verifier_20261203
job=improvements/dugong_chirp_trill_20261201/run_job.py
dugong_cuda_lib="$(python -c 'from pathlib import Path; import sysconfig; print(Path(sysconfig.get_paths()["purelib"]) / "nvidia/cu13/lib")')"
export LD_LIBRARY_PATH="$dugong_cuda_lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export PYTORCH_KERNEL_CACHE_PATH=/tmp/dugong-pytorch-kernels
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2

python "$run/experiment.py" baseline
python "$run/experiment.py" smoke
python "$run/experiment.py" review-packet build
python "$job" "$run/runs/generators.log" python -u "$run/experiment.py" generators --workers 8
python "$run/verify_generators.py"
python "$job" "$run/runs/april_verifier.log" python -u "$run/experiment.py" run --rotations C A B D --workers 4 --wait
python "$job" "$run/runs/april_recall_floor.log" python -u "$run/experiment.py" run --floor 0.05 --workers 4
```

The [generator verification receipt](generator_verification.json) covers nine
30-epoch fits and 675 whole-recording proposal shards across 18 roles. Its
554.85 hours of scans include repeat passes over the 123.32 unique April
hours. Verification checked each weight, input identity and fit-group
lineage, then replayed time-and-band suppression on every shard.

The archived 0.05 acoustic replay uses the previous generator/ranker pair per
held date and computes acoustic features for the additional proposals. Run it
with `python "$run/experiment.py" baseline --include-floor-replay`. The archived
weights were trained on a different set of dates. The new comparison fits each
method on the same guarded training pool.

`experiment.py fit` fits the rotations and computes calibration-only cutoffs.
Model artifacts, proposal hashes and cutoffs go in
`artifacts/verifiers/<tag>/floor-<floor>/<rotation>/`. `experiment.py evaluation`
requires the calibration receipts, then scores all held files at the fixed
cuts. `experiment.py freeze` pins the recipe using rotation B's calibration
on C and builds the exact final A+C+D fit calibrated on B. `run` executes
these three stages. `--fit-only` prepares weights before the scoring generator
is ready. `--wait` can be used while the generator service is active. Use
the same arguments to resume by epoch or recording. Choose a different
output or tag for changes to the experiment specification.

Process logs and recovery information are under `runs/` and `docs/error.log`.
On the workstation launch long jobs as persistent user services and
register `wake-on-exit` on the Python worker PID. The runner records Python
failures and child exit status. Checkpoints recover interruptions that prevent
application logging. CPU fitting disables oneDNN because its grouped-convolution
backward path caused native allocator corruption on the workstation. The same
smoke step produced finite gradients on CPU with the fallback and on CUDA.

## Reviewed supervision

The [blinded packet instructions](REVIEW.md) specify the owner workflow.
Import responses as a split-owned overlay and pass it with a new tag.

```bash
python "$run/experiment.py" review-packet import \
  --responses "$run/review_returns/responses.json" \
  --output "$run/review_returns/overlay.json"
python "$run/experiment.py" fit --tag review-v1 --overlay "$run/review_returns/overlay.json"
python "$run/experiment.py" evaluation --tag review-v1 --overlay "$run/review_returns/overlay.json"
```

All four groups are in the ancestry of the archive-acquired review candidates.
Those items support diagnostics. Controls and uniformly timed windows have
only their own recording group in their ancestry. The import preserves sample
coordinates, confidence, explicit uncertain regions and contour segments.

Returned windows and sparse points have their own denominators. Run
`review_eval.py --overlay FILE --output OUT` after held scoring. Its time and
frequency results apply to the reviewed items. The official Raven metrics
use the original references.

Inspect the stage ledger on calibration recordings with
`audit.py --cohort calibration --output OUT`. The held version records results
after the score and profile freeze. These ledgers distinguish no overlapping
peak, timing and band compatibility, suppression, admission, and verifier cuts.
They include score quantiles by date.

## Scan new recordings

The 0.075 A+C+D research scanner uses [FROZEN_APRIL.json](FROZEN_APRIL.json).
Beside its source and calibration hashes, the manifest points to the local
generator at `artifacts/generators/ACD/base.pt` and the mined verifier at
`artifacts/verifiers/box-only/floor-0.075/final/trace_mined.pt`.

```bash
python "$run/scan.py" /path/to/recordings \
  --model "$run/FROZEN_APRIL.json" --profile f2 --output /path/to/detections
```

Inputs are 48 kHz mono WAV or FLAC, or a directory containing recordings.
The command retains subdirectory names. Use `--profile f1` for the balance
favored by F1, `--profile recall-first` when the cut is feasible, or
`--profile review --detections-per-hour 10` for a deterministic pooled
review budget. The separate lower-floor fit writes `artifacts/frozen-recall.json`.
Use `--device cpu` where CUDA is unavailable. Keep the model manifest, paired
weights and frozen code hashes together.

The [0.05 comparison freeze](FROZEN_LOWER_FLOOR.json) is available for
research replay. Its recall-first cut generated a large review burden on
April. See the [lower-floor results](LOWER_FLOOR_RESULTS.md) before using it.

```bash
python "$run/scan.py" /path/to/recordings \
  --model "$run/FROZEN_LOWER_FLOOR.json" --profile recall-first \
  --output /path/to/lower-floor-detections
```

Every file gets a Raven table under `raven/` and a candidate-linked report under
`detections/`. `proposals/` retains decoder peaks, suppressed rows, admitted
proposals, scores and features. An empty input or selection yields an empty
Raven table with the standard header. Trace-head models can emit diagnostic
points using `--experimental-traces` on the original recording clock.

The scanner needs audio and a model manifest. To assess transfer, start with
complete preselected fresh intervals and independent annotations made before
presenting model predictions. Replay the fixed cutoff once, retain the
per-recording archives, and score on those independently reviewed intervals.

```bash
python "$run/verify_results.py" --floor 0.075
python "$run/verify_results.py" --floor 0.05
python "$run/verify_scan.py"
python "$run/verify_scan.py" --recording D1_080426/20260411_020000.flac \
  --group D --output "$run/artifacts/scanner_qa/held-pilot"
python "$run/verify_scan.py" --recording D1_120426/20260414_030000.flac \
  --group final --model "$run/FROZEN_APRIL.json" \
  --output "$run/artifacts/scanner_qa/final-calibration"
```
