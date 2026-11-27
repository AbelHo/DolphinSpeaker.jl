# Run checkpoints

The audio inputs are read-only. Execute research commands from the directory containing this file.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
D1='/media/spin/anas2/data/marecet/Acoustics-Abel/Hydromoth - PAM/DRC - dugong/D1_080426'
python run_job.py pilot_scan.log python ridge.py "$D1/20260411_020000.flac" cache/D1_080426/20260411_020000.npz
python run_job.py train_scan.log python batch.py D1_080426 --workers 7
python run_job.py pilot_fit.log python pilot.py
```

Record the baseline settings, file manifests, and review qualifications explicitly for each split.

## D1_080426 development

```bash
python run_job.py pilot_audit.log python pilot_audit.py
python run_job.py train_fit.log python fit.py fit train_v1 D1_080426 --workers 7
python run_job.py train_common_scan.log python batch.py D1_080426 --workers 6 --scales scales_common.json --cache cache_common
python run_job.py train_common_fit.log python fit.py fit train_common D1_080426 --cache cache_common --features features_common --workers 7
python run_job.py chirp_train_scan.log python chirp.py D1_080426 cache_chirp --base cache_common --workers 7
python run_job.py chirp_train_fit.log python fit.py fit train_chirp D1_080426 --cache cache_chirp --features features_chirp --workers 7 --modes hand,hist_single,hist_cross,hist_context
python run_job.py audit_d1.log python coverage_audit.py D1_080426 audit_D1_080426.json --cache cache_common
python run_job.py legacy/d1.log python legacy_reference.py "$D1" legacy/D1_080426
python run_job.py legacy/score_d1.log python baseline_score.py D1_080426 legacy/D1_080426 legacy/D1_080426_metrics.json
python run_job.py review_v1.log env MPLCONFIGDIR=/tmp/dolphin-tonal-mpl python make_review.py train_v1/out_of_fold review_v1
```

The research interpreter has Python, NumPy, SciPy, Numba, SoundFile, scikit-learn and Matplotlib. Long-running commands use `run_job.py` and per-file cache writes are atomic. Exact run inputs are recoverable from `BRIEF.md`, the inventory JSON files, and the frozen model metadata. Keep the per-file score CSVs, feature caches and transcripts in the experiment folder. Git tracks source, reference policy, review receipts, and selected summary artifacts.

```bash
python run_job.py freeze_v1.log python freeze.py frozen_v1 train_v1 train_common train_chirp
python run_job.py frozen_v1_d1_replay.log python replay_frozen.py frozen_v1 D1_080426 frozen_v1_d1_replay --workers 7
```
