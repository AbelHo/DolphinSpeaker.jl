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
