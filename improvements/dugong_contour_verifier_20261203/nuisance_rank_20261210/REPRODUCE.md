# Reproduce the nuisance-ranking experiment

Run from the repository root with the existing April audio mounts,
Python research environment and archived fit weights and scores.
The new experiment writes to the local ignored
`improvements/dugong_contour_verifier_20261203/artifacts/nuisance_rank_20261210/`.
It reads the frozen assembly and the original box-only and reviewed
archives. The protocol, code and compact results are tracked.

```bash
root=improvements/dugong_contour_verifier_20261203
method="$root/nuisance_rank_20261210"
out="$root/artifacts/nuisance_rank_20261210"
launcher=improvements/dugong_chirp_trill_20261201/run_job.py

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python "$launcher" "$root/runs/nuisance_april_features.log" \
  python -u "$method/features_cache.py" --workers 6
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 python "$launcher" "$root/runs/nuisance_april_replay.log" \
  python -u "$method/replay_rank.py" both
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python "$method/cross_geometry.py"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python "$method/check.py"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python "$method/mixed_probe.py"
(cd "$method" && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m unittest -v test_nuisance)
```

Each of 150 recording jobs produces up to four role checkpoints.
Two single-group generators supply cross-fitted examples. Two saved
paired-group generators supply all held and calibration proposals.
Each feature manifest records the source recording identity, proposal
digest, acoustic-feature freeze and array digest. The fit job validates
the training lineage and saves a model per rotation. Write
`FEATURE_FREEZE.json`, `RANK_FREEZE.json` and `CALIBRATION_FREEZE.json`
under the experiment output. Held scoring starts after the last
calibration receipt is written. Rerunning the same commands resumes
completed checkpoints, verifies their input hashes and regenerates
derived summaries. Use a separate output directory for changed features,
recipes or sampling. On a fresh mount, do not overwrite earlier archives.

Run the launch commands in detached user services for long jobs.
The wrapper appends a transcript and logs substantive failures to
`docs/error.log`. Register `wake-on-exit` on the child Python worker,
not the wrapper. Application error logging cannot run during a hard
kill or host loss, so the atomic per-role checkpoints and service
status are also used for recovery.

Delivered event lists live under `predictions/<method>/<profile>/raven/`.
Every exported selection keeps the original candidate identity. The
beside-table group membership ledger retains the absorbed identities.
The full `RESULTS.json` contains date, timing, subgroup, and
cutoff comparisons and source receipts. The primary target changes
are tracked in `target_changes_10h.tsv`. Point-by-point candidate
and target changes are under the ignored output.

If the nuisance failure investigation remains review-limited, run
`python "$method/review_packet.py"` after verified held results. The
packet is for a focused diagnostic review. It contains a local HTML
viewer, WAVs and Raven overlays. Continuous clips are drawn without
looking at scores. Alert contrasts and their private acquisition key
are kept separate from model inputs and evaluation claims.
