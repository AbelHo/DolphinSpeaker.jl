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

The research interpreter has Python, NumPy, SciPy, Numba, SoundFile, scikit-learn and Matplotlib. Long-running commands use `run_job.py` and per-file cache writes are atomic. Exact run inputs are recoverable from `BRIEF.md`, the inventory JSON files, and the frozen model metadata. The experiment folder holds local run outputs. Git tracks source, reference policy, review receipts, and selected summary artifacts.

```bash
python run_job.py freeze_v1.log python freeze.py frozen_v1 train_v1 train_common train_chirp
python run_job.py frozen_v1_d1_replay.log python replay_frozen.py frozen_v1 D1_080426 frozen_v1_d1_replay --workers 7
```

## First independent replay on D1_120426

Run after the first freeze. The reader repair handles the unknown header frame count without changing the pinned extractor or model.

```bash
D2='/media/spin/anas2/data/marecet/Acoustics-Abel/Hydromoth - PAM/DRC - dugong/D1_120426'
python audio_compat.py probe "$D2/20260412_100000.flac" "$D2/20260415_120000.flac" > audio_compat_receipt.json
python run_job.py validation_d120426_recovered.log python audio_compat.py replay_frozen.py frozen_v1 D1_120426 validation_d120426 --workers 7
python run_job.py audit_d2_recovered.log python audio_compat.py coverage_audit.py D1_120426 audit_D1_120426.json
python run_job.py legacy/d2_recovered.log python audio_compat.py legacy_reference.py "$D2" legacy/D1_120426 --workers 5
python run_job.py legacy/score_d2.log python audio_compat.py baseline_score.py D1_120426 legacy/D1_120426 legacy/D1_120426_metrics.json
python run_job.py d2_diagnostics.log python audio_compat.py validation_diagnostics.py D1_120426 validation_d120426 d2_diagnostics.json --audit audit_D1_120426.json
python run_job.py review_d2.log env MPLCONFIGDIR=/tmp/dolphin-tonal-mpl python make_review.py validation_d120426/review review_d2
```

In the inventory, frames and seconds count decodable audio. The initial libsndfile estimate for the 8,519-byte empty FLAC was its signed 64-bit unknown-length sentinel. FFmpeg decoded zero frames while the duration remained unknown. The recovery used zero analyzed hours, zero events and no negative review label. The first normal-file parity probe preserved every Float32 byte in an independently read 48,000-frame window. [Reader receipt](audio_compat_receipt.json)

## April-only fallback after the first independent result

```bash
python run_job.py patch_pilot.log python patch.py D1_080426 --file 20260411_020000.flac --workers 1
python run_job.py patch_april_scan.log python patch.py D1_080426 D1_120426 --workers 8
python run_job.py combined_ridge_seeded_fit.log python fit_seeded.py fit train_combined D1_080426 D1_120426 --cache cache_common --features features_common --workers 6
python run_job.py patch_april_seeded_fit.log python fit_patch.py fit train_patch D1_080426 D1_120426 --workers 8
python run_job.py compare_april.log python compare_april.py april_matched_comparison
python run_job.py freeze_v2.log python freeze_april.py frozen_april
```

The original D1_120426 validation remains in validation_d120426. Both fallback fits pin boosting bin subsampling to seed 280426. Preliminary runs are kept in the unseeded result directories. The fixed model JSON files reproduce earlier independent replay even though the historical initial training did not fix the estimator seed. These new fit folders are reused-data analysis. Their blocked predictions hold out each recording's labels during fit but do share both April deployments across training and evaluation folds.

```bash
python run_job.py audit_april.log python audit_april.py frozen_april april_selected_audit
python run_job.py d2_excess.log python audio_compat.py excess_audit.py D1_120426 validation_d120426/review d2_excess_review.json
```

Plot the blocked comparison with `MPLCONFIGDIR=/tmp/dolphin-tonal-mpl python plot_april.py`.

## Adjacent-frame phase test on the two April folders

```bash
python run_job.py phase_synthetic.log python check_phase_adjacent.py
python run_job.py adjacent_phase_4ms_scan.log python phase_adjacent.py D1_080426 D1_120426 --workers 8
python run_job.py adjacent_phase_fit.log python fit_adjacent.py fit train_adjacent D1_080426 D1_120426 --cache cache_adjacent_4ms --features features_adjacent --modes ridge_plus_path,context_plus_path --workers 8
python run_job.py adjacent_phase_compare.log python compare_adjacent.py april_adjacent_comparison
```

## Final June test

This is the independent test for the two-April training branch. The profile and both thresholds are fixed before any test access.

```bash
D3='/media/spin/anas2/data/marecet/Acoustics-Abel/Hydromoth - PAM/DRC - dugong/D1_180626'
python run_job.py final_d180626.log python replay_april.py frozen_april D1_180626 final_d180626 --workers 8
python run_job.py audit_d3.log python audio_compat.py coverage_audit.py D1_180626 audit_D1_180626.json
python run_job.py legacy/d3.log python audio_compat.py legacy_reference.py "$D3" legacy/D1_180626 --workers 5
python run_job.py legacy/score_d3.log python audio_compat.py baseline_score.py D1_180626 legacy/D1_180626 legacy/D1_180626_metrics.json
python inventory_integrity.py
python run_job.py d3_diagnostics.log python audio_compat.py validation_diagnostics.py D1_180626 final_d180626 d3_diagnostics.json --audit audit_D1_180626.json
python run_job.py review_d3.log env MPLCONFIGDIR=/tmp/dolphin-tonal-mpl python make_review.py final_d180626/review review_d3
```

## Julia public-entry and numerical verification

Use Julia 1.12.6 with the repository environment. On this workstation the
Julia launcher tried to lock a read-only installation directory, so the
commands below point to the concrete 1.12.6 executable. Set the depot prefix
to a writable directory if running in a read-only environment.

```bash
root="$(git rev-parse --show-toplevel)"
julia_bin=/home/spin/.julia/juliaup/julia-1.12.6+0.x64.linux.gnu/bin/julia
export JULIA_DEPOT_PATH=/tmp/tonal_native_depot:/home/spin/.julia
julia_args=(--project="$root" --startup-file=no --compiled-modules=existing)
python pack_native_profile.py
python prepare_native_excerpt.py
python run_job.py native_combined.log /usr/bin/time -v "$julia_bin" "${julia_args[@]}" native_verify.jl combined native_verification/excerpt/20260411_020000.flac native_verification/combined
python run_job.py native_full_pilot.log /usr/bin/time -v "$julia_bin" "${julia_args[@]}" native_verify.jl stream "$D1/20260411_020000.flac" native_verification/pilot_full
python run_job.py native_full_combined.log /usr/bin/time -v "$julia_bin" "${julia_args[@]}" native_verify.jl combined "$D1/20260411_020000.flac" native_verification/combined_full
python run_job.py native_full_june.log /usr/bin/time -v "$julia_bin" "${julia_args[@]}" native_verify.jl stream "$D3/20260619_020000.flac" native_verification/june_full
python run_job.py native_qa.log "$julia_bin" "${julia_args[@]}" native_verify.jl qa native_verification/excerpt/20260411_020000.flac native_verification/qa "$D2/20260415_120000.flac"
python run_job.py native_legacy_regression.log "$julia_bin" "${julia_args[@]}" "$root/test/test_hydromoth_dugong_preset.jl"
python run_job.py native_compare_combined.log python native_compare.py native_verification/combined native_combined_parity.json D1_080426 20260411_020000.flac --excerpt native_verification/excerpt/20260411_020000.flac --start-s 2528
python run_job.py native_compare_pilot.log python native_compare.py native_verification/pilot_full native_pilot_parity.json D1_080426 20260411_020000.flac
python run_job.py native_compare_combined_full.log python native_compare.py native_verification/combined_full native_combined_full_parity.json D1_080426 20260411_020000.flac
python run_job.py native_compare_june.log python native_compare.py native_verification/june_full native_june_parity.json D1_180626 20260619_020000.flac
"$julia_bin" "${julia_args[@]}" native_path_diagnostic.jl "$D1/20260411_020000.flac" native_verification/pilot_core_2496_features.csv
```

Each field capture executes both fixed score settings, saves per-event CSV and
JLD2 and writes the focus-call elapsed times. GNU time separately reports
total process wall time and maximum resident set size for each execution.
The comparison JSON files use the same Raven label and event matching policy.
The first June results remain the Python implementation's independent
deployment test. The native June capture is an implementation check on a
single fixed file, selected as the earliest with at least ten eligible targets.

## Public receiver selection regression

The fixture contains a tonal event only on physical channel 2. The test
covers the filename and tuple APIs, both excluded and enabled selections,
geometry with no usable channel, reference-only mode, the ordinary combined
branches, and settings-specific skip. It also recaptures both mono pilot
cuts and the two combined excerpt cuts.

```bash
python run_job.py native_receivers.log "$julia_bin" "${julia_args[@]}" native_verify.jl receivers native_verification/excerpt/20260411_020000.flac native_verification/channel_fix "$D1/20260411_020000.flac"
for setting in review primary; do
    cmp "native_verification/pilot_full/$setting.csv" "native_verification/channel_fix/mono_pilot/$setting.csv"
    cmp "native_verification/combined/$setting.csv" "native_verification/channel_fix/mono_combined/$setting.csv"
done
```

## Local artifact retention

These paths are relative to the experiment folder. The Julia detector uses
the tracked source and profile under `src/`. The experiment replays use
the tracked `frozen_v1/` and `frozen_april/` models.

| Generated paths | What deletion removes |
| --- | --- |
| `cache/`, `cache_*/`, `features/`, `features_*/`, `__pycache__/` | Reusable waveform features and compiled Python files. Recreate these by running the documented commands or importing the modules again. |
| `*_unseeded/`, `audit_D1_120426_unverified_header_rejected.json` | Superseded development runs and a rejected header audit. |
| `native_verification/`, `review_*/review_*.png`, `april_operating_curves.png`, experiment `*.log` files | Local native captures, generated plots, and transcripts. The committed parity receipts and review judgments retain the reported results. |
| `validation_d120426/`, `final_d180626/`, `frozen_v1_d1_replay/`, `legacy/` | Detailed replay and baseline outputs. Archive the first two directories if exact per-file independent results are needed. |
| Ignored outputs under `train_*/` and `april_*/`, plus `d2_diagnostics.json` and `d3_diagnostics.json` | Detailed training, comparison, and audit output. Keep the tracked stage summaries and fold files within those directories. |

The committed first-validation and final-test receipts retain aggregate
metrics, replay identities, and metric digests. Their detailed local
replays retain individual detections and per-file results.
