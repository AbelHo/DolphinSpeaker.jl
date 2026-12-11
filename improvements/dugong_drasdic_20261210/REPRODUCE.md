# Reproduce the April experiment

Run from the repository root. The source audio is the original pair of April folders in the mounted dugong archive defined by `improvements/dugong_chirp_trill_20261201/corpus.py`. The experiment also reads the read-only event and proposal archives identified in the prior [nuisance ranking report](../dugong_contour_verifier_20261203/nuisance_rank_20261210/REPORT.md). All temporary and large result assets are ignored under `artifacts/`, `vendor/`, and `runs/` in this experiment.

## Release and environment

Use the following checkout, package overlay and release weights. The commands assume a base interpreter with working CUDA PyTorch 2.11.0 and matching torchaudio, plus soundfile and numba at the recorded versions. The venv shares those existing packages to avoid a second installation and pins the listed dependencies locally. The experiment verifies all effective versions against its environment receipt.

```bash
d="$PWD/improvements/dugong_drasdic_20261210"
base_python=/home/spin/miniconda3/bin/python
source_url=https://github.com/earthspecies/drasdic_api.git
release_url=https://storage.googleapis.com/esp-public-files/drasdic_api_demo/weights/drasdic_weights.pt
git clone "$source_url" "$d/vendor/drasdic_api"
git -C "$d/vendor/drasdic_api" checkout --detach 2c5a4ae51db093142f2c9b9852e9f1cb98c87c8a
weights="$d/vendor/drasdic_api/weights/drasdic_weights.pt"
curl --fail --location --retry 3 "$release_url" --output "$weights.partial"
mv "$weights.partial" "$weights"
sha256sum "$weights" "$d/vendor/drasdic_api/weights/drasdic_args.yaml"
uv venv --system-site-packages --python "$base_python" "$d/.venv"
uv pip install --no-deps --python "$d/.venv/bin/python" \
  x-transformers==1.30.1 einops==0.8.0 numpy==1.26.4 pandas==2.2.2 scipy==1.15.3 \
  PyYAML==6.0.1 librosa==0.10.2.post1 tqdm==4.66.4
```

Expected weight SHA-256 `446140a40ad1893b4bc6da1f0a37b65a0418299717b3f8a195d3a53e7885f91e` and config SHA-256 `8ba00f752562f84130bbf442627ef9b5be96a1e16cf4aba2b238ba458a352e98`. The included CPU API constructor may use CUDA when exposed by Torch during import, so mask CUDA for the release-native CPU probe. The official config uses a relative weights path.

```bash
(cd "$d/vendor/drasdic_api" && CUDA_VISIBLE_DEVICES='' PYTHONPATH=. OMP_NUM_THREADS=2 \
 "$d/.venv/bin/python" -c 'from drasdic.inference.interface import InferenceInterface; InferenceInterface("weights/drasdic_args.yaml", device="cpu")')
```

## Ordered stages

```bash
python_d="$d/.venv/bin/python"
launcher="$PWD/improvements/dugong_chirp_trill_20261201/run_job.py"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
"$python_d" "$launcher" "$d/runs/pilot_bf16.log" "$python_d" -u "$d/pilot.py"
"$python_d" "$launcher" "$d/runs/april_calibration.log" "$python_d" -u "$d/scan.py" calibration
"$python_d" "$launcher" "$d/runs/april_freeze.log" "$python_d" -u "$d/qualify.py" calibrate
"$python_d" "$d/verify_replay.py" calibration
"$python_d" "$launcher" "$d/runs/april_held.log" "$python_d" -u "$d/scan.py" held
"$python_d" "$d/verify_replay.py" held
"$python_d" "$launcher" "$d/runs/april_evaluation.log" "$python_d" -u "$d/qualify.py" held
"$python_d" "$d/verify_events.py" held
"$python_d" "$launcher" "$d/runs/local_feedback.log" "$python_d" -u "$d/feedback.py" both
"$python_d" "$d/verify_feedback.py"
"$python_d" "$d/verify_events.py" local
(cd "$d" && "$python_d" -m unittest -v test_drasdic)
```

Launch long scoring calls with a detached user service in the repository root and watch each Python scoring worker with `wake-on-exit PID 'next stage'`. The earlier `run_job.py` wrapper records a nonzero subprocess exit and transcript tail in `docs/error.log`. Scorers also log application errors with the operation and recording key. Hard kills and machine loss can interrupt logging, so the worker uses atomic, checksum-verified per-recording checkpoints. Rerun the same command to resume against the same matchable inputs. Changed models or inference code need a new output path. A fresh run uses a separate `--out` for all stages, and then verifies the generated digests there.

The held scan requires the base calibration freeze as input. The held evaluator verifies all saved frame scores and the freeze again before decoding and writing `APRIL_RESULTS.json` and source-time waveform selection tables to `artifacts/raven/selected/`. The local run independently freezes source-only cuts and speed before scoring the 51-query episode. It writes local metrics, case rank checks and separate Raven tables under `artifacts/local/`. DRASDIC is a timing-only model, so Waveform selection tables carry source time, frame-score provenance and originating prompt stream. Frequency limits are absent.

`verify_replay.py` checks exact file membership, score array hashes and cadence, date split lineage, rank maps and frozen cut selection for the complete April matrix. `verify_events.py` reads the exported waveform tables and verifies source sample coordinates, totals and one-to-one target counts at both IoUs.

## Conditional full-band replay

The comparison uses the distributed linear-environment audio trunk from OpenL3 and the inherited HDF5 reader `h5py` 3.15.1. TensorFlow and a second accelerator environment are unnecessary. The weights are pinned to the upstream models branch revision. The code validates the decompressed weights against SHA-256 `80fb90c6a24b595a15eb6d0c8d73cb1c6363980a641a0962e63acf9a2b9b4431`.

```bash
openl3_dir="$d/vendor/openl3"
model_url=https://raw.githubusercontent.com/marl/openl3/c2321e8c1e68213357431f1868380a0ef224ce03/openl3_audio_linear_env-v0_4_0.h5.gz
mkdir -p "$openl3_dir/weights"
curl --fail --location "$model_url" --output "$openl3_dir/weights/linear_env.h5.gz"
gzip -dc "$openl3_dir/weights/linear_env.h5.gz" > "$openl3_dir/weights/linear_env.h5"
"$python_d" "$launcher" "$d/runs/encoder_pilot.log" "$python_d" -u "$d/pilot_encoder.py"
"$python_d" "$launcher" "$d/runs/encoder_trial.log" "$python_d" -u "$d/encoder_trial.py"
"$python_d" "$d/verify_encoder.py"
```

The encoder trial reuses the fixed April feedback chronology and the already verified read-only comparator results. It saves source feature checkpoints, frozen fit heads, calibrated cuts, separate query score archives, waveform tables and detailed outcomes under `artifacts/encoder/`. [Encoder protocol](ENCODER_PROTOCOL.md)
