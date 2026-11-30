# Dugong chirp and trill experiment

Run from this directory in the original DolphinSpeaker.jl checkout. The input root and order of access are in [HANDOFF.md](HANDOFF.md). The source plan is pinned at `c4b223d`.

The pilot used Python 3.12, PyTorch 2.11.0+cu130, and an RTX 4090. Install NumPy, SciPy, libsndfile/SoundFile, Numba, and Matplotlib alongside a CUDA build of PyTorch. In the workstation's Python installation, the CUDA 13 NVRTC runtime needs its wheel's library directory on the dynamic linker path.

```sh
dugong_cuda_lib="$(python -c 'from pathlib import Path; import sysconfig; print(Path(sysconfig.get_paths()["purelib"]) / "nvidia/cu13/lib")')"
export LD_LIBRARY_PATH="$dugong_cuda_lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export PYTHONUNBUFFERED=1 MPLCONFIGDIR=/tmp/dugong-matplotlib
export PYTORCH_KERNEL_CACHE_PATH=/tmp/dugong-pytorch-kernels
mkdir -p "$PYTORCH_KERNEL_CACHE_PATH"

python run_job.py runs/pilot.log python -u pilot_run.py
python run_job.py runs/pilot_report.log python -u pilot_report.py
```

Checkpoints resume at an epoch boundary, and scan arrays resume at completed audio regions. Leave the run directory and the exact inputs untouched when resuming. Choose a new `--output` if changing code, data, or recipe. Local weights, scan arrays, scores, and figures are under `artifacts/pilot/`. Unhandled job errors and recovered audio errors are written to the repository's `docs/error.log`. A system crash or forced kill can bypass the logger. Epoch and scan checkpoints preserve completed work.

## Signal, training, and evaluation

The mono PCM reader uses the recording's 48 kHz sample grid. The features use centered periodic Hann windows, linear interpolation on power between FFT bins, then log power. The relative channels subtract the strict preceding 500-frame mean. Constant channel scalings apply to all partitions. Readers pad with zeros at the ends of the permitted raw interval.

The input features are 192 bands. A frequency stride of four at the stem gives the short head 48 center-frequency bins. The two coarser stages halve both axes. The long head gives 12 center-frequency bins, with a dilated temporal stack covering about 8.2 s. The frequency box midpoint selects the anchor bin. Adjacent-frequency peaks remain separate if they clear local-peak and joint-overlap suppression. The center targets use a soft Gaussian neighborhood, center-offset and boundary regression, temporal IoU loss, frequency regression and predicted subtype.

The central 1.28 s of each training window receives supervision. The model sees 4.16 s of feature halo on each side plus the raw 2 s normalization support. The sampler reserves eight seconds on the training side of every held-region boundary. Source reads during training, augmentation, and mining are clamped to permitted regions. The sampler chooses a class in a 2:1 ratio and then a bout and call. It supervises other eligible call centers in the same crop, rescales Raven boxes under speed augmentation, and masks ambiguous boxes in the negative loss. Sparse unmarked background receives lower negative weight. Each epoch rounds its planned window count up to a multiple of the effective batch size of eight.

Continuous inference assigns each peak to the 32 s core containing its decoded center. Pilot holdouts are scored at the cut selected on the two inner holdouts. Separate all-pilot fits are replayed over the entire recording. The permitted reporting floor is 0.05. Candidate diagnostics at this floor refer to local peaks before joint duplicate suppression. Predictions at every confidence above the floor remain available in the raw and reduced arrays.

## April development and independent June benchmark

Commit the measured pilot report before loading the joint April inventory. The launcher compares the report to its committed contents before opening April recordings.

```sh
python run_job.py runs/april.log python -u experiment.py april
```

The runner first fits and scores the baseline on all four date folds. The measured balance of proposal, timing, duplicate and threshold misses selects one revision. The revised fits retain the held dates and seeds. All April prediction arrays, checkpoints, detailed scoring and coverage stay under `artifacts/april/`. The runner selects one recipe, phase and cutoff from held-date predictions, refits that selection on all April recordings, and writes `APRIL_DEVELOPMENT.md` and `frozen_april.json`.

Commit the freeze and April report before opening the June folder. The June command checks the committed manifest, source digests and exact weight SHA-256 before loading June. Use a distinct output tree for any future experiment.

```sh
python run_job.py runs/june.log python -u experiment.py june
```

Preserve the full per-file Raven exports, raw peaks, coverage audit and digest manifest in `artifacts/june/`. June uses the single frozen threshold across both subtypes and every recording. The ridge comparison reuses its two archived per-file exports.
