# Source from this folder before any GPU job.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_CACHE_DIR="$PWD/artifacts/numba"
export PYTORCH_KERNEL_CACHE_PATH="$PWD/artifacts/kernel"
export CUDA_CACHE_PATH="$PWD/artifacts/cuda"
export LD_LIBRARY_PATH="$(python -c 'import sysconfig; print(sysconfig.get_path("purelib"))')/nvidia/cu13/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
mkdir -p "$NUMBA_CACHE_DIR" "$PYTORCH_KERNEL_CACHE_PATH" "$CUDA_CACHE_PATH" artifacts/logs
