#!/bin/bash
#SBATCH --job-name=twopoint
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=00:50:00
#SBATCH --output=twopoint-%j.log
# =============================================================================
# Two-point velocity correlations of the snapshots of one run, as a small CPU
# job (HoreKA2: partition dev-cpu, 1 node, at most 1 h).  Not tested on HoreKA2.
#
#   cd <the repository, e.g. ~/hst-tools/hst>
#   sbatch --account=$HST_ACCOUNT --partition=dev-cpu --cpus-per-task=32 \
#          --export=ALL,RUN_DIR=<run dir>,T_MIN=100 post/python/twopoint.sbatch
#
# Variables (all optional except RUN_DIR):
#   RUN_DIR        the run directory (hst.in and fields/ in it)
#   T_MIN, T_MAX   the snapshot window (default T_MIN = 100: the initial transient is not used)
#   OUT            the output .npz (default <RUN_DIR>/twopoint.npz)
#   EXTRA          more options of the tool, e.g. "--dy-stride 2 --keep-lags 0,20"
#   PYTHON_MODULE  a module that provides numpy (module spider SciPy-bundle), or
#   HST_VENV       a virtual environment with numpy
#   HST_ROOT       the repository (default: the directory the job was submitted from)
#
# Cost: ~100 CPU-s per snapshot of the 0.7 GB size (168 x 165 x 252 modes) with the default lags
# (0 .. Ly/2), growing with the number of columns, rows and lags: ~15 CPU-min for the 3.2 GB
# snapshots of Re_c = 6000.  Memory: a few GB plus ~0.2 GB per thread for the largest meshes.
# The output is small (tens of MB); the real-space cuts and maps come from
#   python3 -m post.python twopoint --export <OUT> --outdir <dir> [--frame both] [--plot]
# which needs no cluster.
# =============================================================================
set -eu
RUN_DIR=${RUN_DIR:?"set RUN_DIR (sbatch --export=ALL,RUN_DIR=<run dir>,...)"}
ROOT=${HST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}
[ -d "$ROOT/post/python" ] || { echo "no post/python in $ROOT: set HST_ROOT or submit from the repository"; exit 1; }
[ -f "$RUN_DIR/hst.in" ] || { echo "no hst.in in $RUN_DIR"; exit 1; }
if [ -n "${PYTHON_MODULE:-}" ]; then module load $PYTHON_MODULE; fi
if [ -n "${HST_VENV:-}" ]; then . "$HST_VENV/bin/activate"; fi
python3 -c "import numpy" 2>/dev/null || { echo "numpy is not available: set PYTHON_MODULE or HST_VENV (and check that it matches this node's architecture: uname -m = $(uname -m))"; exit 1; }
# the work is in numpy calls on the threads of the tool: no second level of threads
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
OUT=${OUT:-$RUN_DIR/twopoint.npz}
cd "$ROOT"
echo "run $RUN_DIR, t >= ${T_MIN:-100}, ${SLURM_CPUS_PER_TASK:-1} threads, node $(hostname), $(uname -m)"
# shellcheck disable=SC2086
python3 -m post.python twopoint "$RUN_DIR" --t-min "${T_MIN:-100}" ${T_MAX:+--t-max "$T_MAX"} \
  --workers "${SLURM_CPUS_PER_TASK:-1}" ${EXTRA:-} -o "$OUT"
