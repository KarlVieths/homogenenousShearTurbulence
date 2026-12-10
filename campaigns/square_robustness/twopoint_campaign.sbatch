#!/bin/bash
#SBATCH --job-name=twopoint-all
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=00:55:00
#SBATCH --output=twopoint-all-%j.log
# =============================================================================
# Two-point velocity correlations of every run of the campaign, one after the
# other in one CPU job (HoreKA2: partition dev-cpu, 1 node, 1 h, one job at a time).
# Each run gives <OUTDIR>/<id>.npz (the same tool and options as post/python/twopoint.sbatch).
#
#   cd $CAMPAIGN_DIR/square_robustness/twopoint          # the logs and the results land here
#   export HST_ROOT=~/hst-tools/hst                      # the repository
#   module load <the module with numpy>                  # the job inherits the shell's modules
#   sbatch --account=$HST_ACCOUNT --partition=dev-cpu --export=ALL $HST_ROOT/campaigns/square_robustness/twopoint_campaign.sbatch
#
# Restartable: a run whose <id>.npz exists is skipped, a result is written under a temporary
# name and renamed when the run is complete.  If the time limit stops the job, submit it again:
# it continues with the runs that are missing.  The runs go from the smallest snapshots to the
# largest, so that most results exist early; the 3.2 GB runs of Re_c = 6000 come last.
#
# Variables (all optional):
#   HST_ROOT     the repository (required, unless the job is submitted from it)
#   RUNS_DIR     the runs (default $CAMPAIGN_DIR/square_robustness/runs); a run needs hst.in and fields/
#   OUTDIR       where the .npz go (default: the directory the job was submitted from)
#   IDS          only these runs, in this order ("3b-B-Rc6000-t00 0b-B-t00"); default: all with snapshots
#   T_MIN        first snapshot time (default 99: the snapshot of t = 100 may be written at 99.99..)
#   T_MAX        last snapshot time (default: all)
#   EXTRA        more options of the tool, e.g. "--remove-plane-mean" or "--dy-stride 2"
#
# Estimate (from one measured run, 0b-B-t00: 37 CPU-s per snapshot of 0.7 GB): 37 runs, 560 snapshots,
# 500 GB to read, ~9 CPU-hours, so 20 to 40 minutes on 32 cores; the results ~5 GB in all.
# The real-space cuts and maps come from  python3 -m post.python twopoint --export <id>.npz ...
# =============================================================================
set -u
ROOT=${HST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}
[ -f "$ROOT/post/python/twopoint.sbatch" ] || { echo "no post/python/twopoint.sbatch in $ROOT: set HST_ROOT to the repository"; exit 1; }
RUNS_DIR=${RUNS_DIR:-${CAMPAIGN_DIR:+$CAMPAIGN_DIR/square_robustness/runs}}
[ -n "${RUNS_DIR:-}" ] && [ -d "$RUNS_DIR" ] || { echo "no runs directory: set CAMPAIGN_DIR or RUNS_DIR (now '${RUNS_DIR:-}')"; exit 1; }
OUTDIR=${OUTDIR:-${SLURM_SUBMIT_DIR:-$PWD}}
mkdir -p "$OUTDIR" || exit 1
export HST_ROOT=$ROOT T_MIN=${T_MIN:-99} T_MAX=${T_MAX:-} EXTRA=${EXTRA:-}
[ -n "$T_MAX" ] || unset T_MAX

ids=()
if [ -n "${IDS:-}" ]; then
  read -r -a ids <<< "$IDS"
else
  while read -r _ id; do ids+=("$id"); done < <(
    for d in "$RUNS_DIR"/*/; do
      f=$(ls "$d"fields/field*.fld 2>/dev/null | head -n 1)
      [ -n "$f" ] && echo "$(stat -c %s "$f") $(basename "$d")"
    done | sort -n)
fi
echo "twopoint-all: ${#ids[@]} runs from $RUNS_DIR into $OUTDIR, t >= $T_MIN, ${SLURM_CPUS_PER_TASK:-1} threads, node $(hostname) ($(uname -m)), $(date)"

done_n=0; skip_n=0; failed=()
for id in "${ids[@]}"; do
  run=$RUNS_DIR/$id
  out=$OUTDIR/$id.npz
  if [ -s "$out" ]; then
    echo "--- $id: $out exists, skipped"; skip_n=$((skip_n + 1)); continue
  fi
  if [ ! -f "$run/hst.in" ]; then
    echo "--- $id: no hst.in in $run"; failed+=("$id"); continue
  fi
  echo "=== $id  $(date +%T)"
  t0=$SECONDS
  if RUN_DIR=$run OUT=$OUTDIR/$id.part.npz bash "$ROOT/post/python/twopoint.sbatch"; then
    mv "$OUTDIR/$id.part.npz" "$out"
    echo "=== $id: done in $((SECONDS - t0)) s  ($(du -h "$out" | cut -f1))"
    done_n=$((done_n + 1))
  else
    rm -f "$OUTDIR/$id.part.npz"
    echo "=== $id: FAILED after $((SECONDS - t0)) s"
    failed+=("$id")
  fi
done
echo "twopoint-all: ${done_n} computed, ${skip_n} skipped (already there), ${#failed[@]} failed${failed[*]:+: ${failed[*]}}   $(date)"
[ ${#failed[@]} -eq 0 ]
