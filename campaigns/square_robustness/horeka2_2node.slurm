#!/bin/bash
# HoreKA2: ONE run on several nodes (default two nodes of four GPUs: 8 ranks).  The ranks form one y slab per node, the four x-z pencils of a slab
# are the four GPUs of the node, so that every alltoall stays on NVLink and only the ghost rows and the reduced systems of the line solver
# cross the network (src/hst_mpi.f90; FINDINGS.md has the two-node A100 benchmarks: 1024^3 on 8 GPUs 1.007 s/step, the y exchange 2.5 % of it).
# The multi-node counterpart of horeka2_runs.slurm (stage 4 of the campaign, README "Stage 4"); submit it with submit_2node.py, which supplies the
# account, partition, number of nodes, time limit and the run.  Not tested on HoreKA2 (stub Slurm only), NCCL across nodes of the B200 partition neither.
#
# What it does for the run directory $RUN (relative to the submit directory), like horeka2_runs.slurm:
#   * checks that the deck's mesh fits the ranks (nx+1 and the dealiased z size divisible by the GPUs of a node, ny divisible by the number of nodes,
#     at least 8 rows per slab) and that every node has its GPUs, CUDA that initialises and the same CPU architecture;
#   * sets npy = <number of nodes> in the deck (explicit: with npy = 0 a grid that does not fit would silently run as 8 x-z pencils across the
#     nodes, three times slower in the A100 benchmark; an explicit npy that does not fit aborts the code);
#   * wall_max in the deck = job time limit - MARGIN, so that the run stops and writes its restart file Dati.cart.out before Slurm kills the job;
#   * if Dati.cart.out exists, time_from_restart = .true. (the run resumes); the log of this job is run-<jobid>.log in the run directory;
#   * at the end the run is marked DONE (t_max reached), INCOMPLETE (stopped by wall_max), STOPPED (see STOP) or FAILED by an empty file of that name;
#   * an INCOMPLETE run is resubmitted by this script (same nodes, same limit), up to MAXSEG jobs in a chain.  scancel the pending job to stop the chain;
#   * ACTIVE_JOB in the run directory holds the id of the job that runs there (a second job in the directory would corrupt it);
#   * the job's Slurm comment is "hst:<run>" (set by submit_2node.py, passed on to the chained job), as for the other jobs;
#   * STOP: `touch runs/<id>/STOP` ends the run within a minute (SIGTERM to its mpirun, the last Dati.cart.out, up to dt_save = 100 old, stays).
#
# Variables (environment, normally set by submit_2node.py):
#   RUN        required, the run directory (e.g. runs/4-H45-Rc30000-t00)
#   HST_ROOT   repository with env/horeka2.sh and the builds (default $HOME/hst)
#   EXE        the binary; default $HST_ROOT/build-gpu-<device>/hst, the device (h100, h200, b200) from the GPU's name
#   MARGIN     seconds before the limit at which the run stops (default 900: the restart file of the 703 x 926 x 1052 grid is 66 GB)
#   MAXSEG     maximum number of chained jobs (default 12), SEG the current one
#   STOP_POLL  seconds between looks for the STOP file (default 60)
#   MEMLOG     seconds between samples of the GPU memory in use (default 600, 0 = off): logs/gpumem-<jobid>.log, one line per sample
#              'elapsed_s gpu0=<MiB> ... gpu7=<MiB>' (node k has gpu4k ... gpu4k+3); flat lines = no device-memory leak (./status.py --mem)
#   GPN        GPUs per node (default: what nvidia-smi lists)
#   LAUNCH     how the run is started (default "mpirun --map-by ppr:$GPN:node --bind-to none -np <ranks>": the ranks of a node consecutive, as npy > 1 needs)
#   NCCL_*     reach the run (NCCL_DEBUG defaults to WARN); NCCL_NET_GDR_LEVEL=SYS lets NCCL use GPUDirect RDMA for GPUs not next to the adapter
#
#SBATCH --job-name=hst-rob4
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=4
#SBATCH --gres=gpu:4
#SBATCH --cpus-per-task=8
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x-%j.out

CAMP=$SLURM_SUBMIT_DIR
HST_ROOT=${HST_ROOT:-$HOME/hst}
MARGIN=${MARGIN:-900}
MAXSEG=${MAXSEG:-12}
SEG=${SEG:-1}
[ -z "$RUN" ] && { echo "RUN must be set (use submit_2node.py)"; exit 1; }
d=$CAMP/$RUN
NNODES=${SLURM_NNODES:-1}
export NCCL_DEBUG=${NCCL_DEBUG:-WARN}

# The environment.  On the GPU node the architecture is detected with nvidia-smi.
source $HST_ROOT/env/horeka2.sh gpu || { echo "env/horeka2.sh failed"; exit 1; }
GPN=${GPN:-$(nvidia-smi -L | wc -l)}
NRANKS=$((NNODES*GPN))
LAUNCH=${LAUNCH-mpirun --map-by ppr:$GPN:node --bind-to none -np $NRANKS}
if [ -z "$EXE" ]; then
  gname=$(nvidia-smi --query-gpu=name --format=csv,noheader | head -n1 | tr 'A-Z' 'a-z')
  case "$gname" in *h200*) dev=h200;; *h100*) dev=h100;; *b200*) dev=b200;; *) dev=;; esac
  [ -z "$dev" ] && case "$GPU_ARCH" in cc90) dev=h100;; cc100) dev=b200;; esac
  [ -x $HST_ROOT/build-gpu-$dev/hst ] || { [ "$GPU_ARCH" = cc90 ] && dev=h100; }
  [ -n "$dev" ] || { echo "GPU '$gname' ($GPU_ARCH): no binary known, set EXE"; exit 1; }
  EXE=$HST_ROOT/build-gpu-$dev/hst
fi
[ -x "$EXE" ] || { echo "binary $EXE not found (build it with compile-horeka2.sh)"; exit 1; }
# the binary must be built for this node's CPU architecture: the B200 nodes are ARM (Grace), the H100 and H200 nodes x86-64
if command -v file >/dev/null 2>&1; then
  ftype=$(file -L -b "$EXE")
  case "$ftype" in
    *ELF*) case "$(uname -m):$ftype" in
             x86_64:*x86-64*|aarch64:*aarch64*) ;;
             *) echo "binary $EXE is not for this node ($(uname -m)): ${ftype:0:90}"
                echo "build it on this architecture: ./compile-horeka2.sh <device> in the repository builds it on a node of that kind"; exit 1;;
           esac;;
  esac
fi

# Pre-flight on every node: GPUs listed, CUDA initialises (nvidia-smi can list GPUs that CUDA cannot use), the same CPU architecture.
nva=$NVHPC_ROOT/compilers/bin/nvaccelinfo
mkdir -p $CAMP/logs
pre=$CAMP/logs/preflight-$SLURM_JOB_ID.sh
cat > $pre <<EOF
#!/bin/bash
st=ok
if [ -x "$nva" ] && ! "$nva" 2>&1 | grep -q "Device Number"; then st=nocuda; fi
echo "\$(hostname) \$(uname -m) \$(nvidia-smi -L | wc -l) \$st"
EOF
nodes_out=$(srun --nodes=$NNODES --ntasks-per-node=1 bash $pre 2>&1)
rm -f $pre
echo "$nodes_out" | sed 's/^/node: /'
echo "$nodes_out" | grep -q ' nocuda$' && { echo "CUDA does not initialise on a node ($(echo "$nodes_out" | grep ' nocuda$' | cut -d' ' -f1 | paste -sd' ')): report it to the cluster support and resubmit with SBATCH_EXCLUDE=<node> in the environment."; exit 1; }
[ "$(echo "$nodes_out" | awk 'NF == 4 {print $2}' | sort -u | wc -l)" = 1 ] || { echo "the nodes have different CPU architectures"; exit 1; }
[ "$(echo "$nodes_out" | awk -v g=$GPN 'NF == 4 && $3 >= g' | wc -l)" = "$NNODES" ] || { echo "not every one of the $NNODES nodes lists $GPN GPUs"; exit 1; }

# the mesh against the ranks (src/hst_mpi.f90: npxz = GPUs of a node must divide nx+1 and nzd, npy = nodes must divide ny, at least 8 rows per slab)
[ -f $d/hst.in ] || { echo "no deck $d/hst.in"; exit 1; }
read -r nx ny nz <<< "$(sed -n 's/^ *nx *= *\([0-9]*\), *ny *= *\([0-9]*\), *nz *= *\([0-9]*\).*/\1 \2 \3/p' $d/hst.in)"
[ -n "$nz" ] || { echo "$d/hst.in has no 'nx = .., ny = .., nz = ..' line"; exit 1; }
nzd=$((3*nz))
while :; do m=$nzd; while [ $((m % 2)) -eq 0 ]; do m=$((m/2)); done; { [ $m -eq 1 ] || [ $m -eq 3 ]; } && break; nzd=$((nzd + 1)); done
if [ $(((nx + 1) % GPN)) -ne 0 ] || [ $((nzd % GPN)) -ne 0 ] || [ $((ny % NNODES)) -ne 0 ] || [ $((ny / NNODES)) -lt 8 ]; then
  echo "the mesh nx = $nx, ny = $ny, nz = $nz (nzd = $nzd) does not fit $NNODES nodes of $GPN GPUs: nx+1 and nzd must be divisible by $GPN, ny by $NNODES (at least 8 rows per slab)"; exit 1
fi

# the time limit of this job in seconds ([D-]HH:MM:SS from squeue)
limit=$(squeue -h -j $SLURM_JOB_ID -o %l)
days=0; case "$limit" in *-*) days=${limit%%-*}; limit=${limit#*-};; esac
IFS=: read -r h m s <<< "$limit"; [ -z "$s" ] && { s=$m; m=$h; h=0; }
wall=$((days*86400 + 10#$h*3600 + 10#$m*60 + 10#$s - MARGIN))
nodelist=$(scontrol show hostnames "$SLURM_JOB_NODELIST" 2>/dev/null | paste -sd' '); nodelist=${nodelist:-$(hostname)}
echo "job $SLURM_JOB_ID (segment $SEG) on $nodelist, $NNODES nodes x $GPN GPUs = $NRANKS ranks ($GPU_ARCH), limit $(squeue -h -j $SLURM_JOB_ID -o %l), wall_max = $wall s"
echo "run $RUN: grid $nx x $ny x $nz (nzd $nzd), $NNODES y slabs of $((ny / NNODES)) rows, $GPN x-z pencils each"
echo "binary $EXE"
[ -f "$(dirname $EXE)/BUILD_INFO" ] && sed -n 's/^commit: *//p;s/^built: *//p' "$(dirname $EXE)/BUILD_INFO" | sed 's/^/  build: /'

log=run-$SLURM_JOB_ID.log
if [ -f $d/DONE ]; then echo "skip   $RUN (DONE)"; exit 0; fi
if [ -f $d/STOPPED ]; then echo "skip   $RUN (STOPPED; remove STOP and STOPPED to resume)"; exit 0; fi
if [ -s $d/ACTIVE_JOB ]; then
  other=$(cat $d/ACTIVE_JOB)
  if [ "$other" != "$SLURM_JOB_ID" ] && [ -n "$(squeue -h -j "$other" -o %i 2>/dev/null)" ]; then
    echo "skip   $RUN (job $other is running in it)"; exit 0
  fi
fi
sed -i "s/wall_max = [0-9.eE+-]*/wall_max = $wall/" $d/hst.in
grep -q "wall_max = $wall" $d/hst.in || { echo "$d/hst.in has no 'wall_max = <value>'"; exit 1; }
sed -i "s/^\( *npy *= *\)[0-9]*/\1$NNODES/" $d/hst.in
grep -q "^ *npy = $NNODES\b" $d/hst.in || { echo "$d/hst.in has no 'npy = <value>' line"; exit 1; }
if [ -f $d/Dati.cart.out ]; then
  sed -i -e 's/time_from_restart = \.false\./time_from_restart = .true./' \
         -e "s/restart_file = '[^']*'/restart_file = 'Dati.cart.out'/" $d/hst.in
  echo "resume $RUN ($(stat -c %y $d/Dati.cart.out | cut -c1-19))"
else
  echo "start  $RUN"
fi
rm -f $d/INCOMPLETE $d/FAILED
echo $SLURM_JOB_ID > $d/ACTIVE_JOB
[ -f "$(dirname $EXE)/BUILD_INFO" ] && cp "$(dirname $EXE)/BUILD_INFO" $d/BUILD_INFO     # the commit and node of the binary of this run
# exec: the subshell becomes the launcher, so its pid is the one the STOP watcher signals
( cd $d && exec $LAUNCH $EXE hst.in > $log 2>&1 ) &
pid=$!

# the STOP file: end the run
watch() {
  while sleep ${STOP_POLL:-60}; do
    if [ -f $d/STOP ] && kill -0 $pid 2>/dev/null; then
      echo "$(date +%T) STOP file of $RUN: terminating it"; kill -TERM $pid
    fi
  done
}
watch &
wpid=$!
# the memory in use on every GPU of every node (a step on each node next to the run's: --overlap); a failing sample is skipped
sample() {
  srun --overlap --nodes=$NNODES --ntasks-per-node=1 bash -c 'echo "$SLURM_NODEID $(nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits | tr "\n" ";")"' 2>/dev/null |
    sort -n | awk -v t=$SECONDS -v g=$GPN '{ n = $1; $1 = ""; k = split($0, a, ";"); for (i = 1; i < k; i++) { split(a[i], b, /, */); line = line sprintf(" gpu%d=%s", n*g + b[1], b[2]) } } END { if (line != "") print t line }'
}
mpid=
if [ "${MEMLOG:-600}" -gt 0 ] 2>/dev/null; then
  ( sleep 120; while :; do
      sample >> $CAMP/logs/gpumem-$SLURM_JOB_ID.log
      sleep ${MEMLOG:-600}
    done ) &
  mpid=$!
fi
wait $pid
kill $wpid $mpid 2>/dev/null

# classify the run
rm -f $d/ACTIVE_JOB
tmax=$(sed -n 's/^ *t_max *= *\([0-9.eE+-]*\).*/\1/p' $d/hst.in)
tend=$(sed -n 's/.*end of run at time *\([0-9.eE+-]*\) after.*/\1/p' $d/$log)
sps=$(grep -o '[0-9.]* s/step' $d/$log | tail -1)
incomplete=
if [ -f $d/STOP ] && [ -z "$tend" ]; then
  touch $d/STOPPED;    echo "STOPPED    $RUN (by its STOP file, last restart file kept)"
elif [ -n "$tend" ] && awk -v a="$tend" -v b="$tmax" 'BEGIN{exit !(a >= b - 0.01)}'; then
  touch $d/DONE;       echo "done       $RUN (t = $tend, $sps)"
elif grep -q "wall-clock limit" $d/$log; then
  touch $d/INCOMPLETE; echo "INCOMPLETE $RUN (t = $tend of $tmax, $sps)"; incomplete=1
else
  touch $d/FAILED;     echo "FAILED     $RUN (end time '$tend')"; tail -5 $d/$log
fi
grep -m1 "ranks =" $d/$log | sed 's/^/  /'

# chain: the wall-clock limit stopped the run
if [ -n "$incomplete" ]; then
  if [ $SEG -ge $MAXSEG ]; then echo "MAXSEG = $MAXSEG segments reached: no resubmission"; exit 1; fi
  cd $CAMP
  gres=$(squeue -h -j $SLURM_JOB_ID -o %b | sed 's#^gres[/:]##'); [ -n "$gres" ] || gres=gpu:$GPN
  kind=$(squeue -h -j $SLURM_JOB_ID -o %k | sed -n 's/^\(hst[a-z-]*\):.*/\1/p'); kind=${kind:-hst}
  mail=(); [ -n "${HST_MAIL_USER:-}" ] && mail=(--mail-user=$HST_MAIL_USER --mail-type=${HST_MAIL_TYPE:-FAIL})
  next=$(RUN=$RUN SEG=$((SEG+1)) sbatch --parsable --export=ALL \
         --job-name=$SLURM_JOB_NAME --account=$SLURM_JOB_ACCOUNT --partition=$SLURM_JOB_PARTITION \
         --nodes=$NNODES --ntasks-per-node=$GPN --gres=$gres --comment="$kind:$(basename $RUN)" "${mail[@]}" \
         --time=$(squeue -h -j $SLURM_JOB_ID -o %l) $CAMP/horeka2_2node.slurm)
  echo "segment $((SEG+1)) submitted as job $next for: $RUN"
fi
