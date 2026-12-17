#!/usr/bin/env bash
# Queue the robustness campaign on HoreKA2: stage 0 (the seed ensemble), stage 0b (the baseline box again at 0, 7.5, 15 and 45 degrees),
# stages 1a to 3b (41 runs) and stage 5 (5a-5d, the lower limits of the box, 44 runs; ./run_limits.sh queues only those).  Run it on a login node
# after ./build.sh.  It checks everything it can, copies the two campaign folders to the workspace, shows the plan (jobs, time
# limits, node-hours), asks once, and submits.  Settings: campaign.conf.
#
#   ./run_campaign.sh              the whole campaign
#   ./run_campaign.sh --dry-run    the plan and the checks only, nothing is submitted
#   ./run_campaign.sh --yes        without the question (for  ./build.sh && ./run_campaign.sh --yes)
#   ./run_campaign.sh --stages 0   only these stages (0 0b 1a 1b 1c 1d 1e 2 3a 3b 5a 5b 5c 5d, comma-separated), e.g. to look at stage 0 first;
#                                  0 and 0b need no gate and may be queued together
#   ./run_campaign.sh --status     the state of every run and of the queue
#   ./run_campaign.sh --test       the 8-minute tests (stage 0, and one run of each kind of grid for s/step and memory) instead
#   ./run_campaign.sh --again      also retry the runs marked FAILED
#
# It is safe to run again at any time, and that is the way to repair a campaign: a run is submitted only if it is neither
# finished nor stopped nor in a pending or running job.  A run whose job died (node failure, cancelled, a continuation that
# could not be submitted) resumes from its restart file.  A run that crashed is marked FAILED and left alone until --again.
# What it cannot do for you: the analysis of stage 0 (seeds per point) and stage 1 (adopted box) that the plan puts
# between the stages; run all stages at once only if you accept the baseline values (it says so and asks).
set -uo pipefail
ROOT=$(cd "$(dirname "$(readlink -f "$0")")" && pwd)
cd "$ROOT" || exit 1
# shellcheck disable=SC1091
. "$ROOT/campaign-lib.sh"

ALL_STAGES=0,0b,1a,1b,1c,1d,1e,2,3a,3b,5a,5b,5c,5d      # stage 4 (two nodes) has its own submit_2node.py
STAGES=$ALL_STAGES; DRY=0; YES=0; STATUS=0; TEST=0; AGAIN=0
while [ $# -gt 0 ]; do
  case $1 in
    --dry-run) DRY=1;; --yes|-y) YES=1;; --status) STATUS=1;; --test) TEST=1;; --again) AGAIN=1;;
    --stages) shift; STAGES=${1:-};;
    -h|--help) sed -n '2,19p' "$0"; exit 0;;
    *) echo "unknown argument '$1' (see ./run_campaign.sh --help)"; exit 2;;
  esac; shift
done
for s in ${STAGES//,/ }; do
  case ",$ALL_STAGES," in *",$s,"*) ;; *) echo "unknown stage '$s' (stages: $ALL_STAGES)"; exit 2;; esac
done

bad=0; warn=0
fail() { echo "  PROBLEM: $*"; bad=$((bad + 1)); }
note() { echo "  note:    $*"; warn=$((warn + 1)); }

echo "campaign: account ${HST_ACCOUNT:-?}, partitions $PARTITIONS, speed $SPEED, pack $PACK, stage 3b: $([ "$GPUS_3B" = 1 ] && echo 'one GPU per run' || echo "$GPUS_3B"); stages $STAGES"

# ---------------------------------------------------------------- tools and the account
command -v python3 >/dev/null 2>&1 || fail "no python3"
[ -n "${HST_ACCOUNT:-}" ] || fail "no account: HST_ACCOUNT in campaign.conf"
if ! command -v sbatch >/dev/null 2>&1; then
  [ $DRY = 1 ] && note "no sbatch here: the queue is not checked" || fail "no sbatch here: run this on a HoreKA2 login node"
fi
devices=$(devices_of_partitions) || exit 2

# ---------------------------------------------------------------- where the output goes
if [ -n "$CAMPAIGN_DIR" ]; then
  DEST=$CAMPAIGN_DIR
elif DEST=$(ws_find "$WORKSPACE_NAME" 2>/dev/null) && [ -n "$DEST" ]; then
  :
else
  DEST=
  fail "no workspace '$WORKSPACE_NAME' (ws_find): ws_allocate $WORKSPACE_NAME 60, or WORKSPACE_NAME / CAMPAIGN_DIR in campaign.conf"
fi
RB=$DEST/square_robustness; SE=$DEST/square_seed_ensemble

# ---------------------------------------------------------------- the binaries (not for --status)
if [ $STATUS = 0 ]; then
  if ! commit_has_fix HEAD; then fail "this checkout lacks the device-memory fix $LEAK_FIX: git pull"; fi
  for d in $devices; do
    b=$ROOT/build-gpu-$d
    if [ ! -x "$b/hst" ]; then fail "no binary for $d: ./build.sh"; continue; fi
    if [ ! -f "$b/BUILD_INFO" ]; then fail "$b has no BUILD_INFO (built by hand; it may leak device memory): ./build.sh $d"; continue; fi
    c=$(sed -n 's/^commit: *\([0-9a-f]*\) .*/\1/p' "$b/BUILD_INFO")
    if [ -z "$c" ] || ! git cat-file -e "$c" 2>/dev/null; then note "$d: built from a commit this checkout does not know ($c)"
    elif ! commit_has_fix "$c"; then fail "$d: built from $c, before the device-memory fix $LEAK_FIX: ./build.sh $d"
    elif ! git diff --quiet "$c" HEAD -- src Makefile env 2>/dev/null; then note "$d: built from $c, src/, Makefile or env/ changed since (./build.sh $d to rebuild)"; fi
    grep -q '^status: *ok' "$b/BUILD_INFO" || note "$d: the build was not tested on a GPU ($(sed -n 's/^status: *//p' "$b/BUILD_INFO"))"
    grep -q DIRTY "$b/BUILD_INFO" && note "$d: built from uncommitted changes"
  done
fi

# ---------------------------------------------------------------- the campaign folders on the workspace
sync_folders() {
  local c src dst
  for c in square_seed_ensemble square_robustness; do
    src=$ROOT/campaigns/$c; dst=$DEST/$c
    [ "$(readlink -f "$src")" = "$(readlink -f "$dst")" ] && continue
    mkdir -p "$dst/logs" "$dst/runs"
    if command -v rsync >/dev/null 2>&1; then
      # scripts, templates, documents: always; the generated manifest and the decks (the job script edits them): only if missing
      rsync -a --exclude 'runs/' --exclude 'logs/' --exclude 'test/' --exclude '__pycache__/' --exclude 'manifest.csv' "$src/" "$dst/"
      [ -e "$dst/manifest.csv" ] || { [ ! -e "$src/manifest.csv" ] || cp "$src/manifest.csv" "$dst/manifest.csv"; }
      rsync -a --ignore-existing "$src/runs/" "$dst/runs/"
    else
      cp -a -n "$src/." "$dst/" 2>/dev/null
    fi
    if [ -e "$src/manifest.csv" ] && ! cmp -s "$src/manifest.csv" "$dst/manifest.csv"; then
      # a repository manifest that only adds rows (and columns) to the workspace's (stage 0b, 3a runs, replicates) is taken; any other difference is kept and reported
      if python3 -c 'import csv, sys; n = list(csv.DictReader(open(sys.argv[1]))); o = list(csv.DictReader(open(sys.argv[2]))); sys.exit(0 if len(n) > len(o) and all({k: n[i][k] for k in o[i]} == o[i] for i in range(len(o))) else 1)' "$src/manifest.csv" "$dst/manifest.csv"; then
        cp "$src/manifest.csv" "$dst/manifest.csv"
        note "$c: the manifest on the workspace was extended with the repository's new rows (the rows already there are unchanged)"
      else
        note "$c: the manifest on the workspace differs from the repository's (kept: regenerated with make_manifest.py?)"
      fi
    fi
  done
}

if [ -n "$DEST" ]; then
  if [ $STATUS = 0 ] && [ $bad = 0 ]; then
    # two calls at the same time could both submit the same run: one at a time
    if command -v flock >/dev/null 2>&1 && mkdir -p "$DEST" && exec 9>"$DEST/.run_campaign.lock"; then
      flock -n 9 || fail "another run_campaign.sh is running (lock $DEST/.run_campaign.lock)"
    fi
  fi
  [ $bad = 0 ] && { sync_folders; [ -d "$RB/runs" ] || fail "no $RB/runs after the copy"; }
fi

# ---------------------------------------------------------------- the decks
if [ $STATUS = 0 ] && [ $bad = 0 ]; then
  out=$(cd "$RB" && python3 check.py 2>&1) || { echo "$out" | sed 's/^/    /'; fail "check.py: the decks disagree with the manifest or the seed ensemble (above)"; }
  out=$(cd "$SE" && ./check.sh decks 2>&1) || { echo "$out" | tail -5 | sed 's/^/    /'; fail "seed ensemble: check.sh decks (above)"; }
fi
if [ $bad -gt 0 ]; then
  echo "$bad problem(s): nothing submitted."
  exit 1
fi

export HST_ROOT=$ROOT HST_ACCOUNT HST_MAIL_USER=$MAIL_USER HST_MAIL_TYPE=$MAIL_TYPE
common=(--account "$HST_ACCOUNT" --partition "$PARTITIONS" --speed "$SPEED")
case $GPUS_3B in 1) common+=(--gpus-for 3b=1);; manifest) ;; *) echo "campaign.conf: GPUS_3B is '$GPUS_3B', not 1 or manifest"; exit 2;; esac
[ "$PACK" = gpu ] && common+=(--pack 1 --exact-gpus)
[ $AGAIN = 1 ] && common+=(--again)
[ -n "$MAIL_USER" ] || unset HST_MAIL_USER

# ---------------------------------------------------------------- status
if [ $STATUS = 1 ]; then
  cd "$RB" && python3 status.py --summary
  echo; echo "queue:"; squeue -u "${USER:-$(id -un)}" -o '%.10i %.12j %.9T %.10M %.10l %R' 2>/dev/null | head -40
  echo; echo "per run: cd $RB && ./status.py"
  exit 0
fi

# ---------------------------------------------------------------- the 8-minute tests
if [ $TEST = 1 ]; then
  export HST_TEST_PARTITION=${TEST_PARTITION:-${PARTITIONS%%,*}}
  cd "$RB" || exit 1
  only5=1; for s in ${STAGES//,/ }; do case $s in 5a|5b|5c|5d) ;; *) only5=0;; esac; done
  if [ $only5 = 1 ]; then
    # stage 5 alone (./run_limits.sh --test): the smallest horizontal box, the thinnest box, the narrowest in z and the Re_c = 6000 grid
    python3 submit.py "${common[@]}" --ids 5a-H1-s1-t00 5b-Y05-s1-t00 5c-Z1-s1-t00 5d-H3-Rc6000-s1-t00 --test || exit 1
  else
    python3 submit.py "${common[@]}" --stages 0 --test || exit 1
    python3 submit.py "${common[@]}" --ids 1a-H9-t00 1c-R-t00 1e-B-res-t30 3b-H45-Rc6000-t00 --test || exit 1
  fi
  if [ $only5 = 1 ]; then
    cat <<EOF

When the jobs are through (squeue -u \$USER), in $RB:
  python3 status.py --base test ; python3 status.py --mem       s/step, q2 (a first q2 of 0.11-0.12), GPU memory of the four runs
  grep -E "ranks =|written in|end of run|rror" test/*/run-*.log
  then  ./run_limits.sh  queues the 44 runs (README, 'Stage 5')
EOF
  else
    cat <<EOF

When the jobs are through (squeue -u \$USER):
  cd $SE && ./check.sh logs test            four distinct seeds, a first q2 of about 0.116 in all four
  cd $RB && ./status.py --base test ; ./status.py --mem
  README step 1.6 turns the s/step into SPEED (campaign.conf)
EOF
  fi
  exit 0
fi

# ---------------------------------------------------------------- the plan
first=; rest=; for s in ${STAGES//,/ }; do case $s in 0|0b) first="$first,$s";; *) rest="$rest,$s";; esac; done; first=${first#,}; rest=${rest#,}
gated=; case ",$STAGES," in *,0,*) [ -n "$rest" ] && gated=1;; esac       # stage 0b needs neither gate: only stage 0 with later stages asks
needs_acks=stage0
for s in ${rest//,/ }; do case $s in 1d|2|3a|3b) needs_acks=stage0,stage1;; esac; done
[ -n "$rest" ] && case ",$rest," in *,3b,*) [ "$GPUS_3B" = manifest ] && needs_acks=$needs_acks,nccl;; esac

groups=()
[ -n "$first" ] && groups+=("$first")
[ -n "$rest" ] && groups+=("$rest")

cd "$RB" || exit 1
echo
echo "================ plan (nothing is submitted yet) ================"
njobs=0; nruns=0
for g in "${groups[@]}"; do
  out=$(python3 submit.py "${common[@]}" --stages "$g" --ack "$needs_acks" --dry-run 2>&1); rc=$?
  echo "--- stage(s) $g"
  echo "$out" | grep -v '^RUNS=\|^$\|^squeue\|^  (the documentation'
  [ $rc = 0 ] || { echo "the plan failed: nothing submitted."; exit 1; }
  l=$(echo "$out" | sed -n 's/^\([0-9]*\) runs in \([0-9]*\) jobs.*/\1 \2/p' | head -1)
  [ -n "$l" ] || l="0 0"                      # a group with nothing left to submit prints no such line
  nruns=$((nruns + ${l%% *})); njobs=$((njobs + ${l##* }))
done
echo
echo "queue: $nruns runs in $njobs jobs"
[ "$nruns" -gt 0 ] 2>/dev/null || { echo "nothing to submit: every run of these stages is finished, stopped, failed or already queued."; exit 0; }

if [ $DRY = 1 ]; then
  [ $warn -gt 0 ] && echo "($warn note(s) above)"
  echo "dry run: nothing submitted."; exit 0
fi

# ---------------------------------------------------------------- the question
if [ $YES = 0 ]; then
  [ -t 0 ] || { echo "not a terminal: add --yes to submit"; exit 1; }
  echo
  if [ -n "$gated" ]; then
    cat <<EOF
This queues the later stages together with stage 0, so they start before stage 0 has been analysed (seeds per point, the
factor R) and, for stages 1d, 2, 3a, 3b, before stage 1 has been reviewed (the adopted box).  They run on the baseline values
of the manifest.  If you want to look first:  ./run_campaign.sh --stages 0  now and the rest after the analysis.
EOF
  fi
  [ "$GPUS_3B" = manifest ] && [ -n "$rest" ] && echo "Stage 3b on four GPUs uses the NCCL build, which is untested on HoreKA2 with the filter (README, 'nccl')."
  cat <<EOF
Not checked by this script: the values of the decks against your in-progress square-box deck (README step 1.5) and the billing
unit (PACK=$PACK; README, "Billing").
EOF
  read -r -p "Submit $njobs jobs ($nruns runs) to $PARTITIONS with account $HST_ACCOUNT? [y/N] " ans
  case $ans in y|Y|yes|YES) ;; *) echo "not submitted."; exit 1;; esac
fi

# ---------------------------------------------------------------- submit
rc=0
for g in "${groups[@]}"; do
  out=$(python3 submit.py "${common[@]}" --stages "$g" --ack "$needs_acks" 2>&1) || { rc=1; echo "$out" | tail -n 15; continue; }
  echo "$out" | grep -E '^(submitted|skip|resume|nothing|sbatch failed)'
done
echo
if [ $rc = 0 ]; then
  echo "queued.  Nothing needs you until the jobs have run.  Look at it with:"
else
  echo "some jobs could not be submitted (above): run ./run_campaign.sh again, it submits what is missing.  Look at it with:"
fi
cat <<EOF
  ./run_campaign.sh --status        states of all runs and the queue
  ./run_campaign.sh                 again at any time: only runs that are neither finished nor queued are submitted
  squeue -u \$USER ; cd $RB && ./status.py --mem      (an hour into the first job: GPU memory flat?)
output:   $SE/runs/   $RB/runs/      (no backup on the workspace: copy statistics/ and the analyses to \$PROJECT)
analysis: README (campaigns/square_robustness), 'Step 2' and 'Step 3'
EOF
exit $rc
