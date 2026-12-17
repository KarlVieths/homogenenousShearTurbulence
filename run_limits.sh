#!/usr/bin/env bash
# Stage 5 of the robustness campaign, the lower limits of the box: 44 single-GPU runs (5a-5d), queued with one command.
# Run it on a HoreKA2 login node (the ARM one: the binary is built for the B200 nodes), in the repository.
#
#   export CAMPAIGN_DIR=<the workspace folder of the campaign>      # required: it is where the output goes (see below)
#   ./run_limits.sh            checks, copies the new decks to the workspace, shows the plan, asks once, submits 44 jobs
#   ./run_limits.sh --test     first: 8-minute tests of four of the runs (smallest box, thinnest box, narrowest in z, Re_c = 6000)
#   ./run_limits.sh --dry-run  the plan and the checks only
#   ./run_limits.sh --yes      without the question;  --again retries runs marked FAILED;  --status counts the runs per stage
#
# It is ./run_campaign.sh --stages 5a,5b,5c,5d with this campaign's settings: gpu-b200, one job per run asking for its one GPU
# (PACK=gpu), SPEED=1.5 (the time limit of a job is the model's est_wall_h/SPEED x 1.25; the small grids run 1.5-3 times faster than the
# model, so the limits are generous on purpose).  Every setting can be overridden from the environment, e.g.  MAIL_USER=me@x.org ./run_limits.sh
# or SPEED=2 ./run_limits.sh .  The binary is the one build.sh made (build-gpu-b200/): nothing to build.  Like run_campaign.sh it is safe
# to run again at any time: only runs that are neither finished nor queued are submitted (a crashed run waits for --again).
#
# CAMPAIGN_DIR has no default on purpose: run_campaign.sh without it falls back to the workspace of campaign.conf (hst-1) and would
# queue its runs there.  Use the workspace of the 2026-12 campaign (its square_robustness/ already holds the other stages' runs).
set -uo pipefail
ROOT=$(cd "$(dirname "$(readlink -f "$0")")" && pwd)
cd "$ROOT" || exit 1
if [ -z "${CAMPAIGN_DIR:-}" ]; then
  echo "CAMPAIGN_DIR is not set: export CAMPAIGN_DIR=<the workspace folder of the campaign, the one that holds square_robustness/>"
  echo "(without it run_campaign.sh would use the workspace of campaign.conf, and the runs would go there)"
  exit 2
fi
[ -d "$CAMPAIGN_DIR" ] || { echo "CAMPAIGN_DIR=$CAMPAIGN_DIR is not a directory"; exit 2; }
export PARTITIONS=${PARTITIONS:-gpu-b200} PACK=${PACK:-gpu} SPEED=${SPEED:-1.5}
case $PARTITIONS in
  *b200*) if [ "$(uname -m)" != aarch64 ] && [ "${ALLOW_X86:-0}" != 1 ]; then
            echo "this is an $(uname -m) login node: submit B200 jobs from the ARM login node (the binary is aarch64; a job inherits the login node's environment)."
            echo "(ALLOW_X86=1 overrides this)"; exit 2
          fi;;
esac
exec ./run_campaign.sh --stages 5a,5b,5c,5d "$@"
