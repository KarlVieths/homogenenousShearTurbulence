#!/usr/bin/env bash
# Build the program for the GPU partitions of campaign.conf, each ON a node of its kind (its compilers, CPU architecture
# and GPU architecture), test it there, and report.  Run it on a login node of HoreKA2, from anywhere.
#
#   ./build.sh                 one binary per partition of PARTITIONS, all at the same time, then waits (10-30 minutes, mostly queue)
#   ./build.sh h100 h200       these devices instead (h100, h200, b200)
#   ./build.sh --status        what is built, from which commit, and whether the source has changed since
#   ./build.sh --no-wait       submit the build jobs and return (build-logs/ and --status show the result)
#   ./build.sh --dev           on the development partitions (1 h limit, one job at a time; H200 has none)
#
# Exit status 0 only if every binary was built and passed its test, so   ./build.sh && ./run_campaign.sh   is safe.
# What each build job does (details: compile-horeka2.sh): checks the node's GPU and CPU, builds into build-gpu-<device>.new,
# runs the repository's small deck for 20 steps on the GPU, writes build-gpu-<device>/BUILD_INFO (commit, node, compiler,
# modules), and only then replaces the old build.  A failed build leaves the old binary alone; logs are in build-logs/.
set -uo pipefail
ROOT=$(cd "$(dirname "$(readlink -f "$0")")" && pwd)
cd "$ROOT" || exit 1
# shellcheck disable=SC1091
. "$ROOT/campaign-lib.sh"

pass=(); devs=()
for a in "$@"; do
  case $a in
    -h|--help) sed -n '2,15p' "$0"; exit 0;;
    --status|--no-wait|--dev) pass+=("$a");;
    h100|h200|b200) devs+=("$a");;
    *) echo "unknown argument '$a' (devices: h100 h200 b200; options: --status --no-wait --dev)"; exit 2;;
  esac
done
if [ ${#devs[@]} -eq 0 ]; then
  mapfile -t devs < <(devices_of_partitions) || exit 2
fi

case " ${pass[*]:-} " in *" --status "*) exec ./compile-horeka2.sh --status;; esac

# --- checks before anything is submitted
problems=0
command -v sbatch >/dev/null 2>&1 || { echo "no sbatch here: run this on a HoreKA2 login node"; problems=1; }
[ -n "${HST_ACCOUNT:-}" ] || { echo "no account: set HST_ACCOUNT in campaign.conf"; problems=1; }
if ! commit_has_fix HEAD; then
  echo "this checkout lacks the device-memory fix $LEAK_FIX (git pull): a binary built from it leaks 8-13 GiB per run"; problems=1
fi
br=$(git rev-parse --abbrev-ref HEAD 2>/dev/null)
[ "$br" = main ] || echo "note: the checkout is on '$br', not main"
[ -z "$(git status --porcelain -- src Makefile env 2>/dev/null)" ] || echo "note: uncommitted changes in src/, Makefile or env/: the build is marked DIRTY in its BUILD_INFO"
[ $problems = 0 ] || exit 1

# --- the partitions of campaign.conf for compile-horeka2.sh
export HST_ACCOUNT
for d in "${devs[@]}"; do
  p=$(partition_of "$d")
  [ -n "$p" ] || continue
  case $d in h100) export HST_PARTITION_H100=$p;; h200) export HST_PARTITION_H200=$p;; b200) export HST_PARTITION_B200=$p;; esac
done

echo "building ${devs[*]} from $(git rev-parse --short HEAD) ($br) for account $HST_ACCOUNT"
./compile-horeka2.sh ${pass[@]+"${pass[@]}"} "${devs[@]}"
rc=$?
echo
./compile-horeka2.sh --status
if [ $rc = 0 ]; then
  case " ${pass[*]:-} " in *" --no-wait "*) echo "submitted; when the jobs are through: ./build.sh --status";; *) echo "built: ./run_campaign.sh next";; esac
else
  echo "FAILED (see above and build-logs/); nothing was replaced by a failed build"
fi
exit $rc
