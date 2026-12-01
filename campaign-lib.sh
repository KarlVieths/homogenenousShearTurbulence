# Shared by build.sh and run_campaign.sh (sourced; nothing to edit here, the settings are in campaign.conf).

LEAK_FIX=f4f2e69        # the device-memory leak of transpose_tile_kernel: a binary without it leaks 8-13 GiB per run

lib_root() { cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd; }
ROOT=$(lib_root)
# shellcheck disable=SC1091
. "$ROOT/campaign.conf"

# partition name -> device (the build directory build-gpu-<device>)
device_of() { case $1 in *h100*) echo h100;; *h200*) echo h200;; *b200*) echo b200;; *) echo "";; esac; }

# the devices of PARTITIONS, once each, in order; exits 2 on a partition it cannot map
devices_of_partitions() {
  local p d seen=" "
  for p in ${PARTITIONS//,/ }; do
    d=$(device_of "$p")
    [ -n "$d" ] || { echo "campaign.conf: partition '$p' is not a GPU partition of h100, h200 or b200" >&2; return 2; }
    case $seen in *" $d "*) ;; *) seen="$seen$d "; echo "$d";; esac
  done
}

# the partition of PARTITIONS for one device (the first that names it)
partition_of() {
  local p
  for p in ${PARTITIONS//,/ }; do [ "$(device_of "$p")" = "$1" ] && { echo "$p"; return; }; done
}

# commit_has_fix <commit>: true if the device-memory fix is in it
commit_has_fix() { git -C "$ROOT" merge-base --is-ancestor "$LEAK_FIX" "$1" 2>/dev/null; }
