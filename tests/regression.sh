#!/bin/bash
# Regression against the reference fields in tests/reference/.
#   tests/regression.sh [build-cpu|build-gpu] [nranks] [npy] [--update]
# Runs each deck of DECKS for its 50 steps and compares the final field with
# the stored reference at 1e-10 relative (CPU and GPU builds differ by
# ~1e-14).  npy > 1 puts that many y slabs into the deck.  --update rewrites the references from this build: do that
# only on purpose, after a change that is meant to alter the numbers.  An entry of DECKS is `deck` (reference tests/reference/deck.fld)
# or `deck:reference` (another reference: small_prod_2d and small_prod_non2d, whose weights are those of small_prod, must give its field).
set -u
here=$(cd "$(dirname "$0")/.." && pwd)
build=${1:-build-cpu}; np=${2:-1}; npy=1; update=
for a in "${@:3}"; do
  if [ "$a" = "--update" ]; then update=--update; else npy=$a; fi
done
DECKS="small small_s2x small_stokes small_prod small_split small_split_lu0 small_split_orr0 small_prod_2d:small_prod small_prod_non2d:small_prod small_orrset_2d small_orrset_non2d"
status=0
for entry in $DECKS; do
  d=${entry%%:*}; ref=${entry##*:}
  work=$(mktemp -d); sed "s/&mesh /\&mesh npy = $npy, /" "$here/tests/decks/$d.in" > "$work/hst.in"
  ( cd "$work" && mpirun -np "$np" "$here/$build/hst" hst.in > run.log 2>&1 ) || { echo "$d: run failed"; status=1; continue; }
  if [ "$update" = "--update" ]; then
    [ "$ref" = "$d" ] && { cp "$work/Dati.cart.out" "$here/tests/reference/$d.fld"; echo "$d: reference updated"; } || echo "$d: uses the reference of $ref (not rewritten)"
  else
    echo "--- $d"
    python3 "$here/tests/compare_fields.py" "$work/Dati.cart.out" "$here/tests/reference/$ref.fld" 1e-10 | tail -2
    [ "${PIPESTATUS[0]}" -eq 0 ] || status=1
  fi
  rm -rf "$work"
done
[ $status -eq 0 ] && echo "REGRESSION OK" || echo "REGRESSION FAILED"
exit $status
