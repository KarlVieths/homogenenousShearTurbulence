# Orr transfer in the 2D modes only / in all the other columns (no-orr-row, no-orr-rest)

Question: does the deficit of the run without the Orr transfer (no-orr-long) come through the 2D modes
(`kz = 0`, `kx /= 0`)?  Two more runs, from the deck of no-orr-long with one line added
(`prod_orr_set`, [doc.production/selective_lu_orr.md](../../doc.production/selective_lu_orr.md), section 10):

| run | `&production` | no Orr transfer in |
| --- | --- | --- |
| no-orr-long (exists) | `prod_orr = 0` | every column |
| **no-orr-row** | `prod_orr = 0, prod_orr_set = '2d'` | the 2D modes only |
| **no-orr-rest** | `prod_orr = 0, prod_orr_set = 'non2d'` | every column but the 2D modes |

Same box, grid (47, 96, 23), initial field, time step and length (`S t` 0 to 1040, weights from t = 0) as ref-1000 and
no-orr-long, so that the four runs compare directly.  About 0.5 GPU-hours each.  Not run yet: the decks and the analysis
are here, the runs need HoreKA2.

## Steps

1. **Build** the binary of this tree for the GPU (the sets are in `src/hst_production.f90`: a binary built before them
   stops with `ERROR: cannot read the &production group`: it does not ignore the new line, so a run with the wrong binary cannot pass for a no-orr-long copy).
2. **Decks** (copy of the no-orr-long deck plus one line each; it stops if that deck is not a no-orr deck):

        python3 make_decks.py <path>/no-orr-long/hst.in <workspace>
        diff <path>/no-orr-long/hst.in <workspace>/no-orr-row/hst.in      # the added prod_orr_set line only

   Whatever else the no-orr-long run directory holds (an initial field `Dati.cart.in...` if it did not start from the
   seed, the job script) is copied to the new directories as it is.
3. **Check the header** of each run: `Orr transfer set prod_orr_set = 2d: columns in the set: 47, with gorr < 1: 47`
   (`nx` columns: one per `kx > 0`), and for `non2d` `... in the set: 2208, with gorr < 1: 2208` (`(nx + 1)(2 nz + 1) - 1 - nx`
   columns, with no production filter).  The first `q2` must equal that of no-orr-long (same initial field).
4. **Analyse** (numpy only):

        python3 additivity.py <ref-1000> <no-orr-long> <no-orr-row> <no-orr-rest> [--t0 520] [--t1 1040]

   prints the mean `k` of each run, the deficits against ref-1000, the share of each in the deficit of no-orr-long,
   `(D_row + D_rest)/D_noorr` and the gap `D_noorr - D_row - D_rest` (the interaction of the two parts) with block errors,
   also in sub-windows.  `python3 additivity.py --selftest` checks it on synthetic runs.  The 2D poloidal energy
   (the collapse expected in no-orr-row) is not in `Runtimedata` or `split_runtime.dat`; it is the `kz = 0` part of the
   column energies `statistics/spectra/exz*.dat`.

Prediction (fixed before the runs): no-orr-row reproduces most of the deficit in `k` and the collapse of the 2D
poloidal energy; no-orr-rest shows little deficit, possibly `k` above ref (the oblique Orr transfer is a net sink,
-0.079 epsilon).
