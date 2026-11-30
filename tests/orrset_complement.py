#!/usr/bin/env python3
"""Complementarity of the Orr set in a nonlinear run (selective_lu_orr.md, section 10).

    orrset_complement.py RUNDIR {2d|non2d} [--tol 1e-12]

RUNDIR holds statistics/split_runtime.dat of a run with the production filter off, S2 = 0, prod_orr = 0 and
prod_orr_set = '2d' or 'non2d' (decks orrset_comp_2d.in, orrset_comp_non2d.in).  Then the weight of the Orr
transfer is 0 in the 2D modes (kz = 0, kx /= 0) and 1 in every other column ('2d'), or the other way round
('non2d'), and in the columns of split_runtime.dat (4 P_Orr, 7 gP_Orr = sum gorr P_Orr, 10 P_Orr over the columns
with k_perp = 0, which for S2 = 0 are the 2D modes) at every sample

    '2d':     gP_Orr = P_Orr - P_Orr(k_perp = 0)
    'non2d':  gP_Orr = P_Orr(k_perp = 0)

to round-off (the three sums run in a different order; the difference is relative to the largest |P_Orr| of the
run, --tol 1e-12).  The deck must be able to tell: P_Orr(k_perp = 0) and P_Orr - gP_Orr must both be larger than
1e-3 of the largest |P_Orr| (else the identity holds for a trivial reason: no 2D transfer in the run, or weights
that do nothing).  Exit status 0 if all pass.  Only numpy.
"""
import argparse
import sys

import numpy as np


def measure(rundir, which):
    """(samples, max |P_Orr|, error of the identity, size of P_Orr(k_perp = 0), size of the weights' effect), the last three
    relative to max |P_Orr|."""
    s = np.loadtxt(rundir + '/statistics/split_runtime.dat', comments='#')
    p_orr, gp_orr, p_perp0 = s[:, 4], s[:, 6], s[:, 9]
    scale = np.max(np.abs(p_orr))
    expect = p_orr - p_perp0 if which == '2d' else p_perp0
    return (s.shape[0], scale, np.max(np.abs(gp_orr - expect)) / scale, np.max(np.abs(p_perp0)) / scale,
            np.max(np.abs(p_orr - gp_orr)) / scale)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('rundir')
    ap.add_argument('which', choices=('2d', 'non2d'))
    ap.add_argument('--tol', type=float, default=1e-12)
    a = ap.parse_args()

    n, scale, err, sees_2d, sees_w = measure(a.rundir, a.which)
    ok = True
    print('   %d samples, max |P_Orr| = %.4e' % (n, scale))
    for name, val, lim, good in (
            ('gP_Orr = %s' % ('P_Orr - P_Orr(k_perp = 0)' if a.which == '2d' else 'P_Orr(k_perp = 0)'), err, a.tol, err <= a.tol),
            ('P_Orr(k_perp = 0) / max |P_Orr|  (the 2D transfer is there)', sees_2d, 1e-3, sees_2d >= 1e-3),
            ('max |P_Orr - gP_Orr| / max |P_Orr|  (the weights act)', sees_w, 1e-3, sees_w >= 1e-3)):
        ok &= bool(good)
        print('   %-62s %9.2e   %s %.0e  %s' % (name, val, 'limit' if name.startswith('gP') else 'at least', lim, 'ok' if good else 'FAIL'))
    print(' PASSED' if ok else ' FAILED')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
