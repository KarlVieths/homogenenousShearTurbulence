#!/usr/bin/env python3
"""Kelvin mode with a column-selective Orr weight (selective_lu_orr.md, section 10), against kelvin_ref.py.

    orrset_check.py DECK TABLE [--tol 1e-5]

DECK is a kelvin_orrset_*.in deck of test_kelvin_s2, TABLE the csv that run wrote (csv = '...' in the deck).  The
weight g_Orr of the mode is worked out here, from the deck, by the rule of the specification, and not read from
the table:

    prod_orr_set = 'all'    prod_orr for every mode
                   '2d'     prod_orr for the 2D modes (kz = 0, kx /= 0), 1 for the others
                   'non2d'  prod_orr for the others, 1 for the 2D modes
    (no filter: G = 1; before prod_orr_start the weight is 1)

and the checks are
  1. g_Orr, g_Orr before the start time, the start time and g_LU of the table are the ones of the rule;
  2. v and eta of the table against reference_split (the integration of the (v, eta, ky) equations, kelvin_ref.py;
     Mode.ode with the switch time when the deck has one), relative to the largest reference amplitude, <= tol;
  3. the deck can tell: for a mode with kx /= 0 the reference with the other weight (1 for a mode in the set,
     prod_orr for one outside it) differs from the one with g_Orr by more than 1e-2 (else the table would pass
     with the set ignored or inverted), and for the streak
     mode (kx = 0, no Orr transfer for S2 = 0) the references with g_Orr = 1 and = prod_orr agree to 1e-12.

Exit status 0 if all pass.  Only numpy and scipy.
"""
import argparse
import re
import sys

import numpy as np

from kelvin_ref import Mode, read_csv, reference_split


def namelist_values(path):
    """name -> text of the value, for every `name = value` of the deck (the namelist groups are not told apart)."""
    vals = {}
    for line in open(path):
        if line.startswith('!'):
            continue
        for k, v in re.findall(r"(\w+)\s*=\s*('[^']*'|[^,/\s]+)", line):
            vals[k.lower()] = v.strip("'")
    return vals


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('deck')
    ap.add_argument('table')
    ap.add_argument('--tol', type=float, default=1e-5)
    a = ap.parse_args()

    d = namelist_values(a.deck)
    f = lambda k, default=None: float(d[k]) if k in d else default
    ix, iz, iy = int(d['ix_mode']), int(d['iz_mode']), int(d['iy_mode'])
    kx, kz = f('alfa0') * ix, f('beta0') * iz
    ky0 = 2 * np.pi * iy / f('ly')
    S, nu = f('s', 1.0), 1.0 / f('re')
    if f('s2_amplitude', 0.0) != 0.0 or f('s2_mean', 0.0) != 0.0:
        raise SystemExit('the decks of this check have S2 = 0')
    if f('prod_kc', 0.0) != 0.0:
        raise SystemExit('the decks of this check have no filter (G = 1)')
    v0 = complex(f('v0re', 1.0), f('v0im', 0.3))
    eta0 = complex(f('eta0re', 0.4), f('eta0im', -0.2))
    g_lu = f('prod_lu', 1.0)
    start = f('prod_orr_start')                      # None: from the start

    # the rule
    in2d = (iz == 0 and ix != 0)
    which = d.get('prod_orr_set', 'all').lower()
    in_set = {'all': True, '2d': in2d, 'non2d': not in2d}[which]
    g_orr = f('prod_orr', 1.0) if in_set else 1.0

    par, tab = read_csv(a.table)
    ok = True

    def check(name, good, msg=''):
        nonlocal ok
        ok &= bool(good)
        print('   %-62s %s %s' % (name, 'ok  ' if good else 'FAIL', msg))

    print('%s: set %s, mode (%d, %d), 2D mode %s, prod_orr %g -> g_Orr %g%s' % (
        a.deck.split('/')[-1], which, ix, iz, in2d, f('prod_orr', 1.0), g_orr,
        '' if start is None else ' from t = %g (1 before)' % start))
    check('g_Orr of the table is the rule\'s', abs(par['g_orr'][0] - g_orr) <= 1e-14, '(%g, %g)' % (par['g_orr'][0], g_orr))
    check('g_Orr before the start time is 1', abs(par['g_orr_before'][0] - 1.0) <= 1e-14)
    check('start time of the table', (start is None and par['t_orr'][0] <= -1e299) or
          (start is not None and abs(par['t_orr'][0] - start) <= 1e-12))
    check('g_LU of the table', abs(par['g_lu'][0] - g_lu) <= 1e-14)

    t = tab['t']
    v = tab['Re_v'] + 1j * tab['Im_v']
    eta = tab['Re_eta'] + 1j * tab['Im_eta']

    def ref(g, start_time=start):
        if start_time is None:
            return reference_split(t, kx, ky0, kz, g_lu, g, S, 0.0, 0.0, nu, v0, eta0)
        m = Mode(kx, kz, ky0, 1.0, S, 0.0, 0.0, nu, v0, eta0, g_lu=g_lu, g_orr=g, t_orr=start_time, orr_before=1.0)
        return m.ode(t)

    rv, re_ = ref(g_orr)
    ev = np.max(np.abs(v - rv)) / np.max(np.abs(rv))
    ee = np.max(np.abs(eta - re_)) / np.max(np.abs(re_))
    check('v against reference_split', ev <= a.tol, 'error %.2e (tol %.0e)' % (ev, a.tol))
    check('eta against reference_split', ee <= a.tol, 'error %.2e' % ee)

    # the deck can tell the weight from the wrong one
    prod_orr = f('prod_orr', 1.0)
    alt = prod_orr if g_orr == 1.0 else 1.0           # the other weight the column could wrongly get
    if kx != 0.0 and alt != g_orr:
        wv, we = ref(alt)
        sep = max(np.max(np.abs(wv - rv)) / np.max(np.abs(rv)), np.max(np.abs(we - re_)) / np.max(np.abs(re_)))
        check('weight %g instead of %g would be seen' % (alt, g_orr), sep > 1e-2, 'reference differs by %.2e' % sep)
    if kx == 0.0:
        wv, we = ref(1.0)
        sep = max(np.max(np.abs(wv - rv)) / np.max(np.abs(rv)), np.max(np.abs(we - re_)) / np.max(np.abs(re_)))
        check('streak mode: weight 1 or prod_orr, the same reference', sep <= 1e-12, 'difference %.1e' % sep)
    print(' PASSED' if ok else ' FAILED')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
