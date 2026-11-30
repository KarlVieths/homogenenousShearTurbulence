#!/usr/bin/env python3
"""Deficits of k of no-orr-long, no-orr-row and no-orr-rest against ref-1000, and whether they add up.

    python3 additivity.py REF NOORR ROW REST [--t0 T0] [--t1 T1] [--block 50] [--nwin 4]
    python3 additivity.py --selftest

Each argument is a run directory (with statistics/Runtimedata) or a Runtimedata file.  k is the column `energy` of
Runtimedata (the TKE, <u_i u_i>/2).  With D_X = k_ref - k_X (positive: a deficit) the study asks

    no-orr-row  (no Orr transfer in the 2D modes only):      does D_row reproduce most of D_noorr?
    no-orr-rest (no Orr transfer in all the other columns):  is D_rest small (k even above ref: D_rest < 0)?
    additivity: (D_row + D_rest) / D_noorr; if the two parts act independently it is about 1, and the gap
                D_noorr - D_row - D_rest measures their interaction.

Mean over the window [t0, t1] (default: the second half of the time that all four runs have) with the error of
the mean from block means (blocks of --block time units, at least 4 of them), the four runs taken as independent
(they are separate chaotic runs from the same initial field).  The window is also cut into --nwin sub-windows, to
see whether the picture holds through the run.  Only numpy.
"""
import argparse
import os
import sys

import numpy as np


def load_k(path):
    p = path if os.path.isfile(path) else os.path.join(path, 'statistics', 'Runtimedata')
    d = np.loadtxt(p)
    if d.shape[1] < 10:
        raise SystemExit('%s: not a Runtimedata file (%d columns)' % (p, d.shape[1]))
    t, k = d[:, 0], d[:, 9]
    order = np.argsort(t, kind='stable')               # a restarted run appends: keep the last of equal times
    t, k = t[order], k[order]
    keep = np.append(np.diff(t) > 0, True)
    return t[keep], k[keep]


def window_mean(t, k, t0, t1, block):
    """(mean, standard error from block means) of k over [t0, t1]."""
    m = (t >= t0) & (t <= t1)
    nb = max(4, int(round((t1 - t0) / block)))
    edges = np.linspace(t0, t1, nb + 1)
    means = []
    for a, b in zip(edges[:-1], edges[1:]):
        s = (t >= a) & (t < b) if b < t1 else (t >= a) & (t <= b)
        if s.any():
            means.append(k[s].mean())
    means = np.array(means)
    if m.sum() < 2 or means.size < 4:
        raise SystemExit('too few samples in [%g, %g]' % (t0, t1))
    return k[m].mean(), means.std(ddof=1) / np.sqrt(means.size)


def analyse(runs, t0, t1, block, nwin, out=print):
    names = ('ref', 'no-orr', 'no-orr-row', 'no-orr-rest')
    tk = [load_k(r) for r in runs]
    tmax = min(t[-1] for t, _ in tk)
    t1 = tmax if t1 is None else min(t1, tmax)
    t0 = 0.5 * t1 if t0 is None else t0
    res = {}

    def table(a, b):
        mk = [window_mean(t, k, a, b, block) for t, k in tk]
        (kr, er), (kn, en), (kw, ew), (ks, es) = mk
        D = {'noorr': kr - kn, 'row': kr - kw, 'rest': kr - ks}
        # D_row, D_rest, D_noorr share k_ref: the errors of differences of independent means
        E = {'noorr': np.hypot(er, en), 'row': np.hypot(er, ew), 'rest': np.hypot(er, es)}
        gap = D['noorr'] - D['row'] - D['rest']
        # D_noorr - D_row - D_rest = -k_noorr + k_row + k_rest - k_ref: every mean once
        egap = np.sqrt(en**2 + ew**2 + es**2 + er**2)
        return mk, D, E, gap, egap

    mk, D, E, gap, egap = table(t0, t1)
    out('window [%.1f, %.1f], blocks of %g' % (t0, t1, block))
    out('   run            k            +-')
    for n, (m, e) in zip(names, mk):
        out('   %-12s %9.5f  %9.5f' % (n, m, e))
    out('   deficits D = k_ref - k      D          +-    / D_noorr')
    for key, n in (('noorr', 'no-orr'), ('row', 'no-orr-row'), ('rest', 'no-orr-rest')):
        out('   %-12s            %9.5f  %9.5f   %6.2f' % (n, D[key], E[key], D[key] / D['noorr'] if D['noorr'] else np.nan))
    ratio = (D['row'] + D['rest']) / D['noorr'] if D['noorr'] else np.nan
    out('   additivity (D_row + D_rest)/D_noorr = %.3f ; gap D_noorr - D_row - D_rest = %.5f +- %.5f (%.1f sigma)' % (
        ratio, gap, egap, abs(gap) / egap if egap else np.nan))
    res['full'] = dict(D=D, gap=gap, egap=egap, ratio=ratio, k=[m for m, _ in mk])
    if nwin > 1:
        out('   through the run:   window            D_noorr    D_row    D_rest   (row+rest)/noorr')
        w = (t1 - t0) / nwin
        for i in range(nwin):
            try:
                _, Dw, _, _, _ = table(t0 + i * w, t0 + (i + 1) * w)
            except SystemExit:
                out('      [%.1f, %.1f]  too few samples for blocks' % (t0 + i * w, t0 + (i + 1) * w))
                continue
            out('      [%7.1f, %7.1f]   %9.5f %9.5f %9.5f   %6.2f' % (t0 + i * w, t0 + (i + 1) * w, Dw['noorr'], Dw['row'], Dw['rest'],
                                                                    (Dw['row'] + Dw['rest']) / Dw['noorr'] if Dw['noorr'] else np.nan))
    return res


def selftest():
    """Four synthetic runs with known deficits (0.30, 0.20, 0.05), slow oscillations, different sampling."""
    import tempfile
    rng = np.random.default_rng(3)
    d = tempfile.mkdtemp()
    base = lambda t: 1.0 + 0.02 * np.sin(t / 37.0) + 0.01 * np.sin(t / 11.0)
    spec = {'ref': (0.0, 0.5), 'noorr': (0.30, 0.37), 'row': (0.20, 0.5), 'rest': (0.05, 0.41)}   # deficit, sampling interval
    paths = []
    for name, (dk, dt) in spec.items():
        t = np.arange(0.0, 1040.0, dt)
        k = base(t) - dk + 0.002 * rng.standard_normal(t.size)
        os.makedirs(os.path.join(d, name, 'statistics'))
        rt = np.zeros((t.size, 13)); rt[:, 0] = t; rt[:, 9] = k
        np.savetxt(os.path.join(d, name, 'statistics', 'Runtimedata'), rt)
        paths.append(os.path.join(d, name))
    res = analyse(paths, None, None, 50.0, 2)['full']
    ok = (abs(res['D']['noorr'] - 0.30) < 2e-3 and abs(res['D']['row'] - 0.20) < 2e-3 and abs(res['D']['rest'] - 0.05) < 2e-3
          and abs(res['gap'] - 0.05) < 3e-3 and abs(res['ratio'] - 0.25 / 0.30) < 1e-2)
    print('selftest', 'PASSED' if ok else 'FAILED')
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('runs', nargs='*', help='REF NOORR ROW REST: run directories or Runtimedata files')
    ap.add_argument('--t0', type=float)
    ap.add_argument('--t1', type=float)
    ap.add_argument('--block', type=float, default=50.0)
    ap.add_argument('--nwin', type=int, default=4)
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        sys.exit(0 if selftest() else 1)
    if len(a.runs) != 4:
        ap.error('four runs: REF NOORR ROW REST')
    analyse(a.runs, a.t0, a.t1, a.block, a.nwin)


if __name__ == '__main__':
    main()
