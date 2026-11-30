#!/usr/bin/env python3
"""Decks of no-orr-row and no-orr-rest from the deck of no-orr-long.

    python3 make_decks.py NO_ORR_LONG_DECK OUTDIR

Writes OUTDIR/no-orr-row/hst.in (prod_orr_set = '2d': no Orr transfer in the 2D modes kz = 0, kx /= 0 only) and
OUTDIR/no-orr-rest/hst.in (prod_orr_set = 'non2d': none in every other column), which are the deck of no-orr-long
with one line added to &production, so that the four runs (ref-1000, no-orr-long, no-orr-row, no-orr-rest) have
the same box, grid, initial field (seed), time step and length, and differ in the weights only
(doc.production/selective_lu_orr.md, section 10).  Stops if the deck is not a no-orr deck (prod_orr = 0, prod_lu = 1,
weights from the start, no set yet); warns for what is not as the study assumes (a filter, S2 /= 0).  Plain
Python 3, no packages.  Afterwards:  diff NO_ORR_LONG_DECK OUTDIR/no-orr-row/hst.in   shows the added line.
"""
import os
import re
import sys


def production_span(lines):
    """(first, last) line index of the &production group (the line of '&production' and of its closing '/')."""
    for i, l in enumerate(lines):
        if l.strip().lower().startswith('&production'):
            for j in range(i, len(lines)):
                code = lines[j].split('!')[0].rstrip()
                if (j > i and code.strip() == '/') or code.endswith('/'):
                    return i, j
            raise SystemExit('the &production group has no closing /')
    raise SystemExit('the deck has no &production group')


def values(text):
    """name -> value text of every `name = value` outside comments."""
    out = {}
    for l in text.splitlines():
        code = l.split('!')[0]
        for k, v in re.findall(r"(\w+)\s*=\s*('[^']*'|[^,/\s]+)", code):
            out[k.lower()] = v.strip("'")
    return out


def with_set(lines, first, last, which):
    new = list(lines)
    code = lines[last].split('!')[0].rstrip()
    if code.strip() == '/':                                   # the group closes on a line of its own
        indent = re.match(r'\s*', lines[last - 1]).group(0) if last - 1 > first else '  '
        new.insert(last, "%sprod_orr_set = '%s'" % (indent, which))
    else:                                                     # ... or on the line of the last value
        i = lines[last].rindex('/', 0, len(code))
        new[last] = lines[last][:i].rstrip() + ", prod_orr_set = '%s' " % which + lines[last][i:]
    return new


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    src, outdir = sys.argv[1], sys.argv[2]
    text = open(src).read()
    lines = text.split('\n')
    first, last = production_span(lines)
    v = values(text)
    f = lambda k, d: float(v[k]) if k in v else d
    if f('prod_orr', 1.0) != 0.0:
        raise SystemExit('prod_orr = %s: this is not a no-orr deck (prod_orr = 0)' % v.get('prod_orr', '1 (default)'))
    if f('prod_lu', 1.0) != 1.0:
        raise SystemExit('prod_lu = %s: the lift-up must be untouched (1)' % v['prod_lu'])
    for k in ('prod_orr_set', 'prod_orr_start', 'prod_lu_start'):
        if k in v:
            raise SystemExit('the deck already has %s = %s: no-orr-long has the weights from t = 0 and no set' % (k, v[k]))
    if f('prod_kc', 0.0) != 0.0:
        print('note: prod_kc = %s (the production filter is on): the weights are prod_orr * G in the set and G outside it' % v['prod_kc'])
    if f('s2_mean', 0.0) != 0.0 or f('s2_amplitude', 0.0) != 0.0:
        print('WARNING: S2 /= 0: the sets are the lab-frame kz = 0, not k_perp = 0 (hst warns as well)')
    for which, name in (('2d', 'no-orr-row'), ('non2d', 'no-orr-rest')):
        d = os.path.join(outdir, name)
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, 'hst.in'), 'w') as fh:
            fh.write('\n'.join(with_set(lines, first, last, which)))
        print('wrote %s/hst.in  (prod_orr_set = %s)' % (d, which))
    print('grid check: nx = %s ny = %s nz = %s  (the 2D set has nx = %s columns; hst prints it)' % (
        v.get('nx', '?'), v.get('ny', '?'), v.get('nz', '?'), v.get('nx', '?')))


if __name__ == '__main__':
    main()
