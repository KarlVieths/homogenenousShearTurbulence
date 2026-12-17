#!/usr/bin/env python3
"""Write manifest.csv: one row per run of stages 1a-3b of the robustness campaign, of stage 0b (the baseline again), of stage 4 (Re_lambda ~ 100) and of stage 5 (the lower limits of the box).

    python3 make_manifest.py                       # manifest.csv for the planned box (stage 0 is campaigns/square_seed_ensemble)
    python3 make_manifest.py --adopt 4.5 2 4.5     # stages 1d, 2-B, 3a, 3b-B regenerated for another adopted box
    python3 make_manifest.py --replicates 2        # a second seed per point in stages 1-2 (stage 0 gave R >= 2)
    python3 make_manifest.py --check manifest_document.csv      # compare with the manifest of the planning document (stage 0b is not in it)

Stage 0b (added 2026-12-07) repeats the baseline box (always the baseline, whatever --adopt says) at theta = 0, 7.5, 15 and 45 degrees,
one seed each (1001-1004), with the decks and the binary of the other stages: the reference of the box, orientation, edge and Reynolds-number
comparisons (analyse.py).  Stage 0 itself, the seed ensemble at 30 degrees, is campaigns/square_seed_ensemble; 1d-B-t225 and 1d-B-t375 are the
baseline at 22.5 and 37.5 degrees, so that all seven angles of the 7.5 degree grid of the small-box study (0 to 45) are on the baseline box.
Three runs were added to stage 3a after the campaign had run, to probe the laminar threshold found at A_h = 6.06, theta = 0 (decay at 1500, survival at
2000, one seed each): 3a-H45-Rc2000-t00 (the A_h = 4.5 box; seed 1101), 3a-B-Rc2000-t00-r2 (a second seed of the Re_c = 2000 run; 1102) and 3a-B-Rc1750-t00
(Re_c = 1750; 1103).  They run to t = 2800, twice the window of the campaign, to see whether a turbulent run decays late: the manifest has a `t_max` column
(1400 everywhere else) that make_runs.py writes into the deck and the cost estimate (steps, snapshots) uses.

Stage 4 (added 2026-12-14) is one run at Re_lambda ~ 100 (Re_c = 30 000: Re_lambda = 32.2 at 3000 and 45.4 at 6000 give Re_lambda ~ sqrt(Re_c)) in the A_h = 4.5 box, e = 0.3,
theta = 0, on two nodes (8 GPUs, one y slab per node), to overlap with the data of Sekimoto et al. (2016) and channel flows.  It has its own job script and submit helper
(horeka2_2node.slurm, submit_2node.py); run_campaign.sh and submit.py do not touch it.  The mesh is not the rule's (701 x 925 x 1052): the code needs nx+1 divisible by the 4 x-z
pencils of a node and ny divisible by the number of nodes (src/hst_mpi.f90), so it is 703 x 926 x 1052 (+0.4 % points).  t_max = 650 (a transient of 100 and an averaging
window of 550: the same statistical accuracy as the 6.06 box at T = 300, as the error scales with 1/sqrt(volume x time)), snapshots every 25 (the integral time of q2 is 7-10,
its autocorrelation is zero from 25 on), hence the `dt_field` column (100 in every other row).

Stage 5 (added 2026-12-17) probes the lower limits of the box, where finite-box effects should start (the boxes of stages 1a-1c, down to A_h = 3 and A_yc = 1.5, show
no clear sign of confinement).  44 single-GPU runs at e = 0.3, seeds 1301-1344, snapshots every 25 (the `dt_field` column): 5a, the horizontal limit, A_h = 2.5, 2, 1.5 and 1.25 at
A_yc = 2, theta = 0 and 30, two seeds each (t_max 2800: the scatter of a window mean grows as 1/sqrt(volume x time)), plus A_h = 1 as the end point (one seed); 5b, the vertical limit,
A_yc = 1, 0.75 and 0.5 in the baseline horizontal box, theta = 0 and 30, two seeds; 5c, which direction confines: A_z = 1.5 and 1 with A_x = 6.06, and A_x = 1.5 and 1 with
A_z = 6.06, theta = 0 and 30, one seed; 5d, Re_c = 6000 at A_h = 3, 2 and 1.5 (does the limit move with Re_c?), theta = 0 and 30, one seed.  The ids are
`5<block>-<box>-s<n>-t<theta>` (`s<n>`: the seed of that box and angle, so the family of the orientation table, the id without `-t<theta>`, pairs 0 and 30 degrees).
Below A_h = 1.4 no column of the production filter is fully unforced (G = 0): the horizontal boxes below that are the end point of the filtered flow, not a convergence test.
The cost model has a floor (STEP_FLOOR): a grid of a few million points is not cheaper per step than a few; no row of the other stages is affected.

Every deck follows from Re_c, the three aspect ratios (box side / lambda_c), e and theta.  The filter is
fixed at lambda_c = 2 pi/k_c = sqrt 3, so Re_c is set through nu, i.e. `re`:

    L_i = A_ic lambda_c,   re = 1/nu = Re_c/(S_tot lambda_c^2) = Re_c/3,   n_i = round(d_i r L_i),
    r = max(1, (Re_c/3000)^(3/4)),   d = (16, 47.5, 24) modes per unit length in x, y, z.

The baseline box is the square box of the seed ensemble, Lx = Lz = 10.5 exactly (A_h = 6.06), Ly = 2 sqrt 3.
The mesh, the shear (S = cos theta, s2_amplitude = sin theta, |S_tot| = 1), the lengths and re are written in
full precision; the document's manifest has ten decimals (--check compares with a tolerance).

The cost columns are estimates (the calibration is at the top; recalibrate it from the in-progress run):
wall hours on the listed number of A100s = steps x 4 nx ny nz x NS_POINT / gpus / EFF[gpus], steps = t_max/dt,
dt = DT0/r; memory 0.30 GB per million of 4 nx ny nz (measured: examples/bench_1024.in, 20 steps, 39.3 GB per GPU on 8 GPUs = 0.294 GB per million;
the device-memory leak of binaries before 2026-11-25, ~27 KiB per step, is on top: 8-13 GiB over a run); disk 15 files (14 snapshots + the restart file) of
0.7 GB x nx ny nz/(168 x 165 x 252) per run.
"""
import argparse
import csv
import math
import os
import sys

LAMBDA_C = math.sqrt(3.0)               # 2 pi/k_c, prod_kc = 3.6275987285
D = (16.0, 47.5, 24.0)                  # modes per unit length in x, y, z (the 15 x 2 x 5 deck: 240, 95, 120)
BASE_H = 6.06                           # label of the baseline's Lx = Lz = 10.5 (= 6.0622 lambda_c)
T_MAX = 1400.0

NS_POINT = 4.85e-9                      # s per point per step on one A100 (planning document)
DT0 = 0.0046                            # time step at the baseline spacing
EFF = {1: 1.0, 2: 0.85, 4: 0.74, 8: 0.70}   # multi-GPU efficiency: the document's 31 h wall for 3b-B on four A100s; 8 (two nodes) extrapolated, FINDINGS.md has 0.9-1.0 for 1024^3 on 8 A100 with NCCL
MEM_GB_PER_MPT = 0.30                   # 22 GB for 73.3 M points, 40 GB for 133 M (4 nx ny nz)
SNAP_GB = 0.7                           # one velocity snapshot at the baseline mesh
SNAP_COUNT = 14                         # dt_field = 100 over t_max = 1400
DT_FIELD = 100.0                        # snapshot interval of every row but stage 4 (the `dt_field` column)
NODE_GPUS = 4                           # GPUs per node of the HoreKA2 GPU partitions
STEP_FLOOR = 0.012                      # s per step: the cost model does not go below it (a grid of 2 M points costs about as much per step as one of 4 M on a GPU); only the tiny boxes of stage 5 are below it
STAGE5_DT_FIELD = 25.0                  # snapshot interval of stage 5: the correlations at half the box of a small box need many snapshots (the integral time of q2 is 7-10, autocorrelation 0 from 25)
STAGE5_SEED0 = 1301                     # seeds 1301-1344, clear of stage 0 (101-104), stages 1-3 (201-230, 301...), 0b (1001-1004), 3a (1101-1103) and 4 (1201)

NOT_IN_DOCUMENT = ('3a-H45-Rc2000-t00', '3a-B-Rc2000-t00-r2', '3a-B-Rc1750-t00', '4-H45-Rc30000-t00')   # runs added to the planning document's stages after the campaign ran (--check leaves them out, like stage 0b)

COLUMNS = ['id', 'stage', 'theta_deg', 'A_xc', 'A_yc', 'A_zc', 'Re_c', 'e', 'Lx', 'Ly', 'Lz', 'nx', 'ny', 'nz',
           're', 'S', 's2_amplitude', 'seed', 'gpus', 'est_wall_h', 'est_mem_gb', 'est_disk_gb', 't_max', 'dt_field']


def length(a):
    """Box side for an aspect ratio a = L/lambda_c; the baseline label gives 10.5 exactly."""
    return 10.5 if abs(a - BASE_H) < 1e-9 else a*LAMBDA_C


def fft_fit(n):
    while n % 2 == 0:
        n //= 2
    return n in (1, 3)


def dealiased(n):
    while not fft_fit(n):
        n += 1
    return n


def row(rid, stage, theta, A, re_c, e, seed, gpus=1, r_override=None, t_max=T_MAX, n_override=None, dt_field=DT_FIELD):
    """One run: A = (A_xc, A_yc, A_zc), the aspect ratios (box side / lambda_c); n_override: the mesh instead of the rule's (stage 4)."""
    L = [length(a) for a in A]
    r = r_override if r_override else max(1.0, (re_c/3000.0)**0.75)
    n = list(n_override) if n_override else [int(d*r*l + 0.5) for d, l in zip(D, L)]
    th = math.radians(theta)
    S, S2 = (1.0, 0.0) if theta == 0 else (math.cos(th), math.sin(th))
    pts = 4.0*n[0]*n[1]*n[2]
    steps = t_max/(DT0/r)
    wall = steps*max(pts*NS_POINT/gpus/EFF[gpus], STEP_FLOOR)/3600.0
    snap = SNAP_GB*n[0]*n[1]*n[2]/(168.0*165*252)
    return dict(id=rid, stage=stage, theta_deg=theta, A_xc=A[0], A_yc=A[1], A_zc=A[2], Re_c=re_c, e=e,
                Lx=L[0], Ly=L[1], Lz=L[2], nx=n[0], ny=n[1], nz=n[2], re=re_c/(LAMBDA_C**2), S=S, s2_amplitude=S2,
                seed=seed, gpus=gpus, est_wall_h=wall, est_mem_gb=MEM_GB_PER_MPT*pts/1e6,
                est_disk_gb=(int(round(t_max/dt_field)) + 1)*snap, t_max=t_max, dt_field=dt_field)      # the snapshots (every dt_field) and the restart file; pressure files are a third more


def check_ranks(rw):
    """The ranks of a run must fit src/hst_mpi.f90: the number of x-z pencils (the ranks of one node) divides nx+1 and nzd, and on several nodes
    (one y slab per node) the number of nodes divides ny with at least 8 rows per slab; otherwise the code takes one slab and does the alltoalls across the nodes."""
    g = rw['gpus']
    nzd = dealiased(3*rw['nz'])
    pencils, slabs = (g, 1) if g <= NODE_GPUS else (NODE_GPUS, g//NODE_GPUS)
    if g > NODE_GPUS and g % NODE_GPUS:
        raise SystemExit(f"{rw['id']}: {g} GPUs are not a whole number of {NODE_GPUS}-GPU nodes")
    if g > 1 and ((rw['nx'] + 1) % pencils or nzd % pencils):
        raise SystemExit(f"{rw['id']}: {pencils} x-z pencils do not divide nx+1 = {rw['nx'] + 1} and nzd = {nzd}")
    if slabs > 1 and (rw['ny'] % slabs or rw['ny']//slabs < 8):
        raise SystemExit(f"{rw['id']}: {slabs} y slabs (one per node) do not divide ny = {rw['ny']} (at least 8 rows each); the code would take one slab")


def stages(adopt, replicates):
    """The runs of stages 1a-3b in the order of the planning document (seeds 201, 202, ...), then stage 0b, the later 3a runs and stage 4."""
    BASE = (BASE_H, 2.0, BASE_H)
    H45 = (4.5, 2.0, 4.5)
    B = adopt                                    # the box stages 1d, 2, 3 use: the baseline unless stage 1 adopts another
    spec = []                                    # (id, stage, theta, A, Re_c, e, gpus, r_override)
    for tag, a in (('H3', 3.0), ('H45', 4.5), ('H9', 9.0)):
        for th in (0, 30):
            spec.append((f'1a-{tag}-t{th:02d}', '1a', th, (a, 2.0, a), 3000, 0.3, 1, None))
    for tag, ay in (('Y15', 1.5), ('Y3', 3.0)):
        for th in (0, 30):
            spec.append((f'1b-{tag}-t{th:02d}', '1b', th, (BASE_H, ay, BASE_H), 3000, 0.3, 1, None))
    for th in (0, 30):
        spec.append((f'1c-R-t{th:02d}', '1c', th, (9.0, 2.0, 6.0), 3000, 0.3, 1, None))
    for th, tag in ((22.5, 't225'), (37.5, 't375')):
        spec.append((f'1d-B-{tag}', '1d', th, B, 3000, 0.3, 1, None))
    spec.append(('1e-B-res-t30', '1e', 30, BASE, 3000, 0.3, 1, 1.5))
    for box, name in ((B, 'B'), (H45, 'H45')):
        for e, etag in ((0.15, 'e015'), (0.5, 'e050')):
            for th in (0, 30):
                spec.append((f'2-{name}-{etag}-t{th:02d}', '2', th, box, 3000, e, 1, None))
    for rc in (1000, 1500, 2000):
        spec.append((f'3a-B-Rc{rc}-t00', '3a', 0, B, rc, 0.3, 1, None))
    for box, name, g in ((B, 'B', 4), (H45, 'H45', 1)):
        for th in (0, 30):
            spec.append((f'3b-{name}-Rc6000-t{th:02d}', '3b', th, box, 6000, 0.3, g, None))
    rows = []
    for k, (rid, st, th, A, rc, e, g, ro) in enumerate(spec):
        rows.append(row(rid, st, th, A, rc, e, 201 + k, g, ro))
    # stage 0b, after everything else so that no seed of the runs above moves: the baseline box (not `adopt`) at four angles, one
    # seed each; the seeds 1001-1004 are clear of stage 0 (101-104), the stages above (201-230) and the replicate seeds (301, 401, ...).
    # 7.5 degrees took the seed 1003 that 22.5 degrees had before it was dropped (1d-B-t225 already is the baseline at 22.5); the other angles keep theirs.
    for th, tag, seed in ((0, 't00', 1001), (7.5, 't075', 1003), (15, 't15', 1002), (45, 't45', 1004)):
        rows.append(row(f'0b-B-{tag}', '0b', th, BASE, 3000, 0.3, seed, 1, None))
    # added to stage 3a after the campaign ran (2026-12-07), to probe the threshold: Re_c = 2000, the survivor, in the smaller box (A_h = 4.5), then a
    # second seed of it and Re_c = 1750 in the baseline box (BASE, not `adopt`); r = 1 for all three (the meshes of 1a-H45 and the baseline); to t = 2800.
    # After everything else for the same reason as stage 0b, with seeds clear of all the others.
    rows.append(row('3a-H45-Rc2000-t00', '3a', 0, H45, 2000, 0.3, 1101, 1, None, 2800.0))
    rows.append(row('3a-B-Rc2000-t00-r2', '3a', 0, BASE, 2000, 0.3, 1102, 1, None, 2800.0))
    rows.append(row('3a-B-Rc1750-t00', '3a', 0, BASE, 1750, 0.3, 1103, 1, None, 2800.0))
    # stage 4 (2026-12-14): one run at Re_lambda ~ 100 for the overlap with Sekimoto et al. and channel flows: Re_c = 30 000, the A_h = 4.5 box, e = 0.3, theta = 0, on
    # 8 GPUs (two nodes).  The mesh is the rule's (701, 925, 1052) moved to 703 x 926 x 1052 so that two nodes work (check_ranks); t_max = 650 and snapshots every 25.
    rows.append(row('4-H45-Rc30000-t00', '4', 0, H45, 30000, 0.3, 1201, 8, None, 650.0, n_override=(703, 926, 1052), dt_field=25.0))
    # stage 5 (2026-12-17): the lower limits of the box (see the docstring).  After everything else, seeds 1301-1344 in this order.
    s5 = []                                       # (id, stage, theta, A, Re_c, t_max)
    for tag, a in (('H25', 2.5), ('H2', 2.0), ('H15', 1.5), ('H125', 1.25)):
        for sn in (1, 2):
            for th in (0, 30):
                s5.append((f'5a-{tag}-s{sn}-t{th:02d}', '5a', th, (a, 2.0, a), 3000, 2*T_MAX))
    for th in (0, 30):
        s5.append((f'5a-H1-s1-t{th:02d}', '5a', th, (1.0, 2.0, 1.0), 3000, 2*T_MAX))
    for tag, ay in (('Y1', 1.0), ('Y075', 0.75), ('Y05', 0.5)):
        for sn in (1, 2):
            for th in (0, 30):
                s5.append((f'5b-{tag}-s{sn}-t{th:02d}', '5b', th, (BASE_H, ay, BASE_H), 3000, T_MAX))
    for tag, box in (('Z15', (BASE_H, 2.0, 1.5)), ('Z1', (BASE_H, 2.0, 1.0)), ('X15', (1.5, 2.0, BASE_H)), ('X1', (1.0, 2.0, BASE_H))):
        for th in (0, 30):
            s5.append((f'5c-{tag}-s1-t{th:02d}', '5c', th, box, 3000, T_MAX))
    for tag, a in (('H3', 3.0), ('H2', 2.0), ('H15', 1.5)):
        for th in (0, 30):
            s5.append((f'5d-{tag}-Rc6000-s1-t{th:02d}', '5d', th, (a, 2.0, a), 6000, T_MAX))
    for k, (rid, st, th, A, rc, tmax) in enumerate(s5):
        rows.append(row(rid, st, th, A, rc, 0.3, STAGE5_SEED0 + k, 1, None, tmax, dt_field=STAGE5_DT_FIELD))
    # second seeds for the stages the error-bar factor R concerns (1-2): -r2 with seed + 100, -r3 with + 200, ...
    extra = []
    for rep in range(2, replicates + 1):
        for rw in rows:
            if rw['stage'] in ('1a', '1b', '1c', '1d', '1e', '2'):
                x = dict(rw); x['id'] = rw['id'] + f'-r{rep}'; x['seed'] = rw['seed'] + 100*(rep - 1)
                extra.append(x)
    return rows + extra


def write(rows, path):
    with open(path, 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(COLUMNS)
        for rw in rows:
            out = []
            for c in COLUMNS:
                v = rw[c]
                if c in ('est_wall_h', 'est_mem_gb', 'est_disk_gb'):
                    out.append('%.3g' % v if v < 100 else '%.0f' % v)
                elif isinstance(v, float):
                    out.append(('%d' % v) if v == int(v) and abs(v) < 1e6 else repr(v))
                else:
                    out.append(str(v))
            w.writerow(out)


def check(rows, other):
    """Compare id, mesh, seed and gpus exactly and the lengths, re, S, s2 within 1e-9 with another manifest."""
    ref = {r['id']: r for r in csv.DictReader(open(other))}
    mine = {r['id']: r for r in rows if r['stage'] != '0b' and not r['stage'].startswith('5') and r['id'] not in NOT_IN_DOCUMENT}      # not in the planning document
    bad = 0
    for rid in sorted(set(ref) | set(mine)):
        if rid not in ref or rid not in mine:
            print(f'{rid}: only in {"this" if rid in mine else other}'); bad += 1; continue
        a, b = mine[rid], ref[rid]
        for c in ('stage', 'nx', 'ny', 'nz', 'seed', 'gpus'):
            if str(a[c]) != b[c]:
                print(f'{rid}: {c} {a[c]} != {b[c]}'); bad += 1
        for c in ('theta_deg', 'A_xc', 'A_yc', 'A_zc', 'Re_c', 'e', 'Lx', 'Ly', 'Lz', 're', 'S', 's2_amplitude'):
            if abs(float(a[c]) - float(b[c])) > 1e-9*max(1.0, abs(float(b[c]))):
                print(f'{rid}: {c} {a[c]} != {b[c]}'); bad += 1
        if abs(float(a['est_wall_h']) - float(b['est_wall_h'])) > 0.1*float(b['est_wall_h']) + 0.05:
            print(f'{rid}: est_wall_h {float(a["est_wall_h"]):.1f} against {b["est_wall_h"]} (the cost model, not the deck)')
    print('check:', 'identical to ' + other + ' (decks)' if not bad else f'{bad} differences')
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--adopt', nargs=3, type=float, metavar=('A_XC', 'A_YC', 'A_ZC'), default=(BASE_H, 2.0, BASE_H),
                    help='aspect ratios (box side / lambda_c) of the box stage 1 adopts; 6.06 is the 10.5 box')
    ap.add_argument('--replicates', type=int, default=1, help='seeds per point in stages 1-2 (default 1)')
    ap.add_argument('--out', default='manifest.csv')
    ap.add_argument('--check', help='compare with another manifest (the document\'s) and exit with 1 on differences')
    a = ap.parse_args()
    rows = stages(tuple(a.adopt), a.replicates)
    for rw in rows:
        check_ranks(rw)
    ids = [r['id'] for r in rows]; seeds = [r['seed'] for r in rows]
    assert len(set(ids)) == len(ids) and len(set(seeds)) == len(seeds), 'ids and seeds must be unique'
    here = os.path.dirname(os.path.abspath(__file__))
    out = a.out if os.path.isabs(a.out) else os.path.join(here, a.out)
    write(rows, out)
    main_rows = [r for r in rows if r['stage'] != '4' and not r['stage'].startswith('5')]     # stage 4 is on its own (two nodes, not in run_campaign.sh); stage 5 is summed up below
    gpuh = sum(r['est_wall_h']*r['gpus'] for r in main_rows)
    print(f'{len(main_rows)} runs, about {gpuh:.0f} A100 GPU-hours, {sum(r["est_disk_gb"] for r in main_rows)/1000:.2f} TB of output '
          f'(snapshots + restart files); {os.path.relpath(out, here)} written')
    s5rows = [r for r in rows if r['stage'].startswith('5')]
    if s5rows:
        print(f'+ stage 5: {len(s5rows)} runs on one GPU each, about {sum(r["est_wall_h"] for r in s5rows):.0f} A100 GPU-hours in the A100 model '
              f'(measured B200 speeds are 2-3 times that: about 70 B200 GPU-hours), {sum(r["est_disk_gb"] for r in s5rows)/1000:.2f} TB of snapshots + restart files')
    for r in rows:
        if r['stage'] == '4':
            print(f'+ stage 4 {r["id"]}: {r["gpus"]} GPUs, {r["est_wall_h"]*r["gpus"]:.0f} A100 GPU-hours in the A100 model (the B200 model of PERFORMANCE_B200.md: see README, "Stage 4"), '
                  f'{r["est_disk_gb"]/1000:.2f} TB of snapshots + restart file')
    if a.check:
        sys.exit(1 if check(rows, a.check) else 0)


if __name__ == '__main__':
    main()
