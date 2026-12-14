#!/usr/bin/env python3
"""Submit the multi-node run of the robustness campaign (stage 4, one run on two nodes).  Run it on a login node, from this directory.

    ./submit_2node.py --dry-run                 # the checks, the cost estimate and the sbatch command; nothing submitted
    ./submit_2node.py --test                    # 15 minutes on the two nodes in test/: s/step, step, memory, that the code takes 4 x 2 ranks; no chain
    ./submit_2node.py --ack nccl                # the real job (48 h segments, the job script chains them until t_max)

Needs HST_ACCOUNT and HST_PARTITION (or --account, --partition) for anything but --dry-run; HST_ROOT (default: the repository this folder sits in,
else ~/hst).  The run is the manifest's only row with more GPUs than a node has (default 4-H45-Rc30000-t00); submit.py and ../../run_campaign.sh leave
it alone.  The job script is horeka2_2node.slurm (README, "Stage 4").  --test runs on the normal partition, not on a development one: those have one node.

Like submit.py it is safe to run again and again: a run that is DONE or STOPPED, FAILED (--again retries it) or in a pending or running job (the Slurm
comment "hst:<run>", also set on the chained jobs) is not submitted.  Every submission is appended to logs/submitted.tsv.  Gate (--ack): `nccl`, the NCCL
build rerun with the filter before a multi-GPU run (it is not asked for --test or --dry-run: the test is how to find out).
"""
import argparse
import csv
import datetime
import math
import os
import shutil
import subprocess
import sys

from submit import GPU_MEM_GB, HERE, active_runs, hst_root, nzd, rel_dir, run_state

DEFAULT_ID = '4-H45-Rc30000-t00'


def scenarios(r):
    """GPU-hours, wall days and 48 h segments of the run on its GPUs: PERFORMANCE_B200.md section 4 (2.33 ns per point and step on one B200; dt = 0.0070/r^p
    with p between 1 and 1.4, which the three refined campaign runs cannot tell apart; multi-GPU efficiency 90 / 80 / 65 %, FINDINGS.md has 0.9-1.0 on A100)."""
    n4 = 4.0*int(r['nx'])*int(r['ny'])*int(r['nz'])
    rr = max(1.0, (float(r['Re_c'])/3000.0)**0.75)
    g = int(r['gpus'])
    out = []
    for name, p, eff in (('low', 1.0, 0.90), ('central', 1.2, 0.80), ('high', 1.4, 0.65)):
        steps = float(r['t_max'])/(0.0070/rr**p)
        gpuh = steps*2.33e-9*n4/3600.0/eff
        out.append((name, steps, gpuh, gpuh/g/24.0, math.ceil(gpuh/g/48.0)))
    return n4, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--ids', nargs='*', default=[DEFAULT_ID], help='the run (default %s)' % DEFAULT_ID)
    ap.add_argument('--manifest', default='manifest.csv')
    ap.add_argument('--test', action='store_true', help='15 minutes in test/ (MARGIN 120 s, no chain), on the normal partition')
    ap.add_argument('--dry-run', action='store_true')
    ap.add_argument('--ack', default='', help='comma-separated gates: nccl')
    ap.add_argument('--again', action='store_true', help='also submit a run marked FAILED (it resumes from Dati.cart.out if there is one)')
    ap.add_argument('--account', default=os.environ.get('HST_ACCOUNT'))
    ap.add_argument('--partition', default=os.environ.get('HST_PARTITION'), help='the GPU partition (its name decides the GPU memory: h100 94, h200 141, b200 186 GB)')
    ap.add_argument('--node-gpus', type=int, default=4, help='GPUs per node of the partition')
    ap.add_argument('--gpu-mem', type=float, default=0, help='GB per GPU (default from the partition name)')
    ap.add_argument('--time', help='time limit of the job instead (default 2-00:00:00, 00:15:00 for --test)')
    ap.add_argument('--mail-user', default=os.environ.get('HST_MAIL_USER'), help='Slurm mail address (default HST_MAIL_USER; none = no mail)')
    ap.add_argument('--mail-type', default=os.environ.get('HST_MAIL_TYPE', 'FAIL'))
    a = ap.parse_args()

    rows = {r['id']: r for r in csv.DictReader(open(os.path.join(HERE, a.manifest)))}
    sel = []
    for i in a.ids:
        if i not in rows:
            sys.exit(f'unknown run {i} (a row of {a.manifest})')
        sel.append(rows[i])
    if len(sel) != 1:
        sys.exit('one run per job: give one id')
    r = sel[0]
    g = int(r['gpus'])
    if g <= a.node_gpus or g % a.node_gpus:
        sys.exit(f"{r['id']}: {g} GPUs are not a multi-node run of {a.node_gpus}-GPU nodes: use submit.py")
    nodes, pencils = g//a.node_gpus, a.node_gpus
    nx, ny, nz = int(r['nx']), int(r['ny']), int(r['nz'])
    if (nx + 1) % pencils or nzd(nz) % pencils or ny % nodes or ny//nodes < 8:
        sys.exit(f"{r['id']}: the mesh {nx} x {ny} x {nz} does not fit {nodes} nodes of {pencils} GPUs: nx+1 = {nx + 1} and nzd = {nzd(nz)} must be divisible by {pencils}, "
                 f"ny = {ny} by {nodes} (at least 8 rows per y slab; src/hst_mpi.f90); python3 make_manifest.py")
    part = a.partition or ''
    gmem = a.gpu_mem or next((v for k, v in GPU_MEM_GB.items() if k in part), 40.0)
    per = float(r['est_mem_gb'])/g
    if per > 0.9*gmem:
        sys.exit(f"{r['id']}: about {per:.0f} GB per GPU does not fit a {gmem:.0f} GB card: more nodes (manifest gpus)")
    if a.test and part.startswith('dev'):
        print(f'note: {part} has one node and this run needs {nodes}: the test has to use the normal partition')

    base = 'test' if a.test else 'runs'
    d = os.path.join(HERE, rel_dir(r, 'runs'))
    if not os.path.exists(os.path.join(d, 'hst.in')):
        sys.exit(f'no deck {d}/hst.in: python3 make_runs.py --ids {r["id"]}')
    state = run_state(d)
    if not a.test:
        active = active_runs()
        if active is None and not a.dry_run:
            sys.exit('squeue cannot be asked: not submitting (a second job in a run directory would corrupt it)')
        why = None
        if state in ('done', 'stopped'):
            why = state.upper()
        elif os.path.basename(d) in (active or set()):
            why = 'in the queue'
        elif state == 'failed' and not a.again:
            why = 'FAILED (see its run-*.log; --again retries it)'
        if why:
            print(f"nothing to submit: {r['id']} is {why}")
            return
        if os.path.exists(os.path.join(d, 'Dati.cart.out')) and not [f for f in os.listdir(d) if f.startswith('run-')]:
            sys.exit(f'{d} has a Dati.cart.out but no run log: a leftover would replace the random field. Remove it.')
    real = not a.test and not a.dry_run
    if real and 'nccl' not in {x for x in a.ack.split(',') if x}:
        sys.exit('not submitted: the NCCL build has not been rerun with the filter on this machine; run --test first, then confirm with --ack nccl '
                 '(a 4 x 2 decomposition across two nodes was only run on A100 nodes of the old HoreKA)')

    limit = a.time or ('00:15:00' if a.test else '2-00:00:00')
    comment = ('hst-test:' if a.test else 'hst:') + r['id']
    env = dict(os.environ, RUN=rel_dir(r, base), HST_ROOT=hst_root())
    if a.test:
        env.update(MARGIN=os.environ.get('MARGIN', '120'), MAXSEG=os.environ.get('MAXSEG', '1'), MEMLOG=os.environ.get('MEMLOG', '60'))
    if a.mail_user:
        env.update(HST_MAIL_USER=a.mail_user, HST_MAIL_TYPE=a.mail_type)
    cmd = ['sbatch', '--parsable', '--export=ALL', f'--job-name=hst-rob{r["stage"]}' + ('-test' if a.test else ''), f'--nodes={nodes}',
           f'--ntasks-per-node={pencils}', f'--gres=gpu:{pencils}', f'--time={limit}', f'--comment={comment}']
    if a.account:
        cmd.append(f'--account={a.account}')
    if part:
        cmd.append(f'--partition={part}')
    if a.mail_user:
        cmd += [f'--mail-user={a.mail_user}', f'--mail-type={a.mail_type}']
    cmd.append('horeka2_2node.slurm')

    n4, sc = scenarios(r)
    print(f"{r['id']}: grid {nx} x {ny} x {nz} ({n4/1e9:.2f} billion points N4), {g} GPUs = {nodes} nodes x {pencils}: {pencils} x-z pencils x {nodes} y slabs of {ny//nodes} rows, "
          f"about {float(r['est_mem_gb'])/g:.0f} GB per GPU of {gmem:.0f}; t_max {r['t_max']}, a snapshot every {r['dt_field']} (about {int(float(r['t_max'])/float(r['dt_field']))}), state {state}"
          + (', resumes from Dati.cart.out' if os.path.exists(os.path.join(d, 'Dati.cart.out')) else ''))
    if a.test:
        print(f'test: {limit} on {nodes} nodes in test/{r["id"]} (decks copied there), {nodes*pencils*0.25:.1f} GPU-hours at most')
    else:
        print('estimate on B200 (PERFORMANCE_B200.md; dt exponent 1.0 / 1.2 / 1.4, efficiency 90 / 80 / 65 %), wall time on the whole allocation:')
        for name, steps, gpuh, days, nseg in sc:
            print(f'  {name:8s} {steps/1e6:5.2f} M steps  {gpuh:6.0f} GPU-hours = {gpuh/pencils:5.0f} node-hours  wall {days:4.1f} days  {nseg} segments of 48 h')
        print(f'  (the manifest\'s A100 model: {float(r["est_wall_h"]):.0f} h on {g} A100; the B200 runs were 2.3-4.4 times faster than that model)')
    if a.dry_run:
        print('\nRUN="%s" HST_ROOT=%s %s' % (env['RUN'], env['HST_ROOT'], ' '.join(cmd)))
        return
    if not a.account or not part:
        sys.exit('set HST_ACCOUNT and HST_PARTITION (or --account and --partition)')
    os.makedirs(os.path.join(HERE, 'logs'), exist_ok=True)
    if a.test:
        t = os.path.join(HERE, rel_dir(r, 'test'))
        shutil.rmtree(t, ignore_errors=True)
        os.makedirs(t)
        shutil.copy(os.path.join(d, 'hst.in'), t)
    out = subprocess.run(cmd, env=env, cwd=HERE, capture_output=True, text=True)
    if out.returncode:
        sys.exit(f'sbatch failed: {out.stderr.strip()}')
    jid = out.stdout.strip().split(';')[0]
    print(f"submitted job {jid}: {r['id']}")
    if real:
        with open(os.path.join(HERE, 'logs', 'submitted.tsv'), 'a') as f:
            f.write(f"{datetime.datetime.now():%Y-%m-%d %H:%M}\t{jid}\t{r['id']}\t{r['stage']}\t{part}\n")
    print('\nsqueue -u $USER;  ./status.py' + (' --base test' if a.test else ''))


if __name__ == '__main__':
    main()
