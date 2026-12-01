# Next session: the production run's post-processing, then what next

Copy the block at the end as the opening message of the next session.

## Session 20 (2026-12-01): HoreKA2 pipeline in two commands (not committed yet)

- `./build.sh` (builds the binary of every GPU partition of `campaign.conf` on a node of its kind: a wrapper of
  `compile-horeka2.sh`, refuses a checkout without `f4f2e69`) and `./run_campaign.sh` (preflight, copies the two
  campaign folders to the workspace, plan, one question, submits stage 0 and stages 1a-3b; `--dry-run --yes --stages
  --status --test --again`; idempotent, it is also the repair); shared code `campaign-lib.sh`.  Details and the
  list of what was and was not tested: `campaigns/square_robustness/README.md`, top and "What was tested here".
- `campaigns/square_robustness/submit.py`: stage 0 (seed ensemble) as `--stages 0`; a run is submitted unless DONE,
  STOPPED, FAILED (`--again`) or in a pending/running job (the job's Slurm comment `hst:<run>,...`); `--gpus-for
  STAGE=G`; runs sorted by wall time on the GPUs they get (was: the manifest's `est_wall_h`, which put a 3b-B run on
  one GPU in a job with short runs); `status.py --summary`; `horeka2_runs.slurm`: `ACTIVE_JOB` guard, comment and
  mail passed to the chained job.  No change under `src/`: no test suite re-run.
- Nothing of it has run on HoreKA2.  Open: the settings of `campaign.conf` (partition, `SPEED`, `PACK`, `GPUS_3B`), the
  items of README step 1 (deck against the in-progress deck, billing, speed factor, chain).

## Session 19 (2026-11-30): the lift-up / Orr switch moved to the branch `selective-lu-orr`

- `main` is the core engine, the large-scale damping (`&damping`, with the wide-strip mask) and the
  production filter (`&production`: `prod_kc`, `prod_edge`).  The selective lift-up / Orr switch is on
  the branch `selective-lu-orr`: `prod_lu`, `prod_orr`, `prod_lu_start`, `prod_orr_start`, `prod_orr_set`,
  `statistics/split_runtime.dat` (energy split toroidal / poloidal, `P_LU`, `P_Orr`),
  `doc.production/selective_lu_orr.md`, the tests, decks and references of the split and of the Orr set,
  `campaigns/orr_set`, `post/python/tools/ensemble.py`.
- The branch is `main` plus exactly that feature: `main` has one commit that removes it (a revert of
  1b74f89, 5f995f7 and 8ffb61c), and the branch is that commit reverted again.  `git merge
  selective-lu-orr` brings the feature back into `main` cleanly, as long as the two are merged from time to
  time; a plain `git revert` of the removal commit does the same.
- Kept on `main` on purpose: the regression deck `small_prod` (its reference is the filter alone, made before
  the weights existed; the deck no longer sets `prod_lu`, `prod_orr`), `compile-test_istm.sh` (the subshell
  version), the oscillating-S2 Kelvin test with the filter.
- Dropped with the switch: the stray tracked `statistics/Runtimedata` (a run output that came in with the
  switch).  The dated measurement notes in `campaigns/square_robustness/README.md` (lines about the merged
  code, `split_runtime.dat`) describe the code of that day and were left as they are.

## Session 18 (2026-11-30): one main  (its lift-up / Orr part moved to a branch in session 19)

- `production_filter` is merged into `main`; there is one branch.  Every model is a namelist group of its
  own and off by default: `&damping` (with the wide-strip mask `damp_rw`, `damp_delta`), `&production`
  (`prod_kc`, `prod_edge`, `prod_lu`, `prod_orr`, `prod_lu_start`, `prod_orr_start`, `prod_orr_set`), S2,
  the Stokes layer.  A deck with none of them is the plain shear DNS.
- Conflicts were additive.  One real clash: `damping_families.dat` and `production_runtime.dat` both used
  Fortran unit 125 in `hst_stats.f90`; the families file is now 127.
- Checked: CPU suite (1 rank, numpy and scipy, nothing skipped) and GPU suite (artemis cc75, 1 rank),
  `tests/regression.sh` on CPU and GPU (11 decks), and four damped decks (hard, soft, wide strip with
  sliver, rectangle with the mean damped) against the binary of the old `main` b20e70a: fields and
  statistics agree to 1e-14.
- Not run on the merged tree: 2 ranks, npy > 1, NCCL, HoreKA2.
- Not in the merge: PRODMASK v2 (git stash, see the memory notes), the production runs and campaigns.
- Tests that use scipy (`kelvin_ref.py`) are skipped silently when the active Python lacks it; the
  `.venv-post` has numpy but no scipy.  Put a Python with both first on `PATH` (not `/usr/bin` itself: the
  system `mpirun` would hide the NVHPC one).

## Session 17 (2026-11-13 to 16): production filter, formerly branch `production_filter`

- `&production` (`prod_kc`, `prod_edge`), `src/hst_production.f90`: the mean
  shear produces only in the columns with sqrt(kx^2 + kz^2) >= prod_kc, a
  step or a smoothstep; no mode is damped and nothing depends on the shear
  direction.  Report, figures, decks, results and scripts:
  `doc.production/production_filter.md`, `doc.production/assets/`.  With the smooth edge (k_c =
  2 pi/sqrt 3, edge 0.3, box 15 x 2 x 5) q2 is independent of the shear
  direction within 3.4 % and the structure within the error bars; the
  sharp filter keeps 7-16 % in the level (lattice rows next to the cutoff).
- The branch is rebased on `main` 85d9cfe; the large-scale damping of
  session 16 (`&damping`) is unchanged and independent of the filter.
- Open: the square, taller box (10.5 x 2 sqrt 3 x 10.5, smooth edge; HoreKA
  job 5240934 running at the time of the push), angles above 45 deg, an
  unsteady shear direction with the filter (`doc.production/production_filter.md`
  section 6).

## Session 16 (2026-11-06 to 08): large-scale damping, merged into main

- The branch `damping_from_main` (doc.damping/DAMPING.md) added `src/hst_damping.f90`
  and the `&damping` deck group: a body force (hard mask or soft rate) on
  the x-z Fourier columns inside an ellipse of the shear frame, so that a
  box enlarged n times in x and z keeps the small box's length scale at
  any shear direction.  Verified with three Kelvin-mode decks (15-deck
  suite green on CPU and GPU).
- Campaign `~/Codes/hst/damping_campaign` (not in git; its README is the
  log): n = 2..5, four angles each, hard mask, plus soft rates 1, 3, 10 at
  n = 3; all at S t = 1400 on HoreKA (bin/hst-a100, `tools/horeka_group.slurm`,
  self-contained jobs because the login nodes' Lustre clients wedge).
  Result (doc.damping/DAMPING.md section 4): the structure (S* 6.2-6.3, -<u_par v>/q2
  0.16, b_ij, rho_ij) is angle independent within 2 % from n = 3 on and
  equals the small box at theta = 0; the level (q2, eps at fixed S*)
  still varies by 8-20 % and follows the number of lattice columns just
  outside the ellipse (a 1/n effect); soft damping removes 6-17 % of the
  dissipation and gives a weaker flow: the hard mask is the choice.
- The n = 10 check (2026-11-09; one A100 node per run, 7.5 h each,
  `tools/horeka_node.slurm`, nx = 479 because four pencils need nx + 1
  divisible by four): q2 0.116 / 0.115 at theta = 0 / 45, S* 6.29 /
  6.30, b_ij within 0.002: the level spread is 1 % (17 % at n = 5), as
  the lattice count in the band r < 1.1 predicts (66-70 columns at all
  angles).  Open: the swinging shear with the ellipse following it
  (doc.damping/DAMPING.md section 1).
  The branches `feature_honeycomb_from_main` (HONEYCOMB.md) and
  `feature_rotating_shear` (ROTATING.md) stay unmerged.

## Where things stand (end of 2026-10-05, session 13)

- **The production run is done** (FINDINGS.md "The production run at
  Re = 20000"): `examples/prod_re20000.in` (1536 x 1024 x 512, Re =
  20000) to S t = 100 on two A100 nodes in two segments of
  `jobs/horeka_prod.slurm` (jobs 5171460 and 5174814; 24 h and 27 h of
  queue for 11.85 h and 1.25 h of work), 132116 steps at 0.344 s/step,
  222 GB in `/hkfs/work/workspace/scratch/xt8786-hst/re20000` (20
  velocity and 20 pressure snapshots every 5 time units, the restart
  file; the workspace expires 2026-11-29, `ws_extend hst 30`).
  Statistics over S t = 30..100: S* = 7.4, -uv/q2 = 0.136,
  production/dissipation 1.005, Re_lambda = 143, dx/eta = 1.07, b_uu =
  +0.14.  Snapshots cost 19-29 s, restart files 9-18 s (twice 320 s in
  segment 2).
- **A bug found by the run and fixed:** `compute_cfl` never reset
  `cfl`, so the CFL-chosen step could only shrink (the run used dt =
  0.00074 where 0.00091 was allowed: 20% extra steps, always safe).
  Fixed-step decks were unaffected; safety net green; `~/hst` on HoreKA
  rebuilt with the fix.  Every earlier CFL-driven timing (the small
  runs, WP5's long run) carried the same handicap.
- **The 1e-4 between CPL's and our pressure** is the fourth-order
  y-truncation of the compact scheme (17.7x per halving of dy, in the
  highest y-modes; D1 and D2 are fourth order, D4 sixth; README
  corrected).
- **The H100 is gone for good**; HoreKA is being migrated.  Stale
  copies on HoreKA (`~/hst-y`, `~/hst-exp`, `~/hst-exp2`, `~/hst-base`,
  `~/hst-exp4`, `~/hst-exp5`) can go (`~/hst-y` holds the job outputs
  `hst-2node-517016*.out` that FINDINGS.md "Scaling" cites; copy them to
  `~/hst` first).
- **The post-processing is now Fortran** (`src/postpro/postpro.f90`, `make
  postpro`, `postpro.in`; FINDINGS.md "Post-processing in Fortran"):
  means, stresses, spectra and the six Reynolds-stress budgets per plane,
  text output, checked against the CPL chain to 5e-11 on one snapshot.
  Job 5183609 (`accelerated`, one A100 node, 40 min) runs it on the
  production run's snapshots 6..20 into `<run dir>/statistics_f90/`
  (`hst-<jobid>.out` in the run directory); the `dev_accelerated` queue
  was full of the user's jobs.
- **Pending at the end of the session:** job 5181558
  (`jobs/horeka_postprocess.slurm`, `cpuonly`, 4 ranks, `--mem=230gb`,
  6 h) runs the CPL chain on snapshots 6..20 of the production run
  (`NFMIN=6`, S t = 30..100); its output is `~/hst/hst-post-5181558.out`
  and `<run dir>/statistics/`.  It had been pending for over an hour
  when the session ended.

## The task

1. **Read the post-processing**: job 5183609 (Fortran, `statistics_f90/`:
   `stresses.dat` plane averages must give q2 about 0.083 and -uv/q2
   about 0.136, the box budgets printed at the end of its log should
   balance to a few per cent over 15 snapshots) and, as the cross-check,
   the CPL job 5181558: if it ran, `rms.dat`
   (plane averages must give q2 about 0.083 and, in its `uw` column =
   our u v, -uv/q2 about 0.136 over the 15 snapshots), `mean.dat`,
   `spectra.bin`, `uiuj.bin`, `mke.bin` (the budget: production,
   dissipation, pressure-strain per plane; its reader is in the CPL
   code's conventions, `statistics/README.md` of `hst-main` says
   nothing).  If it ran out of memory, `RANKS=2` (about 50 GB per rank
   at this size); if it timed out, split by `NFMIN`/`NFMAX`.  Put the
   numbers next to the `Runtimedata` ones in FINDINGS.md.
2. **Decide what the next run is.**  Candidates: (a) the same deck
   again with the CFL fix (20% fewer steps, one 12 h segment should
   reach S t = 100); (b) a higher Re on the same grid is not resolved
   (dx/eta = 1.07 already), so a higher Re_lambda needs a finer grid
   with the same shape: nx = 3 nz with ny = 2 (nx + 1)/3... in practice
   `nx = 767, ny = 1536, nz = 255` (dx = dy = dz = 0.0013, 3.4x the
   points, about 44 GB per GPU on 8 ranks: four nodes, or two with nx =
   nz = 511 and ny = 1024 as the 1024^3 benchmark but z over-resolved);
   eta ~ Re^(-3/4) says Re = 35000 for dx/eta = 1.1 on that grid; (c) the
   S2 or Stokes-layer variants of the deck (`&physics`), whose
   post-processing the CPL chain also knows.
3. **Later items unchanged:** the reduced-system gather for `npy > 2`
   (FINDINGS.md "Scaling": 18% of the four-node 1024^3 step), the I/O
   (one write of 8.6 GB took 320 s twice: MPI-IO hints), the cleanup of
   the HoreKA copies, the repeated `Runtimedata` line at a restart.

## Safety net (the third argument is npy)

```bash
tests/run_tests.sh build-cpu 2 && tests/run_tests.sh build-cpu 4 2 && tests/run_tests.sh build-cpu 4 4   # 12 runs each
tests/run_tests.sh build-gpu 2 && tests/run_tests.sh build-gpu 2 2
tests/regression.sh build-cpu 2 && tests/regression.sh build-cpu 4 2        # 50 steps of three decks at 1e-10
tests/regression.sh build-gpu 1 && tests/regression.sh build-gpu 2 && tests/regression.sh build-gpu 2 2
tests/crossbranch.sh build-cpu build-cpu 4 1 2 && tests/crossbranch.sh build-cpu build-cpu 4 2 1   # restart between npy values
ssh istmcetus 'cd ~/Codes/hst/homogenenousShearTurbulence && source env/istm.sh && make GPU=1 NCCL=1 BUILD=build-nccl -j8 && make GPU=1 NCCL=1 BUILD=build-nccl test -j8 && tests/run_tests.sh build-nccl 2 2 && tests/regression.sh build-nccl 2 2 && tests/run_tests.sh build-nccl 2 && tests/regression.sh build-nccl 2 && tests/crossbranch.sh build-nccl build-nccl 2 1 2'
```

The CPU build must be made in a shell that has *not* sourced
`env/istm.sh`, the GPU tests in one that *has*; `make test` rebuilds the
test programs; a flag change needs the objects removed.  Parallel Bash
calls share one working directory: absolute paths or `make -C`.  A
bit-identity check of a change that must not alter the numbers: the
`small` deck with the GPU build before and after (50 steps), `cmp` the
two `Dati.cart.out`.  nvfortran 25.9 rejects the names `kind` and `x` in
OpenMP clauses of any file that can see `hst_mpi`; an absent optional
dummy must not appear in a target region.  HoreKA: `rsync -a --delete
--exclude 'build-*' --exclude .git --exclude 'hst-*.out' ./ horeka:hst/`,
then `source env/horeka.sh gpu; make GPU=1 GPU_ARCH=cc80 NCCL=1`; never
rebuild a root while a job is queued on it (the production chain reads
`~/hst/build-gpu/hst` at every segment: rebuild `~/hst` only between
segments, or point the chain at a copy with `HST_ROOT`).  Scripted ssh to
HoreKA: `ssh -o BatchMode=yes -o ProxyCommand=false horeka ...`, one call
at a time; `ssh -O check horeka` says whether the master is alive; when
it is not, the user types `! ssh horeka true`.

## Opening message for the next session

```
Repository ~/Codes/hst/homogenenousShearTurbulence (one branch, main; on
HoreKA ~/hst = main), a GPU/CPU DNS for homogeneous shear turbulence with
x-z pencils times npy y slabs; read README.md, then NEXT_SESSION.md, then
FINDINGS.md from "The production run at Re = 20000" to the end.  Task:
NEXT_SESSION.md item 1 (the CPL post-processing of the production run),
then item 2 (decide the next run with me) unless I say otherwise.  Safety net
green after any code change (CPU, GPU, NCCL on istmcetus, the npy restart
round trip).  Do not modify ~/Codes/hst/channel or ~/Codes/hst/hst-main.
Commit each step; push at the end.  First thing: `! ssh horeka true` in
the prompt if `ssh -O check horeka` says the master is gone.
```
