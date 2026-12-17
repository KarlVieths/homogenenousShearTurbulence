# Robustness campaign: the production filter in HST (stages 1a to 3b), HoreKA2

Does the filtered flow depend only on Re_c and e once the box is large enough?  30 runs in eight stages (0.45 TB of
output), plus the baseline again (stage 0b, 4 runs) and the seed ensemble (stage 0, 4 runs), each changing one thing from the baseline: the square box (A_h = 6.06, A_yc = 2, e = 0.3, Re_c = 3000; the box
of `campaigns/square_seed_ensemble`).  Plan, decks, criteria and the checklist are those of the planning document
"Robustness campaign - production filter in HST" (24 Nov 2026).

**Cost.**  The document counts A100 GPU-hours (about 690 for these 30 runs, 735 with stage 0).  HoreKA2 has no A100: its GPUs are H100, H200
and B200.  With the H100 speed measured on HoreKA2 the study (stage 0 + stages 1a-3b) is about **425 GPU-hours on H100** (658 in the conservative reading), 326 (506) on H200 and 212 (328) on B200
if each run is its own job; if jobs hold whole nodes (four runs per node) the held time is larger, 146 node-hours on H100 (226) ... 73 on B200 (113).  The H200 and B200 figures are estimates, not measurements, and about 5 % higher with the merged code at `dt_stat = 0.01` ("After the device-memory fix").
**Which unit is billed is open**: the documentation says GPU hours, you were told node-hours; "Billing" below says how to find out in two minutes.
See "Cost on HoreKA2" below; the A100 column of the stage table is the document's.

**Two things from the documentation (read 25 Nov 2026) change the plan, details at the end:** the B200 nodes are ARM (Grace) machines, so their binary must be built on a B200 node
(`./compile-horeka2.sh` now builds each binary on the right kind of node), and HoreKA2 is shut down until about 4-7 December.

**To run it: two commands** (on a HoreKA2 login node, in the repository; settings once in `campaign.conf`: account, partition, workspace):

```
./build.sh              # one binary per GPU partition, each built and tested on a node of its kind; waits; exit status 0 only if all are good
./run_campaign.sh       # checks, copies the two campaign folders to the workspace, shows the plan (jobs, limits, node-hours), asks once, queues all 41 runs
```

`./build.sh && ./run_campaign.sh --yes` leaves out the question.  After that nothing needs you until the jobs have run (chained continuations
resume the long runs).  `./run_campaign.sh` is safe to run again at any time and is the repair: it submits only the runs that are neither finished, stopped,
failed nor in a pending or running job (a node failure, a cancelled job or a continuation that could not be submitted leave runs that resume from their
restart file; crashed runs wait for `--again`).  `./run_campaign.sh --status` counts the runs per stage; `--dry-run` shows the plan only; `--stages 0` queues
stage 0 alone, to look at its analysis first; `--test` queues the 8-minute tests.  What stays with you: the decisions the plan puts between the stages (the
question names them: the stage-0 analysis and the stage-1 review are skipped when everything is queued at once), the open items of step 1 below
(deck against your in-progress deck, billing unit, speed factor), the analysis, and copying the results off the workspace (no backup).
Not tested on HoreKA2 yet: the scripts were run here against a stand-in for Slurm (below, "What was tested here").
"How to run it: three steps" is the same procedure by hand.

**Stage 5 (the lower limits of the box, 44 runs, added 2026-12-17)** is queued with one command, `./run_limits.sh` (`export CAMPAIGN_DIR=...` first); see "Stage 5" below.

**Stage 0 is not here**: it is the seed ensemble, `campaigns/square_seed_ensemble/` (its four runs are the document's
`square_th30_s101` to `s104`; checked: mesh 168 x 165 x 252, L = 10.5 x 2 sqrt 3 x 10.5, re = 1000, S = cos 30 deg, s2 = sin 30 deg, e = 0.3,
seeds 101-104 as in the document's manifest).  It runs first and independently.  Its result (`seed_ensemble.csv`: sigma_seed and R) is the
input of the analysis here.  The baseline runs at 0, 15, 30 and 45 deg were planned to be those of the in-progress square-box campaign and not rerun.  Since 2026-12-07 **stage 0b** runs the baseline box again at
0, 7.5, 15 and 45 deg with the binary and the decks of this campaign ("Stage 0b" below); the 30 deg baseline is stage 0 (four seeds), 22.5 and 37.5 deg are stage 1d.

| stage | purpose | varies | runs | GPU-h (A100, document) | starts after |
|---|---|---|---|---|---|
| 0b | baseline again | the baseline box at theta = 0, 7.5, 15, 45 (one seed each) | 4 | 46 (estimate: 4 x 11.5) | none |
| 1a | convergence in A_h | A_h = 3, 4.5, 9 (theta 0, 30) | 6 | 70 | stage 0 |
| 1b | convergence in A_yc | A_yc = 1.5, 3 | 4 | 52 | 0 |
| 1c | A_xc != A_zc | 9 x 2 x 6 | 2 | 34 | 0 |
| 1d | remaining angles | theta = 22.5, 37.5 at the adopted box | 2 | 23 | 1a-c |
| 1e | resolution | 1.5 x grid, theta = 30 | 1 | 58 | 0 |
| 2 | edge | e = 0.15, 0.5 at A_h = 6.06 and 4.5 | 8 | 72 | 1a-c |
| 3a | laminar threshold | Re_c = 1000, 1500, 2000, theta = 0 (+ three runs to t = 2800, added 2026-12-07: Re_c = 2000 at A_h = 4.5, a second seed of Re_c = 2000, Re_c = 1750) | 3 (+3) | <= 35 | 1a-c |
| 3b | Re_c dependence | Re_c = 6000 at A_h = 6.06 (4 GPUs) and 4.5 | 4 | 346 | 1a-c, NCCL check |
| 5a | lower limit in A_h | A_h = 2.5, 2, 1.5, 1.25 (2 seeds) and 1 (1 seed), theta 0, 30, t_max 2800 | 18 | 46 (model, not in the document) | none |
| 5b | lower limit in A_yc | A_yc = 1, 0.75, 0.5 at A_h = 6.06 (2 seeds), theta 0, 30 | 12 | 51 | none |
| 5c | one side short | 6.06 x 2 x 1.5 and 1, 1.5 and 1 x 2 x 6.06; theta 0, 30 | 8 | 19 | none |
| 5d | the same at Re_c = 6000 | A_h = 3, 2, 1.5, theta 0, 30 | 6 | 76 | none |

## Files

| file | what |
|---|---|
| `manifest.csv` | one row per run (the document's columns, plus `est_mem_gb`, `est_disk_gb` and `t_max`, the window of the run: 1400 except for the three 3a runs added later, 2800); `est_wall_h` is in the document's A100 hours (divide by the speed factor for HoreKA2); written by `make_manifest.py` |
| `manifest_document.csv` | the document's manifest, verbatim (stages 1a-3b), the reference of `make_manifest.py --check` |
| `make_manifest.py` | the manifest from Re_c, the aspect ratios, e, theta (formulas of the document); `--adopt` another box for stages 1d, 2, 3; `--replicates` more seeds |
| `template.in`, `make_runs.py` | the deck template and the generator: `runs/<id>/hst.in` (an empty directory per run) |
| `check.py` | the pre-launch check of the decks against the manifest, the seeds and the seed ensemble's deck |
| `horeka2_runs.slurm` | the job: runs on one node, each on RUN_GPUS GPUs; resume, chaining, STOP file; refuses a binary of the wrong CPU architecture (header) |
| `submit.py` | the plan and the submission: groups the runs into jobs (longest first, by wall time on the GPUs they get), time limits, gates, `--test`, `--dry-run`; stage 0 (`--stages 0`) is the seed ensemble; submits only what is not finished or queued (below) |
| `status.py` | state, t, s/step, q2 and the laminar check of every run; `--summary` counts per stage |
| `../../build.sh`, `../../run_campaign.sh`, `../../campaign.conf` | the two commands above and their settings (`../../campaign-lib.sh` is shared code) |
| `analyse.py`, `hstlib.py` | the per-run statistics and the comparisons of the document (below) |
| `twopoint_campaign.sbatch` | the two-point correlations (`post/python twopoint`) of every run in one dev-cpu job, restartable (below) |
| `../../run_limits.sh` | stage 5 with one command: `run_campaign.sh --stages 5a,5b,5c,5d` with this stage's settings (gpu-b200, one job per run, SPEED 1.5) and the guard against a missing `CAMPAIGN_DIR` ("Stage 5") |
| `horeka2_2node.slurm`, `submit_2node.py` | stage 4, the one run on two nodes (Re_c = 30,000): its job script (resume, chaining, STOP file, GPU-memory log) and its submit helper; `submit.py` and `run_campaign.sh` leave it alone ("Stage 4", below) |

## How to run it: three steps

| step | what | wall time | done when |
|---|---|---|---|
| 1. Build and initial checks | env and builds, both campaign folders on the workspace, offline checks, the 8-minute tests (stage 0 and the timing pilot), the billing and chain checks | 1-2 h plus queue | stage-0 test shows four distinct seeds and a first q2 of about 0.116; the pilot gives a speed factor; the billing unit is known and a chain works |
| 2. Stage 0 | the four seed runs, then their analysis | 8-11 h on an H100 | `seed_ensemble.csv` read; the number of seeds per point is decided |
| 3. The rest | 3A: stages 1a, 1b, 1c, 1e; review; 3B: stages 1d, 2, 3a, 3b | days (cost: "Cost on HoreKA2") | `analyse.py` run on everything |

Placeholders in `<...>` are yours.  Everything runs on a login node except the jobs.  Commands are meant to be pasted one block at a time.

### Step 1: build and initial checks

**1.1 Variables** (put them in a file and `source` it in every new shell):

```
export HST_ROOT=/home/ka_istm/ka_th5982/hst-tools/hst
export HST_ACCOUNT=hk-project-p0024333
export WS=$(ws_find hst-1)         # /hfs2/work/workspace/scratch/ka_th5982-hst-1
```

**1.2 Space, queue, data**

```
ws_list                            # lifetime; at most 3 extensions of 60 days: ws_extend hst-1 60 (expiry is suspended during the shutdown)
/usr/lpp/mmfs/bin/mmlsquota -u $(whoami) --block-size G -C hk2n.scc.kit.edu hfs2-work    # workspace quota (GPFS: no `df`, no `lfs`); 250 TiB, 0.45 TB needed
squeue -u $USER                    # leftovers of earlier jobs? scancel them if you do not want them
kit_project_usage                  # granted and used hours of the project (cpu and gres/gpu)
```

* Workspaces have **no backup** and `$HOME` is 55 GiB: keep results that matter where they are backed up (`$PROJECT`, 10 TiB), at least `statistics/` of every run and the `analysis/` and `seed_*.csv` files (a few hundred MB).
* The **old HoreKA is decommissioned in December** and its file system is mounted on the HoreKA2 login nodes only (not on compute nodes): copy what you still need from it now, e.g. the in-progress
  square-box runs (the baseline of `analyse.py --baseline`, and the deck of step 1.5), with `/hfs2/data/SCC/migrate_data_hk_hk2.sh` or `rsync` on a login node.

**1.3 Code and builds**

```
cd $HST_ROOT && git status && git log --oneline -3
git fetch && git branch --show-current                      # main: since 2026-11-30 the only branch (production_filter is merged and deleted on origin)
                                                            # if it still says production_filter: git checkout main && git pull
git merge-base --is-ancestor f4f2e69 HEAD && echo "device-memory fix present"      # git pull first if not
./compile-horeka2.sh --status      # which builds exist, from which commit, 'STALE' if src/, Makefile or env/ changed since
./compile-horeka2.sh h100 h200 cpu # (re)build; add b200 once gpu-b200 is open; no argument = all of them
```

**Every binary built before 2026-11-25 must be rebuilt**: it leaks device memory, about 27 KiB per step per rank (about 8 GiB over the 300 000 steps of a baseline-box run, 12-13 GiB over the 460 000-510 000 steps of `1e` and `3b`), fixed in `f4f2e69` (`transpose_tile_kernel`, `src/hst_mpi.f90`; results bit for bit unchanged).  Builds made by hand have no `BUILD_INFO`, so `--status` cannot tell they are old: rebuild them all.

`compile-horeka2.sh` (the repository's build routine, rewritten 2026-11-25; tracked since `c9572b9`, so the `git pull` above brings it) submits **one build job per GPU type to
the matching partition** (`gpu-h100`, `gpu-h200`, `gpu-b200`), so that each binary is built on the kind of node it will run on (the B200 nodes are ARM Grace, the others x86-64), all in parallel, and waits for them; `cpu` is built where you run it.
Each job checks the node (GPU name and CPU architecture), builds into `build-gpu-<device>.new`, checks the binary's architecture, runs the repository's small deck for 20 steps on one GPU, writes
`build-gpu-<device>/BUILD_INFO` (commit, node, GPU, driver, compiler, modules) and only then replaces the old build (kept as `.old`).  A failed build leaves the previous binary alone; logs are in `build-logs/`.
Options: `--dev` (development partitions: one job at a time, 1 h limit; H200 has none), `--no-wait`, `--local <device>` (build here, as before; refused if the architecture does not match).  The job script copies `BUILD_INFO` into every run
directory (the commit of each run, as the planning document asks).

**1.4 Both campaigns side by side on the workspace** (the analysis reads `../square_seed_ensemble/seed_ensemble.csv`), and the offline checks:

```
cp -r $HST_ROOT/campaigns/square_seed_ensemble $HST_ROOT/campaigns/square_robustness $WS/
cd $WS/square_seed_ensemble   && ./check.sh decks
cd $WS/square_robustness      && python3 make_manifest.py --check manifest_document.csv && python3 make_runs.py && python3 check.py
```

(Both campaign folders are in the repository, on `origin/main`: `git pull` on HoreKA2 brings them; `rsync -a campaigns/square_robustness/ <login>:$HST_ROOT/campaigns/square_robustness/` only for edits that are not pushed.)  The last two commands end with `OK`.

**1.5 Compare with your in-progress square-box deck.**  The values the document marks "to confirm" are `nx ny nz`, `cflmax`, `dt_stat`, `amplitude`, `kpeak`:

```
cd $WS/square_seed_ensemble
diff <(grep -v '^!' <your-deck>/hst.in) <(grep -v '^!' runs/square_th30_s101/hst.in)
```

Only `seed` (and `S`, `s2_amplitude` rounding) should differ, and `amplitude` may (3.8e-4 is decided: "First q2 and the amplitude"; a different value in your deck changes only its transient).  If anything else differs, change `make_runs.py` of both campaigns, rerun both, and repeat 1.4.

**1.6 The 8-minute tests, one after the other** (`dev-gpu-h100` allows one job per user and one hour; wait for `squeue -u $USER` to be empty between them):

```
export HST_PARTITION=gpu-h100 HST_TEST_PARTITION=dev-gpu-h100

# (a) stage 0: four runs, one node
cd $WS/square_seed_ensemble && ./submit.sh test
./check.sh logs test               # four distinct seeds, first q2 about 0.116 in all four

# (b) timing pilot of the robustness grids
cd $WS/square_robustness
./submit.py --ids 1a-H9-t00 1c-R-t00 1e-B-res-t30 3b-H45-Rc6000-t00 --test
./status.py --base test ; grep -h s/step test/*/run-*.log | tail
```

Turn the s/step into the speed factor `F` (the manifest's `est_wall_h` is in the document's A100 hours; the number after the colon is the grid factor r):

```
for x in 1a-H9-t00:1 1c-R-t00:1 1e-B-res-t30:1.5 3b-H45-Rc6000-t00:1.68; do
  i=${x%%:*}; r=${x##*:}
  s=$(grep -ho '[0-9.]* s/step' test/$i/run-*.log | tail -1 | cut -d' ' -f1)
  e=$(grep "^$i," manifest.csv | cut -d, -f20)
  awk -v i=$i -v s=$s -v e=$e -v r=$r 'BEGIN{printf "%-20s %.4f s/step  speed factor %.2f\n", i, s, e/(s*304000*r/3600)}'
done
```

About 1.6 or more: the central estimates of "Cost on HoreKA2" hold; about 1.0: the conservative ones.  This is the first run of the current `main` (with the leak fix) on a GPU of HoreKA2: the factor measured with the older binary (1.58) is superseded by this one.

The tests also log the GPU memory (every minute): `./status.py --mem` shows, per GPU, the first and last sample in MiB and the growth per hour.  The peak is the real memory footprint of that grid (replace `est_mem_gb` of the manifest by it if it differs a lot); growth above a few MiB/h would mean the leak is back.  Use the number (the smallest of the four, if they differ) as `F` below.  Repeat (b) with `HST_TEST_PARTITION=gpu-h200` if you will use it (it has no dev partition: the 8-minute job just queues).

**1.7 Two cheap checks the documentation leaves open** (a few minutes of GPU each; also run one after the other):

```
# billing: what does one GPU for two minutes cost?
kit_project_usage                                          # note the numbers
sbatch --account=$HST_ACCOUNT --partition=dev-gpu-h100 --gres=gpu:1 --time=00:05:00 --wrap="sleep 120"
sacct -j <jobid> --format=JobID,Elapsed,AllocTRES%60       # one GPU, two minutes
kit_project_usage                                          # after a few minutes (may lag): about 0.03 GPU-hours used = billed per GPU ("Billing")

# chaining: a job that submits its own continuation (sbatch from a compute node is not documented); a normal partition, not dev
cd $WS/square_robustness
HST_TEST_PARTITION=gpu-h100 MAXSEG=2 ./submit.py --ids 1a-H3-t00 --test
grep -h "segment\|resume\|MAXSEG" logs/hst-rob-test-*.out   # "segment 2 submitted", then "GPU 0: resume", then "MAXSEG = 2 segments reached"
```

*Step 1 is done when* (a) shows four distinct seeds, (b) gave `F`, and 1.7 showed the billing unit and a working chain.

### Step 2: stage 0

```
cd $WS/square_seed_ensemble
export HST_PARTITION=gpu-h100
TIME=14:00:00 ./submit.sh          # one job, four runs; 7-11 h on an H100
squeue -u $USER ; ./status.sh      # t and s/step of every run
```

A run that the limit stops is marked `INCOMPLETE` and continues in a chained job on its own.  A node that fails the pre-flight check stops the job: resubmit with `export SBATCH_EXCLUDE=<node>`.  When all four are `DONE`:

```
python3 -c "import numpy" || module spider SciPy-bundle      # the system Python has almost no packages: load a Python/SciPy-bundle module, or a venv
sbatch --account=$HST_ACCOUNT --partition=dev-cpu --time=00:20:00 --wrap="module load <the module>; cd $WS/square_seed_ensemble && python3 analyse_seeds.py > analysis.txt"
```

(The login nodes allow only short processing on a few cores, so the analysis runs as a small job, or on your machine after `rsync` of `runs/*/hst.in` and `runs/*/statistics/`.)  Read `analysis.txt`.

`seed_ensemble.csv` (and the table in `analysis.txt`): `sd` is sigma_seed, `R` the factor by which to inflate the quoted errors.

* R below about 1.5 for the main quantities (q2, S*, L_eps, b_ij): one seed per point, go on.
* R of 2 or more: `cd $WS/square_robustness && python3 make_manifest.py --replicates 2 && python3 make_runs.py` (second seeds for stages 1-2), or longer runs, `python3 make_runs.py --tmax 2000`.

*Step 2 is done when* the number of seeds per point is decided.

### Step 3: the rest of the stages

**3A: stages 1a, 1b, 1c, 1e** (13 runs).  Put in the partition with idle nodes and `F` of step 1:

```
cd $WS/square_robustness
export HST_PARTITION=<gpu-h100|gpu-h200|gpu-b200>  F=<speed factor>
./submit.py --stages 1a,1b,1c,1e --speed $F --dry-run       # read the plan: jobs, time limits, node-hours and GPU-hours
./submit.py --stages 1a,1b,1c,1e --speed $F --ack stage0
squeue -u $USER ; ./status.py --stages 1a,1b,1c,1e
```

`submit.py` submits a run only if it is not `DONE`, `STOPPED` or in a pending or running job (every job carries its runs in its Slurm comment, `hst:<run>,<run>`, which `squeue -o %k` shows), so calling it again is safe; `FAILED` runs are skipped until `--again`.  `logs/submitted.tsv` is a history of the submissions.  When they are `DONE`, the **review**:

```
python3 analyse.py --baseline <run dirs of the baseline box at 0, 15, 30, 45 deg>    # -> analysis/*.csv and the report
```

Read `box.csv` (1a-c, 1e against the baseline, in units of sigma_seed), `resonance.csv`, `decorrelation.csv`.  If stage 1 adopts another box than the baseline, regenerate the decks that depend on it, before anything of stage 3B runs:
`python3 make_manifest.py --adopt <A_xc> <A_yc> <A_zc> && python3 make_runs.py`.

**3B: stages 1d, 2, 3a, 3b** (17 runs).  3b is 45 % of the work.  If it goes to a B200 (from December; the nodes are ARM), build and test there first:

```
cd $HST_ROOT && ./compile-horeka2.sh --dev b200   # builds ON a B200 node (1 h limit); the first run of this code on a B200 - see build-logs/ if it fails (env/horeka2.sh: module avail NVHPC, the ARM module tree may differ)
cd $WS/square_robustness
HST_TEST_PARTITION=dev-gpu-b200 ./submit.py --ids 1a-H9-t00 3b-H45-Rc6000-t00 --test    # then the speed factor as in 1.6 -> F_B200

./submit.py --stages 1d,2,3a --speed $F --ack stage0,stage1
./submit.py --stages 3b --gpus 1 --partition <gpu-b200|gpu-h200|gpu-h100> --speed <its factor> --ack stage0,stage1
```

`--gpus 1` puts `3b-B` on one GPU (it needs about 40 GB), which is cheaper and needs no NCCL check ("Things that differ").  3a at Re_c = 1000 may go laminar:

```
./status.py --stages 3a                  # flags LAMINAR when q2 < 1 % of the baseline's and falling
./status.py --stages 3a --stop-laminar   # touch STOP: the job ends that run, the others of the job continue
```

Finally `python3 analyse.py --baseline ...` again for the orientation, edge and Reynolds tables (`analysis/*.csv`).

### Rules

* Look at `./status.py --mem` an hour into the first production job of each partition: the memory of every GPU must be flat (the fix of `f4f2e69` was verified on a small GPU with MPI transport only; NCCL and HoreKA2 are untested).
* Never submit a run directory that another job is running in (`submit.py` guards its own submissions through the comment of the jobs, the job script through `ACTIVE_JOB` in the run directory; look at `squeue` after any manual `sbatch`, which has no comment and is invisible to the guard of `submit.py`).
* Keep a run and its chained continuation on one partition (the job resubmits itself into it).
* `--pack 1 --exact-gpus` (one job per run, only its GPU) is the cheap choice if the project is billed per GPU and up to four times as expensive per run if it is billed per node: decide after 1.7 ("Billing").  No `gpu-h200-8` (one node, the CUDA fault of `hkn1970`).
* Thursdays 7-9 a.m. are a regular reboot window (the docs do not say whether HoreKA2 is included): after a Thursday morning `./run_campaign.sh --status` shows them as `idle` (started, in no job) and `./run_campaign.sh` resubmits them.
* Heavy work (analysis, long `rsync`/`tar`) is not for the login nodes: use `dev-cpu` jobs or your machine.  No AI agents on the login nodes.
* A run goes wrong: `tail runs/<id>/run-*.log`; `FAILED` runs are retried with `./run_campaign.sh --again` or `./submit.py --ids <id> --again --ack ...` (resumes from `Dati.cart.out` if there is one).

## Cost on HoreKA2 (H100, H200, B200)

**Measured (H100, `gpu-h100`, `build-gpu-h100`, 15 x 2 x 5 grid 240 x 95 x 120, four runs per node, the `horeka2_kc_scan` campaign):**
0.052 s/step in the 8-minute test and 0.049, 0.054, 0.050, 0.050 s/step in the first real job (about 0.050).  The A100 figure for the same grid is 0.079 s/step
(`doc.production/assets/README.md`, 220 000 steps = 4.5 h), so the H100 is **1.58 times faster** there.  Nothing is measured on the grids of this campaign, nor on H200 or B200.

**The planning document's constant is not consistent with that grid.**  Its 4.85 ns per point-step (4 nx ny nz points) would give 0.053 s/step on the 15 x 2 x 5 grid on an A100,
against 0.079 measured.  Two readings, hence two cases below:

* *central*: large grids run more efficiently per point, the document's constant holds for these grids on an A100, and the H100 is 1.58 times faster than the document's A100 figures;
* *conservative*: the constant is about 1.5 times optimistic; the H100 then takes about as long as the document's A100 estimate (factor 1.02: the H100's 4.6-4.8 ns per point-step, from the 0.050-0.052 s/step above, against the document's 4.85).

The in-progress square-box run (s/step on its own grid) or the 8-minute timing pilot (step 1.6) decides between them.

**Speed factors against the document's A100 figures** (`--speed`): H100 **1.58** central / 1.02 conservative (measured grid, see above); H200 **2.05** / 1.33 and B200 **3.2** / 2.0 are
*assumptions*: 1.3 and 2.0 times the H100, from the memory bandwidth (4.8 and about 8 TB/s against 3.35 TB/s for the H100; the H200 has the H100's compute), for a code that is mostly bandwidth-bound.  Measure them.

**Billing: GPU-hours or node-hours?**  The accounting page says projects are granted "CPU hours and GPU hours" and `kit_project_usage` reports `gres/gpu`; node-hours appear only for the exclusive CPU partition.
The GPU partitions are in "Shared" mode (`--gres=gpu:1` is the minimum request).  You were told node-hours.  Step 1.7 settles it with a two-minute 1-GPU job.  Consequences:

* *per GPU* (as documented): jobs should hold only the GPUs they use: `./submit.py ... --pack 1 --exact-gpus` (one job per run).  Cost = the work: 425 GPU-hours on H100 (central), 326 on H200, 212 on B200.
* *per node*: four runs per node (the default), runs of similar length together; a job holds its node until its longest run ends.  Cost = the node-hour rows below (146 on H100, 112, 73).

The estimates below assume the release order of the document (stage 0; then 1a-c with 1e; then 1d, 2, 3a, 3b), `3b-B` on one GPU (it needs about 40 GB; the cards have 94, 141, 186 GB), and one unit per
node-hour or GPU-hour on every partition (a different rate for B200 would change that row).  `./submit.py ... --dry-run` prints both costs for the runs you select.

| | H100 central | H100 conservative | H200 central | H200 conservative | B200 central | B200 conservative |
|---|---|---|---|---|---|---|
| speed factor | 1.58 | 1.02 | 2.05 | 1.33 | 3.2 | 2.0 |
| baseline run (document: 11.5 h on an A100) | 7.3 h | 11.3 h | 5.6 h | 8.7 h | 3.6 h | 5.6 h |
| longest run (3b-B, one GPU) | 58 h | 90 h | 45 h | 69 h | 29 h | 45 h |
| **node-hours, stage 0 + 1a-3b** | **146** | 226 | 112 | 174 | 73 | 113 |
| same, if no GPU idled | 106 | 165 | 82 | 127 | 53 | 82 |
| critical path, unlimited nodes (3b-B on one GPU) | 3.4 d | 5.2 d | 2.6 d | 4.0 d | 1.7 d | 2.6 d |
| critical path with 3b-B on four GPUs | 2.3 d | 3.6 d | 1.8 d | 2.7 d | 1.1 d | 1.8 d |
| node-hours with 3b-B on four GPUs | 152 | 235 | 117 | 181 | 76 | 118 |
| **GPU-hours, one job per run** (billed per GPU) | **425** | 658 | 326 | 506 | 212 | 328 |
| GPU-hours held, four runs per node-job | 584 | 904 | 449 | 696 | 292 | 452 |

(The A100 reference of the same model: 231 node-hours.  Stage 0 is 7.3 / 11.3, 5.6 / 8.7 and 3.6 / 5.6 node-hours, one node.)  The critical path is stage 0, then the
longest of 1a-c, then the longest of 1d / 2 / 3, without waiting for your review of the stages in between.  With N GPUs the duration is at least the GPU-hours of work divided by N.

Work per stage in GPU-hours (central; stage 0: 29 / 22 / 14), with the wall time of the stage's longest run:

| stage | runs | H100: GPU-h / longest | H200 | B200 |
|---|---|---|---|---|
| 1a | 6 | 43 / 16 h | 33 / 12 h | 22 / 8 h |
| 1b | 4 | 33 / 11 h | 25 / 8 h | 16 / 5 h |
| 1c | 2 | 21 / 11 h | 16 / 8 h | 11 / 5 h |
| 1d | 2 | 15 / 7 h | 11 / 6 h | 7 / 4 h |
| 1e | 1 | 37 / 37 h | 28 / 28 h | 18 / 18 h |
| 2 | 8 | 45 / 7 h | 35 / 6 h | 23 / 4 h |
| 3a | 3 | 22 / 7 h | 17 / 6 h | 11 / 4 h |
| 3b | 4 | 180 / 58 h | 139 / 45 h | 90 / 29 h |
| total | 30 | 396 | 304 | 198 |

3b is 45 % of the work (Re_c = 6000).  A node is idle about 27 % of the charged time (H100 central) because it waits for its longest run: the runs of a job are sorted by length, and moving 1e to the later group changes the total
by less than 1 %.  With `3b-B` on one GPU the four 3b runs cost 58 node-hours together on an H100 (one node, the longest run 58 h), against 71 with `3b-B` on four GPUs (two nodes of 19.6 h and one node for the H45 pair; billed per GPU with one job per run: 180 against 221 GPU-hours):
one GPU is cheaper and needs no NCCL, but takes 58 h of wall time per run instead of 32 h.  The 2-day limit holds every run in one segment in the central case except `3b-B` on one GPU (58 h, two segments);
in the conservative H100 case `1e` (57 h), `3b-H45` (50 h) and `3b-B` (90 h) need a chained second job.  Memory: every run fits one card (the largest, 3b-B, about 40 GB).

`./submit.py <stages> --dry-run --speed <factor> --partition <partition>` prints the same numbers for the runs you select: the node-hours of each job (its longest run) and of the selection, and the idle share.
To express the manifest's `est_wall_h` in H100 hours instead of A100 hours, set `NS_POINT` in `make_manifest.py` to the measured value (about 3.1e-9 in the central case, 4.7e-9 in the conservative one) and rerun it.

### After the device-memory fix of 2026-11-25

The estimates above were made with binaries from before the fix (the H100 timing is from a build of 19 Nov).  What changed: `f4f2e69` is the leak fix.  The selective lift-up/Orr switch (`prod_lu`, `prod_orr`, `split_runtime.dat`; merged on 2026-11-25 as `d4ee453`) was moved out of `main` to the branch `selective-lu-orr` on 2026-11-30: it is not in the code of this campaign, and the measurements below that include it are marked.

* **Memory: the per-point figure stands, the leak is on top.**  The old binary leaked about 27 KiB of device memory per step per rank (extrapolated from 1500 steps on a small GPU): 7.8 GiB over the 304 000 steps of a baseline-box run, 11.7 GiB for `1e` (456 000 steps), 13.2 GiB for `3b` (512 000 steps) - on top of the footprint below, for every binary built before 2026-11-25.
  The footprint itself (`est_mem_gb`, 0.30 GB per million of 4 nx ny nz) is the measured peak of `examples/bench_1024.in` (nx = nz = 511, ny = 1024: 39.3 GB on each of 8 A100s = 314 GB for 1070 million points = 0.294 GB per million, FINDINGS.md "Scaling").  That run has 20 steps (the other benchmark decks 5-20),
  so the leak in it is 0.5 MB per rank, not the 39.3 GB: the number is not leak-inflated.  Production runs of the old binaries are the ones that carry the leak (the "a few GB" for the 220 000-step 15 x 2 x 5 run of `doc.production/assets/campaign/README.md` is 3.2 GB of footprint by this figure; the leak would add 5.8 GiB).
  The figure comes from 8 ranks with a distributed domain and NCCL buffers; a single GPU holding the whole domain may differ a little, which the pilot measures (`./status.py --mem`, step 1.6).  Every run fits one card (94, 141, 186 GB; the largest, `3b-B`, is 39 GB), so no decision changes.
* **Speed.**  The leak itself costs 54 small allocations per step (about 0.1-1 % of a step; not measurable without a GPU).  `main` writes no `split_runtime.dat` any more, so its statistics pass is that of the code from before the selective switch: the CPU timing below (one core, 63 x 128 x 63 grid, 40 steps; the machine is shared and some runs were 2-5 times slower under load, those are discarded; the scatter of the others is about 4 %)
  was taken with the switch's diagnostic and does **not** describe `main`: the code from before it took 2.74 s/step at `dt_stat = 0.01` (a sample every 2-3 steps); with the diagnostic 2.84-2.90 s/step at 0.01 (4-6 % more), 2.68 at 0.1 and 2.77 at 0.5.
  So the 4-6 % extra at `dt_stat = 0.01` does not exist in `main`, and what `dt_stat = 0.1` saves there (below the 4-6 %) has not been re-measured; on a GPU the cost of a sample (a reduction and a host copy) may differ anyway: the pilot decides.  The speed factors and the costs above stand either way (they are the pilot's to confirm); the H100 figure of 446 GPU-hours "with the old 0.01" is void.
* **Results are unchanged.**  Checked on 2026-11-30 against `main` (`2195fe5`): a CPU build of `main` and one of the campaign's commit `3337284` give byte-identical `Runtimedata`, `variances_runtime.dat`, `production_runtime.dat` and `Dati.cart.out` on deck `1a-H3-t30` (6 steps at `dt_stat = 0.01`, stdout identical apart from timings); the leak fix changed no result either.
  So the in-progress baseline runs, made with an older binary, remain comparable (if that binary wrote `statistics/`; the old campaign binary's layout is read too: "Analysis", units).  The damping masks that `main` has (`damp_rw`, `damp_delta`, `damping_families.dat`) are off in these decks.

### Sampling intervals: `dt_stat = 0.1`, `dt_field = 100`

From the time scales measured in the runs so far (S* = 7 and |S_tot| = 1 in all of them, so S t = t): the integral time is about one turnover, T_int = 7, and the bursting time is T_burst = 15-20 time units.

| what the analysis needs | limit | |
|---|---|---|
| autocorrelation time of q2 (about T_int = 7), block means | `dt_stat` <= T_int/10 = 0.7 | any value below |
| the bursting cycle (15-20) | `dt_stat` <= 2 | any value below |
| box-cycle lines of `<v^2>(t)`, harmonics 1-4 of the recurrence times L/(S_i L_y), the shortest 1.5 (`1a-H3`, theta = 0) | Nyquist at 4/T: `dt_stat` <= T/8 = 0.19 | **0.1** (also the grid of the spectrum in `hstlib.py`, no interpolation) |
| snapshots: independent fields are at least 2 T_burst = 40 apart | `dt_field` >= 40 | 100 is 5-7 bursts apart: independent |
| spectra windows (`exz<i>.dat`, one per `dt_field`) | enough bursts per window (a few) and several windows after t = 400 for convergence checks; the mean over all windows does not depend on `dt_field` | 100 gives 6 bursts per window and 10 windows (an upper bound of about 200 from the same argument) |

* **`dt_stat` 0.01 -> 0.1** (statistics every 22 steps instead of 2): the cost of the statistics drops (the CPU timing above gave 4-6 % at 0.01 against about 0.5 % at 0.1, but with a diagnostic that is no longer in `main`: the saving for `main` is smaller and not re-measured); `Runtimedata`, `variances_runtime.dat` and `production_runtime.dat` shrink from 140 000 to 14 000 lines per run (44, 17 and 28 MB to a tenth of that).  0.1 is the smallest value
  the box-cycle test needs; if you drop the harmonics 3 and 4 (`analyse.py` tests 1-4), 0.2 would do.  Samples per independent sample: 70 per T_int, 150-200 per burst.
* **`dt_field` stays 100** (the planning document's value).  The time scales only bound it, to between 40 and about 200; inside that range the choice is about disk.  200 would halve the snapshots (7 instead of 14, the output 0.45 TB -> 0.24 TB) with no runtime gain (a snapshot is a few seconds of writing per 30 minutes to a day of run) and nothing the analysis needs,
  but it is not worth it: the workspace quota is 250 TiB, a run costs hundreds of GPU-hours and a snapshot not written cannot be recovered.  The snapshots every 100 are also intermediate restart or start fields (as the earlier fields served as initial conditions in `kc_scan`), allow the physical-space two-point correlations the planning document mentions, and give 10 spectra windows after t = 400 instead of 5 for checks of convergence.
  `dt_save` (the restart file, overwritten) stays 100: a crash loses at most 100 time units, 1/14 of a run.
* **Errors of the means** (for the blocking check): the window t >= 400 (1000 time units) holds about 70 turnovers or 30-55 bursts.  A block of 50 is 7 T_int or 2.5-3.3 bursts: the standard error should plateau between block lengths 50 and 100; if it still rises from 50 to 100, use blocks of 100 (`--block 100`).
* Both campaigns have `dt_stat = 0.1` (`template.in` of the seed ensemble and of this campaign; the in-progress square-box run still has 0.01: statistics are unaffected, only the sampling differs).  The old value: `python3 make_runs.py --dt-stat 0.01` (`check.py` then flags the difference to the seed ensemble's deck).

## The runs of a job, time limits, chaining

Single-GPU runs go four to a node (one per GPU), runs of similar length together, as a job ends when its longest run ends.  The
time limit is the longest run's `est_wall_h` / `--speed` x 1.25, at most 2 days; a longer run ends at `wall_max` with a restart file
(`Dati.cart.out`, also every `dt_save = 100`) and the job submits its continuation (`INCOMPLETE`, up to 10 jobs; which runs need it: "Cost on HoreKA2").
The plan (`./submit.py ... --dry-run --speed <factor>`) prints, per job, its node-hours (the longest run's wall hours) and GPU-hours, and for the selection the cost both ways of billing ("Cost on HoreKA2").
`--pack 1 --exact-gpus` makes one job per run asking for its GPUs only: right if the project is billed per GPU, up to four times as expensive per run if it is billed per node.
`scancel` the pending job to stop a chain.

## Things that differ from the planning document or need a decision

* **3b-B on four GPUs is not needed on H100/H200/B200.**  The document's four GPUs are for memory (about 40 GB on an A100 card).  An H100 has 94 GB, an H200 141 GB, a B200 186 GB:
  `./submit.py --ids 3b-B-Rc6000-t00 3b-B-Rc6000-t30 --gpus 1` runs each on one GPU (58 h of wall time on an H100 in the central case, 45 h on an H200, 29 h on a B200 (estimates), against
  32 / 25 / 16 h on four GPUs) and needs neither the multi-rank launch nor the NCCL check; it is also cheaper, in node-hours and in GPU-hours (see above).  `submit.py` prints this note when it applies.
  The manifest keeps the document's four GPUs: the job is then `mpirun -np 4`, ranks = GPUs, and `3b` is gated on `--ack nccl` (the document: NCCL rerun with the filter, 2.5-3x faster than MPI's alltoall).
* **First q2 and the amplitude (decided 2026-12-01).**  Every deck starts with stage 0's first q2, 0.116: the small box's start, 1.3 times the q2 at which the filtered flow
  settles (0.089 in the 15 x 2 x 5 box, `doc.production`).  `make_runs.py` takes the seed decks' `amplitude = 3.8e-4` and multiplies it by sqrt(V_seed/V), since the random
  field's first q2 = <u_i u_i> is proportional to amplitude^2 Lx Ly Lz (measured with the code: 2099 amplitude^2 Lx Ly Lz within 3 %, independent of Re and of the mesh; the
  decks give 0.113-0.116, e.g. amplitude 7.7e-4 at A_h = 3, 2.6e-4 at A_h = 9).  The box is then the only thing that differs between the runs of stage 1 (with one amplitude
  for all, the start would follow the volume: a factor 9 across stage 1a).  At Re_c = 3000 the start is discarded with the first 400 time units; at low Re_c (stage 3a) it
  may decide whether the flow stays turbulent.  `check.py` verifies that every deck starts with stage 0's q2; to change the start, change `AMPLITUDE` in
  `../square_seed_ensemble/make_runs.py` and rerun both `make_runs.py`.  (Until 2026-12-01: one amplitude, 7e-4, chosen from q2/L_y in the units of an older binary ("Analysis",
  units); it started the baseline at 0.393, 4.4 times the settled level.)
* **Cost model.**  `make_manifest.py` recomputes `est_wall_h` in the document's A100 hours (4.85 ns per point-step, dt = 0.0046/r, 4 nx ny nz points, four-GPU efficiency 0.74): it reproduces the
  document's numbers except `1a-H3` (2.8 h against 3.5 h; the small grid is less efficient).  HoreKA2 has no A100: use `--speed` (above), and recalibrate the constants at the top from the in-progress run, as the
  document asks, and rerun it (and `make_runs.py` only if the grid changed).
* **Precision.**  The manifest holds the lengths, `re`, S, s2 in full precision (the document's has ten decimals): the baseline box is bit for bit that of the seed decks.
* **Deck values.**  `cflmax 0.7`, `dt_stat 0.1`, `dt_field = dt_save = 100`, `kpeak 8`, `t_max 1400` and the amplitude (scaled with the box volume: above) are those of `campaigns/square_seed_ensemble` (`dt_stat` differs from the in-progress run on purpose: "Sampling intervals")
  (`check.py` compares every deck with its deck in everything the manifest does not set).  Confirm them against the in-progress square-box deck (a checklist item of the document).
* **If stage 0 gives R >= 2**: more seeds per point, `python3 make_manifest.py --replicates 2` (stages 1-2 get `-r2` rows with seeds + 100), or longer runs,
  `python3 make_runs.py --tmax 2000`.  **If stage 1 adopts another box**, `python3 make_manifest.py --adopt <A_xc> <A_yc> <A_zc>` and `make_runs.py` regenerate 1d, 2-B, 3a, 3b-B
  for it (a deck whose run has output is not overwritten without `--force`).

## Stage 0b: the baseline again

The comparisons of the analysis (box convergence, orientation, edge, Reynolds number) need the baseline box at the same angle.  Stage 0b runs it: A_h = 6.06, A_yc = 2, mesh 168 x 165 x 252, e = 0.3,
Re_c = 3000, theta = 0, 7.5, 15 and 45 deg, one seed each (1001 to 1004), the same decks (generated from the same template and the same amplitude rule), binary and output layout as the other stages: `runs/0b-B-t00`,
`0b-B-t075`, `0b-B-t15`, `0b-B-t45`, each with `statistics/`, `fields/`, `p_fields/`, `run-<jobid>.log` and the marker files, and the job logs in `logs/`.  Stage 0 (the four seeds at 30 deg) is the baseline at 30 deg.
With stage 1d (22.5 and 37.5 deg, the baseline box at the adopted box) and stage 0 (30 deg) the baseline box then has all seven angles of the 7.5 deg grid of the small-box study (`doc.production/assets/campaign/box_3x2x1`), 0 to 45 deg.

Cost on a B200, measured on the same mesh: about 3.3 h and 8.3 GB of GPU memory per run, so about 13 GPU-hours for the four (about 14 GB of output each).  The stage needs no gate and no other stage:

```
cd $HST_ROOT && git pull
$HST_ROOT/run_campaign.sh --dry-run --stages 0b      # also adds the four rows to the workspace's manifest and the four decks to its runs/
$HST_ROOT/run_campaign.sh --stages 0b
```

`analyse.py` takes the stage-0b runs as baseline runs (found in `runs/0b-B-t*` by their parameters, whatever `--stages` selects) and, in the orientation table, as a family of their own (x(theta) - x(0 deg) of the baseline).
`./status.py` and `./run_campaign.sh --status` list the stage like the others.

## Stage 3a: the threshold probed further (added 2026-12-07)

The campaign's stage 3a ran Re_c = 1000, 1500 and 2000 at A_h = 6.06, theta = 0, one seed each, to t = 1400: 1000 and 1500 decayed, 2000 stayed turbulent (q2 = 0.058 against 0.089 at Re_c = 3000).  Close to a threshold,
survival can depend on the box, the seed and the length of the window, so three runs were added, all to t = 2800 (the manifest's `t_max` column, which `make_runs.py` writes into the deck and the cost estimate uses; 1400 everywhere else):

| run | what it tests | seed |
|---|---|---|
| `3a-H45-Rc2000-t00` | Re_c = 2000 in the A_h = 4.5 box (mesh 125 x 165 x 187, `re` = 666.7): does the threshold depend on the box? | 1101 |
| `3a-B-Rc2000-t00-r2` | a second seed of Re_c = 2000 at A_h = 6.06: was the survival luck? | 1102 |
| `3a-B-Rc1750-t00` | Re_c = 1750 at A_h = 6.06 (`re` = 583.3): narrows the interval between 1500 and 2000 | 1103 |

and the finished `3a-B-Rc2000-t00` is **extended** from 1400 to 2800 (same run and seed: does it decay late?).  The three runs are in the manifest after all other rows, so no seed of a finished run moved.

Cost on a B200, from the measured Re_c = 2000 run (2.6 h for 1400 time units on the baseline mesh): each new run 4.3 to 5.6 h if it stays turbulent and a few minutes if it decays, so 14 to 16 GPU-hours for the three, plus 2.6 h for the
extension: about 17 to 19 GPU-hours, under 3 if everything decays.  About 70 GB of output for the three runs.

```
cd $HST_ROOT && git pull
cd $CAMPAIGN_DIR/square_robustness/runs/3a-B-Rc2000-t00
grep "end of run" run-*.log            # the time at which the run ended
```

If that time is **below** 1400.0, move the t = 1400 files aside first: a resumed run restarts its snapshot counter one too low and would overwrite them (the analysis reads the spectra by their window times, so only these three files are at risk):

```
mkdir -p keep1400 && mv fields/field14.fld p_fields/pField14.fld statistics/spectra/exz14.dat keep1400/
```

Then extend the run and submit; `./run_campaign.sh --stages 3a` skips the finished and the failed 3a runs, so it queues the three new runs and the resumed one (the plan lists it as `(resume)`):

```
sed -i 's/t_max = 1400.0/t_max = 2800.0/' hst.in && rm DONE
cd $CAMPAIGN_DIR/square_robustness
$HST_ROOT/run_campaign.sh --dry-run --stages 3a       # 4 runs in 4 jobs; the manifest is extended by itself
$HST_ROOT/run_campaign.sh --stages 3a
```

Keep `SPEED=2.5`: the limits come out as 6.4 h (A_h = 4.5), 11.5 h (A_h = 6.06) and 5.8 h (the resumed run), above the expected 4.3 to 5.6, 5.3 and 2.6 h.  A faster `SPEED` would cut the A_h = 4.5 run off and chain it.  If a run decays, `./status.py --stages 3a --baseline-q2 <q2> --stop-laminar`
stops it early.

Analysis: `analyse.py` lists the new runs in `reynolds.csv` against the Re_c = 3000 run of their box (`1a-H45-t00` for A_h = 4.5; the second seed is its own row, replicates are not pooled).  For the window there are two options:
`--tend 1400` cuts every run at t = 1400, so that all runs are compared on the campaign's window, and, for runs that go beyond `--split` (default 1400), a table `window.csv` compares the means over [400, 1400] with those over [1400, end],
in units of their combined standard errors, with the q2 of the last 100 time units against the mean before (far below 1 is a late decay).

## Stage 3a: stopping a run that has gone laminar

`./status.py --stages 3a` flags a run whose q2 is below 1 % of the baseline's (default: the mean q2 of `seed_ensemble.csv`; `--baseline-q2` sets it) after t = 450 and falling.
`./status.py --stages 3a --stop-laminar` then writes `STOP` in its directory; the job ends that run within a minute (SIGTERM, marked `STOPPED`, its last
`Dati.cart.out` kept) and the others of the job continue.  Remove `STOP` and `STOPPED` to resume it.

## Analysis (`analyse.py`)

Per run (`analysis/results.csv`, `blocks.csv`): time means for t >= 400 with block errors, the error against the block length (25, 50, 100, 200), the autocorrelation time
of q2, the means from t >= 600; q2/(S lc)^2, eps/(S^3 lc^2), S*, -<u_par v>/q2, L_eps/lc, Re_lambda, b_par, b_vv, b_perp, <u_perp v>/q2, rho_par,perp, the unforced share of q2.
Comparisons, each printed and written as a csv:

| comparison | stages | what | criterion |
|---|---|---|---|
| box convergence (`box.csv`) | 1a-c, 1e | difference to the baseline at the same angle | within 2.8 sigma_seed |
| orientation (`orientation.csv`) | all | x(30 deg) - x(0 deg) of a family; the cross terms at 30 deg against zero | within 2.8 sigma_seed |
| box-cycle resonance (`resonance.csv`) | all | lines of the `<v^2>(t)` spectrum at Lx/(S Ly), Lz/(S2 Ly) and harmonics | no line (power ratio below 3) |
| box decorrelation (`decorrelation.csv`) | all | R(dx), R(dz) from the column spectra `statistics/spectra/exz*.dat` at half the box | close to zero (flag above 0.1) |
| edge (`edge.csv`) | 2 | quantities against e at A_h = 6.06 and 4.5, and the interaction with its error | a trend |
| Reynolds number (`reynolds.csv`) | 3a, 3b | Re_lambda, S*, L_eps/lc, q2 against Re_c; whether the flow stays turbulent | a trend |
| lower limits (`limits.csv`, `limits_orientation.csv`) | 5a-5d | per box and angle, the seeds pooled: the difference to the baseline (5d: to 3b-B) at the same angle, x(30 deg) - x(0 deg), R at half the box, whether the run stays turbulent | within 2.8 sigma_seed (scaled to the box volume and the window) |

sigma_seed is the `sd` column of `../square_seed_ensemble/seed_ensemble.csv` (rescaled to the normalised quantities and at least half its quoted error);
`--inflate` multiplies the quoted errors by R where no sigma_seed applies.  The baseline is the runs given with `--baseline` plus the stage-0 runs (30 deg), found by their parameters.
The decorrelation uses the column spectra rather than the 0.7 GB snapshots: it is the correlation of u_i u_i summed over components.  The resonance test is a power ratio
against the neighbouring bins of a Welch estimate (segments of 100 time units, harmonics 1-4); a strong line also leaks into the bins next to it.
**Units of the run-time files (fixed 2026-12-01).**  Until then `hstlib.py`, `status.py`, `../square_seed_ensemble/analyse_seeds.py` and `check.sh` read `Runtimedata`,
`variances_runtime.dat` and `production_runtime.dat` in the units of the old campaign binary of `doc.production` (box-height integrals, L_y/2 <.>, the dissipation without nu,
variances in the order uu ww vv uw), copied from its `analyse_small_box.py`; `main` writes averages per unit volume, the dissipation with nu, variances uu vv ww uw
(`hst_stats.f90`, `post/python/io.py`, `doc.production/production_filter.md` section 5).  The old reading gave q2/L_y, S* about Re_c/6 times too large, -<u_par v>/q2 and the
unforced share twice too large, and v and w swapped.  The readers now take `statistics/` (`main`) in its own units, and a run directory with the files beside `hst.in` (the old
campaign binary, e.g. an in-progress baseline run made with it) in the old ones, with a note (that binary also left the (0,0) column out: q2 0.1-0.3 % lower in filtered flows);
a directory with both layouts is refused.  Checked on output of the code (seven short CPU runs of campaign decks with 16 x and z modes, the filter at 0 and 30 deg,
2026-12-01): the energy budget d(q2/2)/dt = -S <G uv> - S2 <G vw> - eps closes through `hstlib.Run` to 0.04-0.3 % of the integrated eps (2-3 % in the 10.5 box at 0 deg
with 16 modes, 0.4-0.6 % when those are 32 or 48: resolution, not units; the old reading misses it by factors of 3-500), S* is 5-7, <v^2> < <w^2>, the old and the new layout
of the same run give the same series, and `analyse.py`, `analyse_seeds.py`, `status.py` and `check.sh logs` run on them.  Before that they had run on synthetic runs only (correlated noise, an injected line, a decaying run).

**Pressure snapshots.**  `p_fields/pField<n>.fld` is the pressure of the filtered equations since 2026-12-01: the rapid source is -(1 + G)(S i alfa + S2 i beta) v (the
advection's half on every mode, the production's half scaled by G, `hst_pressure.f90`).  Before, it was -2 (...) v in every column, so in the columns with G < 1 the rapid
pressure of a filtered run was too large by up to a factor 2; the velocity was not affected.  Pressure files of filtered runs made with an older binary (the in-progress
square-box runs) should be recomputed from the velocity (`build-*/postpro`, which uses the deck's `&production`); `post/cpl` (`compute_pressure`, budgets) does not know G.

## Two-point correlations of all runs (`twopoint_campaign.sbatch`, 2026-12-10)

R_ij(dx, dy, dz) of the velocity fluctuations from the full-field snapshots (`fields/`), for the comparison with Sekimoto, Dong and Jimenez (2016); the tool is
`post/python/tools/twopoint.py` (README of the repository, "Two-point correlations").  One job goes through the runs one after the other (the dev partitions allow one job at
a time): about 9 CPU-hours for the 37 runs of `manifest.csv` (560 snapshots, 500 GB, estimated from one measured run), so 20 to 40 minutes on 32 cores; the results, one
`<id>.npz` per run, are ~5 GB.

```
cd $CAMPAIGN_DIR/square_robustness && mkdir -p twopoint && cd twopoint     # logs and results land here
export HST_ROOT=~/hst-tools/hst
module load <the module with numpy>                                         # inherited by the job
sbatch --account=$HST_ACCOUNT --partition=dev-cpu --export=ALL $HST_ROOT/campaigns/square_robustness/twopoint_campaign.sbatch
```

Restartable: a finished `<id>.npz` is skipped, a result gets its name only when the run is complete; if the 55 minutes are not enough, submit again.  `IDS="<id> <id>"` selects runs
(and their order), `T_MIN`/`T_MAX` the snapshot window (default `T_MIN=99`: all snapshots), `EXTRA="--remove-plane-mean"` options of the tool (the variables are listed in the script).
The log of each run ends with the check of R(0) against `variances_runtime.dat`, the wrap-continuity ratio of every snapshot (about 1; the tool warns above 3).  A failed run (no
snapshot, unreadable file) is reported at the end and does not stop the others; the exit status is then 1.  Tested here with a stub setup of three small runs (success, a corrupt
snapshot, a run without snapshots, restart, `IDS`); not tested on HoreKA2 (the single-run job, `post/python/twopoint.sbatch`, ran there on 2026-12-10: `0b-B-t00`, 42 s on 16 cores).

## Stage 4: one run at Re_lambda = 100 on two nodes (added 2026-12-14)

**Why.**  The database overlaps Sekimoto, Dong and Jimenez (2016) only at Re_lambda = 50 (Re_c = 6000 gives 45); one more point at Re_lambda = 100 for them and for the channel flows.
Re_lambda = (q2/3) sqrt(15/(nu eps)) was measured at 32.2 (Re_c = 3000) and 45.4 (Re_c = 6000), so Re_lambda ~ Re_c^0.496 and Re_lambda = 100 needs Re_c ~ 29,500: **Re_c = 30,000**
(nu = 1e-4, `re` = 10000, extrapolated by a factor 5 in Re_c: the value of Re_lambda is a prediction, read it off the run).  Run `4-H45-Rc30000-t00`: A_h = 4.5, A_yc = 2, e = 0.3, theta = 0, seed 1201.

**The box and the length** (the statistics of the existing runs, `analyse.py`): the transient is over by t = 50-100 (so t0 = 100), the integral time of q2 is 7-10, snapshots 25 apart are
practically independent, and the scatter of a window mean falls as sqrt(2 tau / T) with the volume.  The 4.5 box has 1.35 times the scatter of the 6.06 box at equal T (volume), so for the accuracy
that T = 300 gives at 6.06 (q2, eps 1 %, Re_lambda 0.5 %, S* and <uv>/q2 0.15 %) the 4.5 box needs **T = 550: t_max = 650** (the transient t < 100 is discarded).  One-point statistics and the
correlations at r < 1-2 agree between the two boxes in the pairs run so far (0b-B / 1a-H45 at Re_c = 3000, 3b-B / 3b-H45 at 6000); the streamwise rho_uu tail beyond r ~ 2 is about twice as
large in the 4.5 box, so **the tail of R_uu(dx) is the one quantity not to take from this run**.  `dt_field = 25` (a new column `dt_field` of the manifest, default 100 for the other runs; the decks
of the 37 other runs are unchanged): 26 snapshots (t = 25, 50, ..., 650; none at t = 0), 23 with t >= 100.

**The grid and the two nodes.**  Mesh 703 x 926 x 1052 (the rule 701 x 925 x 1052 does not fit: the code needs nx + 1 divisible by the 4 x-z pencils of a node and ny by the number of nodes, with at
least 8 rows per slab; otherwise it falls back silently to one slab and exchanges across the nodes, 3 times slower in the A100 benchmark of `FINDINGS.md`); nz = 1052 pads to 3 nz -> 4096 in z.  N4 = 2.74 G
points, 4 pencils x 2 slabs of 463 rows, **103 GB per GPU of 186**.  `make_manifest.py` and `check.py` check the divisibility; the job script checks it again and sets `npy = 2` in the deck explicitly
(an explicit `npy` aborts when the grid does not fit, `npy = 0` would not).

**Cost** (`PERFORMANCE_B200.md`, 2.33 ns per point and step per B200, dt = 0.0070 / r^p with p = 1.0, 1.2, 1.4 and r = 5.62, parallel efficiency 90, 80, 65 % from the 2-node A100 benchmark):

| | steps | GPU-h | node-h | wall on 2 nodes | segments of 48 h |
|---|---|---|---|---|---|
| low | 0.52 M | 1030 | 257 | 5.4 days | 3 |
| central | 0.74 M | 1640 | 409 | 8.5 days | 5 |
| high | 1.04 M | 2840 | 710 | 14.8 days | 8 |

(`manifest.csv` carries the A100 model, 524 h on 8 A100, which is not the B200 figure.)  The first segment is the pilot: its s/step and dt (`Runtimedata`) fix the exponent; look at them
before the second segment starts, and stop the chain (`touch runs/4-H45-Rc30000-t00/STOP`) if the high case is the one.  Disk: 66 GB per velocity snapshot x 26 + the restart file 66 GB = **1.85 TB**,
plus the pressure files (1/3 more, 0.6 TB; the deck has no switch for them, `dt_field` sets both); the snapshots with t < 100 (t = 25, 50, 75) can be deleted.  Post-processing: `twopoint` takes about
5.6 CPU-hours per snapshot at this size (1.4 with `--dy-stride 4`): not a dev-cpu job of 55 minutes, use the normal CPU partition.

```
cd campaigns/square_robustness                                    # on a HoreKA2 login node (the ARM one for B200), HST_ACCOUNT, HST_PARTITION=gpu-b200
./submit_2node.py --dry-run                                       # the checks, the estimate, the sbatch command
./submit_2node.py --test                                          # 15 minutes on 2 nodes in test/ (normal partition: dev partitions have one node): ~2 GPU-h
./submit_2node.py --ack nccl                                      # the real job: 48 h segments, chained by the job script until t_max
squeue -u $USER;  ./status.py                                     # the run is in the manifest: state, t, s/step
```

`--test` has to show, in the log: `ranks = 8 (4 x-z pencils x 2 y slabs)` (the code took the 4 x 2 decomposition and not 8 pencils x 1 slab), NCCL as the transport, a step time of order 1-2 s on 8 B200, and the GPU memory
(`logs/gpumem-<jobid>.log`, every 10 minutes) near 103 GB; the job script refuses a GPU without CUDA or a binary of the wrong architecture on any node before it launches.  `submit_2node.py` asks
for `--ack nccl` for a real submission: a 4 x 2 decomposition over two nodes with NCCL was run only on the A100 nodes of the old HoreKA, never on HoreKA2.  Like `submit.py` it skips a run that is
DONE, STOPPED, FAILED (`--again`) or in the queue (comment `hst:<id>`, also on the chained jobs), and writes `logs/submitted.tsv`.

**Tested here**: `make_manifest.py --check` (the 37 other rows identical to the document), `check.py` (38 decks, also with a bad ny and a bad nx), `make_runs.py` (the 37 decks byte-identical),
`horeka2_2node.slurm` with stub `mpirun`, `sbatch`, `srun`, `squeue`, `nvidia-smi` (fresh start, wall-clock stop and chained continuation, resume from `Dati.cart.out`, `MAXSEG`, a bad mesh refused
before the launch, a failing run, another job active, STOP file, the GPU-memory log), `submit_2node.py` with the same stubs (dry run, `--test`, the gate, submission, queued / FAILED / `--again` / DONE,
a leftover `Dati.cart.out`).  **Not tested**: anything on HoreKA2; multi-node NCCL on B200; the speed and the dt exponent; that the code accepts `npy = 2` with this grid in a real run (the check is
the `ranks =` line of the log); the transient and the Re_lambda at Re_c = 30,000, which are extrapolated.

## Stage 5: the lower limits of the box (added 2026-12-17)

**Why.**  No box of stages 1a-1c is far from the baseline in the quantities of `box.csv`, so the campaign has not yet found where the finite box begins to matter.  The smallest box so far, A_h = 3, is the
only one that already shows something, and it is not clean: with sigma_seed from the four seeds of stage 0 (scaled to the volume and the window, `--transient 200`) `1a-H3-t00` is beyond 2.8 sigma in q2, eps and
L_eps (3.5-3.7), E_low (4.1), b_par (+6.2) and b_perp (-5.6), `1a-H3-t30` only in q2 (-2.4) and b_vv (-2.9), and the orientation split of the family is beyond 2.8 in nine quantities (3.4-8.3, with opposite signs at 0 and 30
degrees); the half-box decorrelation R(Lx/2) is +0.03 against <= 0.01 at 6.06.  With N = 4 seeds sigma_seed itself is uncertain by about 40 % and there are many comparisons (1c-R has S* at -3.8 sigma in a large box),
so this is a hint, not a result: stage 5 goes down in steps from A_h = 3 and tests both angles in every box.

**Where to expect it.**  The filter leaves the columns k_h < 0.7 k_c (e = 0.3) unforced and acts fully above 1.3 k_c; the columns of a box with G < 1 (G = 0):

| A_h | 6.06 | 3 | 2.5 | 2 | 1.5 | 1.25 | 1 |
|---|---|---|---|---|---|---|---|
| columns with G < 1 (G = 0) | 192 (56) | 44 (12) | - | 20 (4) | 8 (4) | 8 (0) | 4 (0) |

Below A_h about 1.4 no column is left entirely unforced, so the horizontal boxes of 1.25 and 1 are an end point and not a convergence test.  The two-point correlations of the existing runs (`twopoint`, `1a-H9`, `0b-B`,
code units, lambda_c = 1.73): rho_uu(dx) = 0.46 at 0.5, 0.17 at 1, 0.07 at 1.5, 0.04-0.05 at 2, 0.02 at 3 and 0.006-0.008 at 5.2 (a long tail); the spanwise correlations are gone within 0.3 with a weak lobe (+0.07)
at 1.5 (the streak spacing, 0.6-0.9 lambda_c); rho_vv(dy) = 0.17 at 0.5 and 0.03 at 1.  A box side that is a few lambda_c is a few correlation lengths in x, hence the first effect in x, then in z, and in y only below
A_yc of order 1.

| block | runs | varies | seeds | angles | t_max | meshes (nx x ny x nz) |
|---|---|---|---|---|---|---|
| 5a | 18 | A_h = 2.5, 2, 1.5, 1.25 (A_yc = 2), and A_h = 1 | 2 (1 for A_h = 1) | 0, 30 | 2800 | 69 x 165 x 104, 55 x 165 x 83, 42 x 165 x 62, 35 x 165 x 52, 28 x 165 x 42 |
| 5b | 12 | A_yc = 1, 0.75, 0.5 at A_h = 6.06 | 2 | 0, 30 | 1400 | 168 x 82 x 252, 168 x 62 x 252, 168 x 41 x 252 |
| 5c | 8 | one side short: A_zc = 1.5, 1 (`Z15`, `Z1`); A_xc = 1.5, 1 (`X15`, `X1`), the others as the baseline | 1 | 0, 30 | 1400 | 168 x 165 x 62, 168 x 165 x 42, 42 x 165 x 252, 28 x 165 x 252 |
| 5d | 6 | Re_c = 6000, A_h = 3, 2, 1.5 (A_yc = 2) | 1 | 0, 30 | 1400 | 140 x 277 x 210, 93 x 277 x 140, 70 x 277 x 105 |

Ids are `5<block>-<box>-s<n>-t<theta>` (`5a-H2-s1-t00`, `5b-Y05-s2-t30`, `5c-Z1-s1-t00`, `5d-H3-Rc6000-s1-t00`), seeds 1301-1344, e = 0.3, one GPU each, `dt_field` 25 (the other stages: 100).  The amplitude of the initial
condition is scaled as in every other box so that the first q2 is 0.116 (the decks give 0.108-0.118; the lowest, 0.108, is A_h = 1 at 30 degrees, a box with very few modes).  5a runs to t = 2800 because the windows of the small
boxes are noisy: the scatter of a window mean falls as 1/sqrt(volume x time), so the pooled mean of the two seeds (windows of 2600 after the transient, against 1200 of the baseline) has 1.2 (A_h = 2.5), 1.5 (2), 1.9 (1.5)
and 2.3 (1.25) times the scatter of one baseline run, and the single A_h = 1 run 4.1 times: an effect of three times the baseline's scatter is still seen at A_h = 1.5, one of ten times at A_h = 1.  Reference of 5a-5c: the baseline box at the same angle
(stage 0, 0b); of 5d: `3b-B-Rc6000` (the 5d analysis needs the 3b runs among the analysed ones, so do not restrict `--stages` to 5 there).

**Cost.**  The A100 model of `manifest.csv` gives 192 GPU-hours for the 44 runs (5a 46, 5b 51, 5c 19, 5d 76); with the B200 at 2.7 times that model (the measured 2.4-3.5 for mid-sized grids) about **70 GPU-hours**, and
about 130 if the small grids are only 1.5 times faster (latency-bound; the limits of the jobs assume that: SPEED 1.5).  The cost model has a floor of 0.012 s per step (`STEP_FLOOR`), which only the smallest grids reach.
Disk: 0.53 TB of snapshots and restart files, 0.7 TB with the pressure files.  The workspace of stage 4 (2.4 TB expected) and this one are the same quota: check `ws_list`/`du` before queueing.  44 jobs are below
HoreKA2's `MaxSubmitJobs` of 100 (with the chained job of stage 4 and whatever else you have queued).

```
export CAMPAIGN_DIR=<the workspace folder that holds square_robustness/>     # required: without it the runs would go to the workspace of campaign.conf
cd ~/hst-tools/hst && git pull                                                 # on the ARM login node, after build.sh has made build-gpu-b200/ (nothing to build here)
./run_limits.sh --test      # four 8-minute tests (A_h = 1, A_yc = 0.5, A_zc = 1, Re_c = 6000 at A_h = 3), ~0.5 GPU-h
cd $CAMPAIGN_DIR/square_robustness && python3 status.py --base test ; python3 status.py --mem ; grep -E "ranks =|written in|end of run|rror" test/*/run-*.log
cd - ; ./run_limits.sh --dry-run          # the plan: 44 jobs, one GPU each, limits from 1:36 h to 18:45 h
./run_limits.sh                           # asks once, then submits all 44 jobs (--yes: no question)
./run_limits.sh --status                  # per stage; again at any time: only runs neither finished nor queued are submitted; --again retries FAILED
```

The tests should show `ranks = 1`, a first q2 of 0.11-0.12, a step time of 0.01-0.03 s (the small grids are launch-bound; the 1a-H3 grid, as large as the 5d ones, measured 0.0175 s) and flat GPU memory.  `MAIL_USER=<address> MAIL_TYPE=FAIL,END ./run_limits.sh`
adds Slurm mail.  The wrapper refuses to run on an x86 login node when B200 is the partition (`ALLOW_X86=1` overrides), because a job inherits the login node's environment and the binary is aarch64.  Stage 5 has no gate
in `submit.py` (it needs nothing from the other stages) and can run at the same time as stage 4.

**Analysis.**  `python3 analyse.py --transient 200 --sigma ../square_seed_ensemble/seed_ensemble.csv` (the rest as for the other stages) prints "LOWER LIMITS" and writes `limits.csv` and `limits_orientation.csv`: per
box and angle the seeds pooled, the difference to the reference in units of the expected scatter (sigma_seed scaled with the volume and the window and divided by the square root of the number of seeds; * = beyond 2.8) for
q2, eps, S*, L_eps, b_par, b_vv, b_perp and the unforced share, the autocorrelation time of q2, the half-box decorrelation R(Lx/2), R(Lz/2), max |R|, and `surv`, the number of runs whose q2 over the last 100 time
units is above 0.1 of the baseline's (a run that has gone laminar).  The second table is x(30 deg) - x(0 deg) of each box in units of sigma.  The onset of confinement is the largest box (in the block's order) for which
two or more quantities are beyond 2.8 sigma in both seeds, or the orientation split is beyond 2.8 in two or more, or R(L/2) exceeds 0.1 (the criterion of `decorrelation.csv`); a box with `surv` below its n is the
laminar end.  5b answers the same for the height, 5c for the two sides separately (a short x costs more than a short z if the x tail is the issue), and 5d says whether the limit in units of lambda_c moves with Re_c.
The comparison has the weaknesses already named for the box convergence: sigma_seed is from four seeds, there are 8 quantities per box, and a sigma_seed scaled by the box volume assumes the scatter is statistical (1/sqrt(V T))
and not a change of the flow.

**Tested here**: `make_manifest.py` (the 37 rows of stages 0-3b identical to before, `--check` identical to the document), `make_runs.py` and `check.py` (82 decks), the first q2 of every deck, a CPU build with 1 rank for the new
meshes (both A_h = 1 decks for 0.5 time units, and A_h = 1.25, 1.5, 2 for 0.25, each with snapshot, pressure and restart files: exit 0; the five largest of the boxes tried, 5b-Y05 at both angles, 5c-X1, 5c-Z1 and 5d-H15,
ran 5 steps without an error, and then the 15-minute timeout stopped them: on a busy CPU they take 30-85 s per step), `submit.py` with a stub `sbatch` (44 jobs, `--gres=gpu:1 --ntasks-per-node=1`, the time limits above), `run_limits.sh` and `run_campaign.sh --stages 5a,...` in a clone with stub `sbatch`/`squeue`
(a refusal without `CAMPAIGN_DIR`, with a missing directory and on x86; the dry run; the sync of the 44 new manifest rows and decks to a workspace that has the older manifest; the submission; a second call
that submits nothing; a partly queued state that submits the missing four; `--test` with its four runs; mail options; `--status`), and `analyse.py` on stand-ins (existing runs under stage-5 ids: the table, both csv files).
**Not tested**: anything on HoreKA2 (the real step times of these grids, the GPU memory estimates, the time limits), a GPU run of any stage-5 deck, the limits block on real stage-5 data, and the claim that the first effect
appears in x before z and y (it is the reason for 5c, not a result).

## What was tested here, what was not

Tested without a cluster: the manifest against the document (identical in mesh, seeds, lengths, re, S, s2, gpus; only `1a-H3`'s cost estimate differs),
every deck (`check.py`), one step of the CPU build for nine of the decks (all grids up to 3b-H45; 3b-B and 1e were not run), `horeka2_runs.slurm` with
stub `mpirun`/`sbatch`/`squeue`/`nvidia-smi` (single-GPU runs, a four-GPU run, two runs of two GPUs, `wall_max` chaining with the GRES string, `STOP`),
`submit.py` with a stub `sbatch` (plan, gates, double submission, test mode).
The two-command flow (`build.sh`, `run_campaign.sh`, 2026-12-01) was run against a stand-in for Slurm (`sbatch`, `squeue`, `scancel`, `nvidia-smi`, a fake `mpirun` and `hst`, the real job script and the real `submit.py`) in a clone of the repository: the plan and the single question (also through a pseudo-terminal), the preflight refusals (no workspace, no binary, no `BUILD_INFO`, a binary from before `f4f2e69`, an unmapped partition), stage 0 through the shared job script, a full submission of 34 runs in 9 jobs, a second call (submits nothing), jobs that finish, stop at the wall clock and chain (comment and mail settings handed on), crash (the runs are `FAILED`, skipped, retried with `--again`), are cancelled or die (their runs are submitted again), a stale and a live `ACTIVE_JOB`, `squeue` refusing to answer (a real submission stops), one `sbatch` failing (the others go through, exit status 1), two calls at once (the second refused), `--stages`, `--test` (stage 0 in the seed folder's own `test/`), `PACK=gpu`, `GPUS_3B=manifest`, `build.sh` (devices and partitions from `campaign.conf`, `--no-wait`, refusal of a checkout without the leak fix; the build jobs themselves need a GPU node and ran earlier only against stubs).  Not tested: any of it on HoreKA2: that `sbatch --comment` and `squeue -o %k` behave as in the documentation, `ws_find`, a comma-separated `--partition`, `flock` on the workspace file system, and still `sbatch` from a compute node (the chain; the repair by `run_campaign.sh` covers a chain that does not work).  The plan also changed: runs are now sorted by their wall time on the GPUs they get, not by the manifest's `est_wall_h` (a 3b-B run on one GPU takes three times the manifest's value), which lowers the one-GPU plan of stages 1a-3b from 241 to 200 node-hours at speed 1.  Also tested with stubs: the architecture check of `horeka2_runs.slurm` (script and matching ELF accepted, an x86 ELF on a pretended aarch64 node refused).  `compile-horeka2.sh` ran with stub `sbatch`, `nvidia-smi`, `make`, `mpirun` (all three GPU targets in parallel, `--status` with a stale build, the `.old` swap, a B200 job landing on an H100 node, a failing make that leaves the old binary, `--local b200` on x86, `--dev`, `--no-wait`); the real compile on any node has not run.  Checked on 2026-11-30 against `main` (`2195fe5`): a CPU build of `main` and one of the campaign's commit `3337284`, deck `1a-H3-t30` for 6 steps at `dt_stat = 0.01`, give byte-identical `Runtimedata`, `variances_runtime.dat`, `production_runtime.dat` and `Dati.cart.out` (`main` writes no `split_runtime.dat`; the damping masks are off in these decks), so decks and `analyse.py` needed no change; the repository's `hst.in`, the smoke-test deck of `compile-horeka2.sh`, also runs on that build (3 steps).  Not tested: any of it on HoreKA2, the speed of these grids (the H100 numbers above are those of the 15 x 2 x 5 grid; H200 and B200 are
estimates), the multi-GPU run (NCCL with the filter), the memory estimates (`est_mem_gb` scales the document's two numbers).  HoreKA2 runs no jobs between 2026-11-20 and about 4-7 December.

## Facts from the HoreKA2 documentation that the plan relies on (read 25 Nov 2026, docs.nhr.kit.edu)

* **Shutdown** of all clusters 20 Nov - 4 Dec 2026 (expected; the migration page's chart runs to 7 Dec): jobs only ran until noon on 20 Nov.  Workspace expiry is suspended meanwhile.  Regular reboot window every Thursday 7-9 a.m.
* **Hardware:** `gpu-h100` 22 nodes x 4 H100 (94 GB, AMD EPYC, 64 cores); `gpu-h200` 13 nodes x 4 H200 (141 GB, AMD, 96 cores); `gpu-h200-8` 1 node x 8 H200 (Intel);
  `gpu-b200` 75 nodes x 4 B200 (186 GB) on **Grace ARM CPUs (144 cores)**, "operation will start in December 2026", ARM login nodes "coming soon" (x86 login: `hk2-x86.scc.kit.edu`).
* **Slurm:** all GPU partitions "Shared", 2-day limit, `--gres=gpu:N` (minimum 1), `--partition` and `--time` mandatory, `--account` only with several projects; `MaxSubmitJobs` 100; dev partitions: 1 h, 1 node,
  one job submitted per user, "do not misuse ... for chain jobs"; examples use `mpirun`.
* **Billing:** "CPU hours and GPU hours", `kit_project_usage` (cpu, gres/gpu); no weighting per GPU type stated.
* **Storage:** GPFS; workspaces `ws_allocate name 60` (60 days, 3 extensions), 250/270 TiB and 50 million inodes in total, no backup; `$PROJECT` 10 TiB with backup; `$HOME` 50 GiB; advice: few large files, one subdirectory per process.
* **Login nodes:** only short pre/post-processing; "No compute intensive tasks"; AI agents prohibited there.  System Python 3.9/3.11/3.12 with few packages; numpy via EasyBuild modules (`Python`, `SciPy-bundle`) or a venv.
* **Not in the documentation:** the CUDA error 999 / `hkn1970` problem (ticket: https://support.nhr.kit.edu/), `sbatch` from inside a job (our chaining: step 1.7), how GPUs are isolated in shared nodes, whether H100 and H200 can share a binary.
