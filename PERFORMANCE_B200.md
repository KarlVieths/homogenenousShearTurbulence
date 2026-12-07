# HST on NVIDIA B200 GPUs: measured performance for simulation sizing and cost estimates

Measured on HoreKA2 (KIT), partition `gpu-b200`, from 2026-12-05 to 2026-12-07, in the 30 production runs of the robustness campaign
(`campaigns/square_robustness/`) and its 8-minute timing pilot.  Report written on 2026-12-07.  The machine-readable table is
[`campaigns/square_robustness/performance_b200.csv`](campaigns/square_robustness/performance_b200.csv).

## 1. What to take away

All numbers are for **one B200 per run** (one MPI rank, no NCCL), the production filter on, `cflmax = 0.7`.  `N4 = 4 nx ny nz` is the number of
"points" used throughout (the unpadded physical grid, 2 nx x 2 nz x ny).

| quantity | value on one B200 | spread in the 10 measured grids (6.8 to 133 M points) |
|---|---|---|
| time per step | **2.33 ns x N4** | 2.09 to 2.78 ns (model within -16 % to +12 %) |
| GPU memory | **0.267 GB per M points x N4 + 1.5 GB** (about 0.30 GB per M above 25 M points) | model within +/-10 % |
| time step (CFL 0.7) | **dt = 0.0070 / r^1.4**, r = mesh refinement against the baseline density | dt = 0.0058 to 0.0076 at r = 1 (0.0088 at the lower energy of Re_c = 2000); three refined runs within 13 % |
| steps for t = 1400 | 160 to 240 thousand at r = 1; 350 to 400 thousand at r = 1.5 to 1.7 | |
| cost of a run | GPU-hours = steps x time per step / 3600 | model vs measured wall time: 0.73 to 1.15, rms 15 % |

* The 30 runs took **210 GPU-hours** in total (one GPU each); the longest took 31.4 h (283 x 277 x 424, 133 M points, 396 thousand steps, 39.8 GB).
* **GPU memory is flat** (0.0 MiB per hour) in all 30 jobs, up to 31 h long: no leak.
* An 8-minute pilot with four runs on one node predicted the production s/step to within 1 %.
* The campaign's cost model (`est_wall_h`, "A100 hours") overestimated the wall time by a factor 2.3 to 4.4 (typically 3): about 1.5 because the real time step (0.0070 at r = 1) is larger than its `0.0046 / r`,
  and about 2 because the cost per point is 2.33 ns against the model's 4.85 ns per point-step.  That factor is **not** a hardware speed-up; for the hardware ratio see section 5.

## 2. Setup

| item | value |
|---|---|
| machine | HoreKA2, partition `gpu-b200`; nodes with Grace ARM CPUs (aarch64) and B200 GPUs, reported by `nvidia-smi` as "NVIDIA GB200" (build log: node hk2n0210); 4 GPUs per node and 186 GB per GPU according to the documentation (not measured here) |
| jobs | production: one job per run, `--gres=gpu:1`, 8 CPU cores, `mpirun -np 1` (jobs 143089 to 143118); pilot: four runs at the same time on one node, one per GPU, 8 minutes (job 143083) |
| code | `main` at the time of the build (expected to include the commits of 2026-12-01), built on a B200 node with `make GPU=1 GPU_ARCH=cc100` (OpenMP target offload `-mp=gpu`, CUDA, cuFFT; `-gpu=maxregcount:168` for the line solver).  Compiler and modules: the default of `env/horeka2.sh`, NVHPC/25.9-CUDA-12.9.1.  **To add:** commit, compiler, driver from `build-gpu-b200/BUILD_INFO` on HoreKA2 (section 6) |
| numerics | Fourier in x and z (modes 0..nx and -nz..nz), compact finite differences in y (ny rows), 3/2-padded transforms of size 2 nxd x nzd with nxd = 3(nx+1)/2 and nzd = 3 nz, each rounded up to the next 2^a or 3 x 2^a ([hst_input.f90](src/hst_input.f90#L131)); three Runge-Kutta substeps per step |
| decks | production filter `k_c = 2 pi/sqrt 3`, shear of magnitude 1, t = 0 to 1400 time units, `cflmax = 0.7`, statistics every 0.1, a snapshot (velocity and pressure) and a spectrum every 100 time units, a restart file every 100; the mesh is 16, 47.5 and 24 modes per unit length in x, y and z times r = max(1, (Re_c/3000)^0.75) |
| what a "step" is | one full step (three substeps); s/step is the value the code prints, the same for all runs |

## 3. Results

### 3.1 All grids

Per group of runs with the same mesh (the two runs at theta = 0 and 30 degrees share a mesh, memory and, within 1 %, s/step).  `N4` in millions;
`s/step` is the mean of the runs' last logged value; `wall` is the mean elapsed time of the jobs (`sacct`, includes start-up and all output);
`steps` is wall divided by s/step (an upper bound: start-up and output are inside the wall time); `dt = 1400 / steps`; `manifest / actual` is the campaign manifest's estimate for one A100 divided by the wall time.

| group (runs) | grid nx x ny x nz | padded nxd x nzd | N4 [M] | GPU mem [GB] | s/step | ns per N4 | wall [h] | steps [k] | dt | manifest / actual |
|---|---|---|---|---|---|---|---|---|---|---|
| stage 1a, A_h = 3 (2) | 83 x 165 x 125 | 128 x 384 | 6.8 | 3.4 | 0.0175 | 2.55 | 0.89 | 183 | 0.00764 | 3.2 |
| stages 1a, 2 at A_h = 4.5 (6) | 125 x 165 x 187 | 192 x 768 | 15.4 | 6.2 | 0.0429 | 2.78 | 2.67 | 224 | 0.00625 | 2.4 |
| stage 1b, A_yc = 1.5 (2) | 168 x 123 x 252 | 256 x 768 | 20.8 | 6.7 | 0.0456 | 2.19 | 2.44 | 193 | 0.00727 | 3.5 |
| stages 1d, 2 at A_h = 6.06 (baseline mesh) (6) | 168 x 165 x 252 | 256 x 768 | 27.9 | 8.3 | 0.0595 | 2.13 | 3.27 | 198 | 0.00707 | 3.5 |
| stage 3a, Re_c = 2000 (1) | 168 x 165 x 252 | 256 x 768 | 27.9 | 8.3 | 0.0597 | 2.14 | 2.64 | 159 | 0.00881 | 4.4 |
| stage 1b, A_yc = 3 (2) | 168 x 247 x 252 | 256 x 768 | 41.8 | 11.5 | 0.0873 | 2.09 | 4.86 | 200 | 0.00698 | 3.5 |
| stage 1c, 9 x 2 x 6 (2) | 249 x 165 x 249 | 384 x 768 | 40.9 | 11.5 | 0.0988 | 2.41 | 5.53 | 201 | 0.00695 | 3.0 |
| stage 1a, A_h = 9 (2) | 249 x 165 x 374 | 384 x 1536 | 61.5 | 19.6 | 0.1640 | 2.67 | 10.94 | 240 | 0.00583 | 2.3 |
| stage 3b, A_h = 4.5, Re_c = 6000 (2) | 210 x 277 x 315 | 384 x 1024 | 73.3 | 21.3 | 0.1792 | 2.45 | 18.32 | 368 | 0.00381 | 2.8 |
| stage 1e, mesh x 1.5 (1) | 252 x 247 x 378 | 384 x 1536 | 94.1 | 28.4 | 0.2449 | 2.60 | 24.06 | 354 | 0.00396 | 2.4 |
| stage 3b, A_h = 6.06, Re_c = 6000 (2) | 283 x 277 x 424 | 512 x 1536 | 133.0 | 39.8 | 0.2802 | 2.11 | 30.85 | 396 | 0.00353 | 3.0 |

Notes: the group of stages 1d and 2 (baseline mesh) averages six runs at different edge e and theta; the Re_c = 2000 run uses the same mesh but a lower energy level, hence larger time steps.
Wall times by group use the job-to-run assignment of section 6.

### 3.2 Time per step

* On the ten distinct meshes, s/step is proportional to N4 with 2.33 ns per point-step, residuals between -16 % and +12 % (rms 10 %).  The number of points of the padded grid (2 nxd x nzd x ny) predicts worse (rms 19 %).
* The per-point cost is not constant: **2.09 to 2.19 ns** for the four meshes whose padded x length is a power of two (nxd = 256 or 512) and **2.41 to 2.78 ns** for the five with nxd = 192 or 384 (a factor 3 in the transform length);
  the smallest mesh (nxd = 128, 6.8 M points) has 2.55 ns, probably the cost of a GPU that is not full.  With ten meshes and size and shape mixed, this is an observation, not a tested rule;
  if a mesh is free to choose, `nx + 1` just below 2/3 x 2^a (nxd = 2^a after rounding) is worth a short test.
* The pilot predicted production: 0.1630 against 0.1640 (stage 1a, A_h = 9), 0.0978 against 0.0988 (1c), 0.2434 against 0.2449 (1e), 0.1786 against 0.1792 (3b, A_h = 4.5) s/step, a difference of 0.3 to 1.0 %.
  The pilot ran four jobs on a node; production ran single-GPU jobs that may have shared nodes with other users: no interference is visible, but that was not tested.

### 3.3 Memory

* Peak GPU memory (`nvidia-smi`, sampled every 600 s): 3.2, 5.8, 6.3, 7.8, 10.7, 10.7, 18.2, 19.9, 26.5 and 37.0 GiB for the meshes of table 3.1 in order of size (values in MiB in the CSV), constant over the whole run.
* Model: 0.267 GB per million points of N4 plus 1.5 GB, within +/-10 %.  Above 25 M points the plain 0.30 GB per million of the campaign README holds within 10 % (0.275 to 0.318); below it the fixed share grows (0.32 at 21 M, 0.41 at 15 M, 0.50 at 7 M).
* The largest mesh needs 39.8 GB, 21 % of the 186 GB of a B200.  By the model a single card holds roughly 650 M points (extrapolated: the largest measured is 133 M).
* Disk (estimated, not measured): a velocity snapshot is (nx+1)(ny+4)(2nz+1) x 48 bytes (3.25 GB for 283 x 277 x 424; the planning document gives about 3.2 GB), a pressure file a third of it; 14 snapshots, spectra and one restart file per run.

### 3.4 Time step and number of steps

At `cflmax = 0.7` the implied time step is 0.0058 to 0.0076 on the meshes of density r = 1, depending on box and energy level (the largest box, A_h = 9, has the smallest dt; the Re_c = 2000 run, with
less energy, the largest at 0.0088).  The refined runs are 0.0035 to 0.0040: mesh x 1.5 at Re_c = 3000 (stage 1e) and r = 1.68 at Re_c = 6000 (3b); dt r^1.4 is 0.0070, 0.0073 and 0.0079 for them, so dt = 0.0070 / r^1.4 is within 13 %.  The exponent is not 1,
probably because two effects act together, the smaller spacing and higher velocity peaks at higher resolution or Reynolds number (not investigated).  It rests on three runs; the campaign's cost model used 0.0046 / r.

### 3.5 Model against measurement (in sample)

A quick check of sections 3.2 to 3.4 combined (`s/step = 2.33 ns x N4`, `dt = 0.0070 / r^1.4`, r = 1.5 for 1e and 1.68 for 3b) on the nine distinct meshes
(the Re_c = 2000 run is left out: its dt belongs to a lower energy level):

| group | N4 [M] | model s/step | measured | model steps [k] | measured | model wall [h] | measured | ratio |
|---|---|---|---|---|---|---|---|---|
| stage 1a, A_h = 3 | 6.8 | 0.0160 | 0.0175 | 200 | 183 | 0.89 | 0.89 | 1.00 |
| stages 1a, 2 at A_h = 4.5 | 15.4 | 0.0359 | 0.0429 | 200 | 224 | 2.00 | 2.67 | 0.75 |
| stage 1b, A_yc = 1.5 | 20.8 | 0.0485 | 0.0456 | 200 | 193 | 2.70 | 2.44 | 1.11 |
| stages 1d, 2 at A_h = 6.06 (baseline mesh) | 27.9 | 0.0651 | 0.0595 | 200 | 198 | 3.62 | 3.27 | 1.11 |
| stage 1b, A_yc = 3 | 41.8 | 0.0975 | 0.0873 | 200 | 200 | 5.41 | 4.86 | 1.11 |
| stage 1c, 9 x 2 x 6 | 40.9 | 0.0953 | 0.0988 | 200 | 201 | 5.30 | 5.53 | 0.96 |
| stage 1a, A_h = 9 | 61.5 | 0.1432 | 0.1640 | 200 | 240 | 7.96 | 10.94 | 0.73 |
| stage 3b, A_h = 4.5, Re_c = 6000 | 73.3 | 0.1708 | 0.1792 | 413 | 368 | 19.61 | 18.32 | 1.07 |
| stage 1e, mesh x 1.5 | 94.1 | 0.2193 | 0.2449 | 353 | 354 | 21.49 | 24.06 | 0.89 |
| stage 3b, A_h = 6.06, Re_c = 6000 | 133.0 | 0.3098 | 0.2802 | 413 | 396 | 35.58 | 30.85 | 1.15 |

The model reproduces the wall time of these runs to between -27 % and +15 % (rms 15 %).  This is the data the constants were fitted on; a new configuration, especially
one with another energy level or filter, can be off by more.

### 3.6 Cost of the campaign

| stage | runs | actual GPU-h | share |
|---|---|---|---|
| 1a | 6 | 29.0 | 14 % |
| 1b | 4 | 14.6 | 7 % |
| 1c | 2 | 11.1 | 5 % |
| 1d | 2 | 6.7 | 3 % |
| 1e | 1 | 24.1 | 11 % |
| 2 | 8 | 23.7 | 11 % |
| 3a | 3 | 2.8 | 1 % |
| 3b | 4 | 98.3 | 47 % |
| **total** | 30 | **210** | |

Stage sums assign jobs to runs in submission order (section 6).  The plan computed with the pilot's speed factor (1.8) predicted about 345 GPU-hours (625 / 1.8, one job per run).
Stage 3b (Re_c = 6000) is 47 % of the cost; its two A_h = 6.06 runs are the critical path (30 to 31 h each, one segment, no chaining needed).

### 3.7 Runs that decayed

At Re_c = 1000 and 1500 (stage 3a) the flow decayed to q2 = 0, the jobs ended after 4 and 6 minutes, and their s/step (0.190 and 0.106) is 1.8 to 3.2 times that of a turbulent run on the same mesh (0.0597);
the cause was not investigated.  The Re_c = 1000 run is marked `FAILED` by the job script (it stopped at t = 1393.1, the Re_c = 1500 run overshot to 1402.3 and counts as done).  The likely reason is that the time step of a decayed flow
grows so much that the last step cannot land within half a step of `t_max`, i.e. an end that is normal but is classified as a failure; the tail of its log confirms or refutes this.  Do not use these two for sizing.

### 3.8 Energy and billing, as reported by Slurm

* The jobs' `AllocTRES` reports `energy` of 2.1 to 2.4 kW on average per job (1.81 GJ = 503 kWh in total); the four-GPU pilot reads 2.2 kW, the same as a single-GPU job.  The counter therefore looks like a **node-level**
  reading that does not scale with the number of GPUs used, and it cannot be attributed to one run.  For energy per run, sample `nvidia-smi --query-gpu=power.draw` inside the job.
* `billing` is 8 for a one-GPU job (8 cores) and 32 for the four-GPU pilot (32 cores); these two cases cannot show whether the weight is per core or per GPU.  The planned billing check (whether one GPU-hour costs one unit, or B200 hours are weighted) was not completed and
  `kit_project_usage` returned no rows, so the project-level cost of the campaign is not confirmed.

## 4. Sizing a new run

1. mesh: `n_i = round(d_i r L_i)` with d = (16, 47.5, 24) modes per unit length in x, y, z, r = max(1, (Re_c/3000)^0.75); `N4 = 4 nx ny nz`;
2. memory: `0.267 x N4[M] + 1.5` GB (must be below the 186 GB of the card, with some margin);
3. time per step: `2.33 x N4[M]` ms (2.1 to 2.8 depending on the mesh);
4. steps: `T / dt` with `dt = 0.0070 / r^1.4` (CFL 0.7);
5. GPU-hours = steps x time per step / 3600; add a few per cent for output (not separated here); jobs are limited to 2 days: longer runs chain through restart files;
6. disk: velocity snapshot `(nx+1)(ny+4)(2nz+1) x 48` bytes, pressure a third of it, times the number of snapshots plus one restart file.

**Worked example (extrapolation, nothing this large was measured).**  The baseline box at Re_c = 10 000: r = 2.47, mesh 414 x 406 x 622, N4 = 418 M points; memory about 113 GB (fits one card);
time per step about 0.97 s (0.87 to 1.16 s); dt about 0.00198, 708 thousand steps; wall time about 192 h = 8 days on one GPU (172 to 229 h), i.e. four or five chained jobs;
output about 10.2 GB per velocity snapshot and 3.4 GB per pressure file, about 200 GB per run.  A multi-GPU run (NCCL, not measured on B200) would shorten the wall time; it was not tested here.

## 5. Other hardware (indicative)

| GPU | grid | s/step | ns per N4 | source |
|---|---|---|---|---|
| A100 | 240 x 95 x 120 (10.9 M) | 0.079 | 7.2 | `doc.production/assets/README.md` (220 000 steps in 4.5 h) |
| H100 | 240 x 95 x 120 (10.9 M) | 0.050 | 4.6 | `campaigns/square_robustness/README.md`, four runs per node, binary of 19 Nov |
| B200 | 83 x 165 x 125 (6.8 M) to 168 x 123 x 252 (20.8 M) | 0.017 to 0.046 | 2.2 to 2.8 | this report |

At comparable sizes the B200 takes about 1.7 to 2.1 times less time per point than the H100 and 2.6 to 3.3 times less than the A100.  The grids are not identical and the per-point cost of the B200 varies by 15 % with the mesh,
so treat these ratios as +/-20 %.  A comparison on the same mesh needs the H100 and H200 builds, which did not complete (they stayed queued and were cancelled).

For scale: the code's largest case on record is the benchmark `examples/bench_1024.in` (1 070 M points, 8 A100 of 40 GB, 20 steps, no output; `FINDINGS.md`, "Scaling").  The largest production run here is
133 M points on one GPU for 396 thousand steps.  This report makes no comparison with the literature.

## 6. Limits of these data, open items

* **Build record.**  The commit, compiler, driver and module list of the binary are in `build-gpu-b200/BUILD_INFO` on HoreKA2; copy them into section 2.
* **Job to run assignment.**  Elapsed times come from `sacct`; each job was matched to its run by submission order (the plan sorts runs by length) and by the GPU memory of the job, which differs between meshes (two of them by only 14 MiB, told apart by submission order).
  Within a pair of runs at theta = 0 and 30 degrees the order is not known, so tables use pair means; stage sums can be off by a few tenths of an hour.  The commands in section 7 give the exact assignment from the run logs.
* **Wall time includes everything**: start-up, 14 snapshots with pressure, restart files, 14 000 statistics samples.  Their share was not separated; the commands in section 7 extract the snapshot time from the logs.
* **Shared nodes.**  `gpu-b200` is a shared partition; no controlled test of interference was made.
* **Single GPU only.**  Multi-GPU and NCCL on the B200 were not measured, so scaling is unknown.  H100 and H200 builds are missing for a same-mesh comparison.
* **One configuration family.**  Everything is the production filter at a given energy level (q2 about 0.09 at Re_c >= 2000); other flows can have other time steps.
* **Not measured:** disk use (`du`), power per GPU, the cause of the slow decayed runs, the project billing.

## 7. Reproducing and extending the table

From the campaign folder on HoreKA2 (`$CAMPAIGN_DIR/square_robustness`); the commands read the run logs and need no GPU.  The log commands were tested on logs of the same format; the `sacct` line was not run here.

```
# per run: steps, loop time, s/step (summed over chained segments), snapshot writes and their time, job ids
for d in runs/*/; do
  id=$(basename $d); jobs=$(ls $d/run-*.log 2>/dev/null | sed 's/.*run-\([0-9]*\)\.log/\1/' | tr '\n' ',')
  sed -n 's/.*end of run at time *\([0-9.]*\) after \([0-9]*\) steps; *\([0-9.]*\) s,.*/\1 \2 \3/p' $d/run-*.log |
    awk -v id=$id -v j=$jobs '{t=$1; n+=$2; s+=$3} END{printf "%-20s jobs %-12s t %-9s steps %-8d loop %.0f s  %.5f s/step", id, j, t, n, s, s/n}'
  grep -h "snapshots written in" $d/run-*.log | awk '{s+=$(NF-1); k++} END{printf "  snapshots %d, %.0f s\n", k, s}'
done

# peak GPU memory of a run, from its job id
awk '{sub("gpu0=","",$2); if ($2>m) m=$2} END{print m, "MiB"}' logs/gpumem-<jobid>.log

# elapsed time and energy of a job (exact assignment: the job id is in the name of the run log)
sacct -n -X -j <jobid> --format=JobID,Elapsed,AllocTRES%80
```

To add a measurement of another GPU or mesh: run the pilot of `README.md` step 1.6 (four grids, 8 minutes), add the s/step to the CSV, and compare with `2.33 ns x N4`.
To make the campaign cost model match this report, set the time per point in `make_manifest.py` to 2.33 ns (B200) and its time step to `0.0070 / r^1.4`.

## Appendix A: every run

s/step as printed by `status.py` (last logged value), final time reached, state of the job script and q2 over the last 50 time units of the run.  `FAILED*`: probably an end that is normal but classified as a failure, see 3.7.

| run | s/step | final t | state | q2, last 50 time units |
|---|---|---|---|---|
| 1a-H3-t00 | 0.01747 | 1400.0 | DONE | 0.0886 |
| 1a-H3-t30 | 0.01750 | 1400.0 | DONE | 0.0924 |
| 1a-H45-t00 | 0.04289 | 1400.0 | DONE | 0.0898 |
| 1a-H45-t30 | 0.04284 | 1400.0 | DONE | 0.0829 |
| 1a-H9-t00 | 0.16418 | 1400.0 | DONE | 0.0906 |
| 1a-H9-t30 | 0.16384 | 1400.0 | DONE | 0.0895 |
| 1b-Y15-t00 | 0.04549 | 1400.0 | DONE | 0.0890 |
| 1b-Y15-t30 | 0.04566 | 1400.0 | DONE | 0.0918 |
| 1b-Y3-t00 | 0.08706 | 1400.0 | DONE | 0.0905 |
| 1b-Y3-t30 | 0.08748 | 1400.0 | DONE | 0.0862 |
| 1c-R-t00 | 0.09912 | 1400.0 | DONE | 0.0889 |
| 1c-R-t30 | 0.09850 | 1400.0 | DONE | 0.0879 |
| 1d-B-t225 | 0.05928 | 1400.0 | DONE | 0.0927 |
| 1d-B-t375 | 0.05953 | 1400.0 | DONE | 0.0906 |
| 1e-B-res-t30 | 0.24489 | 1400.0 | DONE | 0.0877 |
| 2-B-e015-t00 | 0.05925 | 1400.0 | DONE | 0.1008 |
| 2-B-e015-t30 | 0.05926 | 1400.0 | DONE | 0.0962 |
| 2-B-e050-t00 | 0.05978 | 1400.0 | DONE | 0.0799 |
| 2-B-e050-t30 | 0.05969 | 1400.0 | DONE | 0.0788 |
| 2-H45-e015-t00 | 0.04304 | 1400.0 | DONE | 0.1004 |
| 2-H45-e015-t30 | 0.04301 | 1400.0 | DONE | 0.0989 |
| 2-H45-e050-t00 | 0.04296 | 1400.0 | DONE | 0.0785 |
| 2-H45-e050-t30 | 0.04290 | 1400.0 | DONE | 0.0802 |
| 3a-B-Rc1000-t00 | 0.19017 | 1393.1 | FAILED* | 0.0000 |
| 3a-B-Rc1500-t00 | 0.10567 | 1402.3 | DONE | 0.0000 |
| 3a-B-Rc2000-t00 | 0.05974 | 1400.0 | DONE | 0.0576 |
| 3b-B-Rc6000-t00 | 0.28036 | 1400.0 | DONE | 0.0878 |
| 3b-B-Rc6000-t30 | 0.27998 | 1400.0 | DONE | 0.0873 |
| 3b-H45-Rc6000-t00 | 0.17922 | 1400.0 | DONE | 0.0902 |
| 3b-H45-Rc6000-t30 | 0.17920 | 1400.0 | DONE | 0.0890 |
