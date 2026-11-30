# Selective suppression of the lift-up and of the Orr energy transfer

The production filter ([production_filter.md](production_filter.md)) multiplies the production of
the columns with `k_h < prod_kc` by a weight `G(k_h)`.  The production of a Fourier column has two
mechanisms, and the filter acts on both with the same weight.  This extension gives each its own:

| mechanism | in the equations | weight |
| --- | --- | --- |
| lift-up: the tilting of the mean vorticity by `v`, the source of `eta` | `(S2 i alfa - S i beta) D0 v` in the `eta` equation | `glu = prod_lu * G(k_h)` |
| Orr energy transfer: the tilting of the wavevector, the part of the `d2v` equation that is left when the lift-up is gone | `-(1 - gorr) (i alfa S + i beta S2) D1 v` added to the `d2v` equation | `gorr = prod_orr * G(k_h)` |

With the defaults (`prod_lu = prod_orr = 1`) the code is the production filter as it was.  With
`prod_kc = 0` (`G = 1`), `prod_lu = 0` removes the lift-up everywhere (classical SS-HST otherwise),
`prod_orr = 0` the Orr transfer.  The study this serves (switch-off runs from a saved field of the
reference run, ensembles, spectral maps) is the run protocol of sections 6 and 7 below; what is
implemented and tested is sections 1 to 5, the switch times of section 9, the column set of the Orr weight of section 10, and the
ensemble tool of 7.1.

Numbering follows the implementation guide this was written from; the code refers to the sections
below.

## 1. Deck parameters

`&production`, in addition to `prod_kc` and `prod_edge`:

| parameter | meaning | default |
| --- | --- | --- |
| `prod_lu` | `lambda_LU`, weight of the lift-up | 1 |
| `prod_orr` | `lambda_Orr`, weight of the Orr energy transfer | 1 |
| `prod_lu_start` | time from which `prod_lu` applies (before it the lift-up has the weight `G` alone), section 9 | `-huge`: from the start |
| `prod_orr_start` | the same for `prod_orr` | `-huge`: from the start |
| `prod_orr_set` | the columns `prod_orr` applies to: `'all'`, `'2d'` (the 2D modes) or `'non2d'` (the others), section 10 | `'all'` |

Values outside `[0, 1]` are accepted (negative reverses a transfer, above 1 amplifies it) with a
warning.  The run header prints the weights when either differs from 1, and the number of columns
with a weight below 1 (over all ranks, of `(nx + 1)(2 nz + 1) - 1`, the `(0, 0)` column not counted), the
columns the weights of the deck weaken once they are in effect.  A start time is printed too, and the log of
the run says when the weights change (section 9).

```fortran
! no lift-up, classical SS-HST otherwise
&production  prod_kc = 0.0, prod_edge = 0.0, prod_lu = 0.0, prod_orr = 1.0 /

! no Orr energy transfer, in the production-filtered box
&production  prod_kc = 3.6276, prod_edge = 0.3, prod_lu = 1.0, prod_orr = 0.0 /
```

## 2. Weight arrays

`hst_production.f90` builds `glu = prod_lu*gprod` and `gorr = prod_orr*gprod` (module `hst_params`,
same shape and index convention as `gprod`), and maps them to the device with `gprod`.  They hold the
weights *in effect*: `prod_lu*gprod` from `prod_lu_start` on (from the start by default), `gprod` alone
before it, rebuilt and copied to the device when a switch time is reached (section 9).
`gprod` stays: the statistics of the production filter use it for the forced and the unforced
range.

## 3. Equations

In `buildrhs_prepare` (`hst_equations.f90`), per column:

* `eta`: the lift-up source is multiplied by `glu(iz, ix)` (it was `gprod`);
* `d2v`: `expl = -g*unkn - (1 - gorr(iz, ix)) (S i alfa + S2 i beta) D1 v` (it was `1 - gprod`).
  `expl` is stored in `oldrhs`, so the next substep carries it with `ODE(3)`.  The large-scale
  damping term `-g*unkn` stays as it was; both terms use the `S2` of the substep.

The `(0, 0)` column is untouched (`alfa = beta = 0` makes both terms vanish).

## 4. Run-time statistics: `statistics/split_runtime.dat`

Written at `dt_stat` for every run without a Stokes layer (a new file starts with a `#` header line;
a restart appends).  Per unit volume, as `Runtimedata`:

| column | quantity |
| --- | --- |
| 1 | time |
| 2, 3 | `E_tor`, `E_pol` |
| 4, 5 | `P_LU`, `P_Orr`: the full mechanisms (unweighted) |
| 6, 7 | `gP_LU = sum glu P_LU`, `gP_Orr = sum gorr P_Orr`: what enters the budget |
| 8 | `diss` (as `Runtimedata`) |
| 9, 10 | `P_LU` over the columns with `k_par = 0`, `P_Orr` over those with `k_perp = 0` |
| 11 | `E_00`, the part of column 2 that is the `(0, 0)` column |

With `a = S alfa + S2 beta`, `b = S beta - S2 alfa` (`|(S, S2)| k_par` and `|(S, S2)| k_perp`),
`kh^2 = alfa^2 + beta^2`, and the amplitudes `u, v, w` of a column with `k_h > 0`:

```
P_Orr = -(a/kh^2) Re <(alfa u + beta w) v*>      P_LU = -(b/kh^2) Re <(beta u - alfa w) v*>
E_tor = <|beta u - alfa w|^2>/(2 kh^2)           E_pol = <|u|^2 + |v|^2 + |w|^2>/2 - E_tor
```

(continuity gives `D v = -i alfa u - i beta w`, so no derivative is needed), summed with the weights
of the other statistics (`ix > 0` twice, `dyl` in `y`).  Then

```
P_LU + P_Orr = -S <uv> - S2 <vw>                   (the production of Runtimedata)
d/dt (E_tor + E_pol) = gP_LU + gP_Orr - diss       (no large-scale damping, no Stokes layer)
```

Two choices the guide does not make:

* **The `(0, 0)` column.**  Its horizontal velocity has no `k_h` to split with.  It is the `k_h -> 0`
  limit of the toroidal part and enters `E_tor` with its fluctuation about the box mean (the
  fluctuation of `Runtimedata`), so that `E_tor + E_pol = energy` holds to round-off; column 11 is
  that part.
* **`k_par = 0`, `k_perp = 0` (columns 9, 10).**  Columns where one mechanism acts alone
  (`P_Orr` vanishes at `a = 0`, `P_LU` at `b = 0`).  The condition is `|a| <= 1e-9 |(S, S2)| k_h`
  (`|b|` for the other): for `S2 = 0` the columns `ix = 0` and `iz = 0`; with `S2 /= 0` only the
  columns that are exactly aligned with the shear (a lattice coincidence), so these two columns
  carry information for `S2 = 0` only.

The sums are made by one separate kernel (`split_sums`), so the existing statistics are not touched.
Spectral maps of `P_LU`, `P_Orr`, `E_tor`, `E_pol` over `(kx, kz)` (guide section 4.3) are not
written: they are to be made from saved fields in post-processing.

## 5. Tests

All of them in `tests/run_tests.sh`: 58 runs (the 34 that existed and 24 new), all passing on the
CPU build (gfortran, 4 min) and on the GPU build (nvfortran 25.9, GTX 1650, `cc75`, 1 rank);
`tests/regression.sh` has two more decks (five, at 1e-10, on both).  The multi-GPU and NCCL builds are
not tested.

### 5.1 Kelvin modes

`test_kelvin_s2` takes the weights as `prod_lu G`, `prod_orr G` **computed from the deck** (the
smoothstep written out in the test), not read from `glu` and `gorr`, and fails if the solver's arrays
differ from them.  With the arrays as the reference the test could not see a construction error in
`hst_production.f90` (the filter is left out of `glu`: all 19 decks passed until this was found by
the seeded-bug audit, 5.5).  For any `S2(t)`

```
v(t)   = v0 (k0^2/k^2)^((1 + g_Orr)/2) E(t)
eta(t) = E(t) [eta0 - i g_LU int (S kz - S2 kx) (k0^2/k^2)^((1 + g_Orr)/2) dt]
```

`tests/kelvin_ref.py` is the independent reference: `Mode` has `g_lu` and `g_orr`; `Mode.ode` (and
`reference_split`) integrates the `(v, eta, ky)` equations of the guide with DOP853 instead of the
closed form (`--selftest`: agreement 1e-10 or better for all the weights below).

Decks `tests/decks/kelvin_split_<mode>_<weights>_<S2>.in`, mode `a` (`kx = 0`) and `b`
(`kx = 2 pi/15`, `kz = 2 pi/5`), weights `(g_LU, g_Orr)` = `lu0orr1` (0, 1), `lu1orr0` (1, 0), `mix`
(0.5, 0.3), `S2` oscillating (`S T = 5.25`, 10 and 4 periods, 8 samples per period) or constant
(`6` and `8` time units): 12 decks.  Also:

| deck | what |
| --- | --- |
| `kelvin_split_a_mix_filter`, `b_mix_filter` | the weights 0.5, 0.3 times a smooth filter (`G` = 0.417 and 0.222): `g` is `lambda G`, not `lambda` |
| `kelvin_split_b_outside` | `prod_lu = -0.5`, `prod_orr = 1.4` (the warning; a reversed lift-up, an amplified Orr transfer) |
| `kelvin_split_b_zero_osc` | `prod_lu = prod_orr = 0` without the filter: no energy gain |

All 19 pass at `tol = 1e-5` (`5e-5` for the three order decks of 5.2; largest error 2.7e-6, in the energy of
`a_lu1orr0_osc`); the four decks
with `csv` (`a_mix_osc`, `b_mix_osc`, `a_mix_filter`, `b_mix_filter`) are also checked by
`kelvin_ref.py --compare`.

### 5.2 Order of accuracy

`order_a_orr0`: `kx = 0`, `prod_orr = 0` (the extra `d2v` term alone), `v`; `order_b_eta`: `kx /= 0`,
weights (1, 0.5), `eta`; `order_b_eta_g547`: (0.547, 0.547), `eta`.  `nu = 1e-12`, `dt` = `T/32`, `T/64`,
`T/128` (`S T = 1.75`, two periods), `ny = 256`.  New `&kelvin` options of `test_kelvin_s2`:
`order_qty = 'v' | 'eta'` and `order_fine_min` (the criterion on the finest pair only, 2.8).
Observed order of the finest pair: 3.01, 2.95, 2.96.

`ny = 256`, not 128, for the `eta` decks: at `ny = 128` the finest pair gives 2.48 (a spatial error of
about 1e-8 at the finest level); at 256 it is 2.95 and at 512 2.99.  `kelvin_checks.py order` also
takes `--glu`, `--gorr`, `--qty eta` and `--eta0` for runs made outside the suite.

### 5.3 Budget in a nonlinear run

`split_budget_ny64.in` and `_ny128.in` (`15 x ny x 15`, `Re = 200`, `S2 = 0.3 + 0.5 sin(pi t)`,
weights 0.5, 0.3 times the filter `kc = 6`, `edge = 0.3`, `exact_shift`), checked by
`tests/split_budget.py`:

| check | result |
| --- | --- |
| `E_tor + E_pol = energy` | 4e-14 (relative) |
| `P_LU + P_Orr = -S uv - S2 vw` | 3e-14 (relative to the peak) |
| budget residual / max `|dE/dt|` | 7.9e-4 at `ny = 64`, 1.4e-4 at `ny = 128` (ratio 5.7) |
| the budget without the weights (`sum P_LU + sum P_Orr - diss`) misses by | 165 and 943 times as much |

Two things the guide did not expect:

* **`exact_shift = .true.` is needed.**  In a linear run with the default shift the residual is
  `O(dy^2)` (9.2e-3, 2.2e-3, 5.5e-4 at `ny` = 32, 64, 128) and is the same for the unweighted,
  unfiltered solver (8.3e-3, 2.0e-3, 4.9e-4): it is the `D0` weighting error documented at
  `shear_shift`, not the weights.  With `exact_shift` it is 2.6e-4, 1.7e-5, 3e-6 (weights 0.5, 0.3).
* **The residual does not depend on `dt`.**  At `ny = 64` it is 1.68e-4, 1.81e-4, 1.85e-4 for
  `deltat` = 0.004, 0.002, 0.001 (`dt_stat` = 5 steps): it is the discretisation in `y`, which is why the
  test requires it to fall with `ny`, and not with the time step.

### 5.4 Regression

* **GPU: bit for bit.**  The final field of `small_prod.in` (the production filter with the weights
  at 1) is identical, byte for byte, to that of the binary built from `production_filter` before the
  change.  The run-time statistics differ at 1e-16, as between two runs of the old binary (the
  reductions on the device are not deterministic).
* **CPU: not bit for bit, and cannot be.**  The FFTW plans are made with `FFTW_MEASURE`: two pairs of
  runs of the old binary differ by 0 and 7.4e-15 (relative), the old binary against the new by
  7.5e-15 to 8.6e-15, the same level.  `tests/regression.sh` compares at 1e-10.
* `tests/reference/small_prod.fld` is from the **old** binary (the same deck without `prod_lu` and
  `prod_orr`); `small_split.fld` is from this code and guards later changes only.
* **`prod_kc = 0`, default weights, against `main`** (binary built from `main`; decks `small` and
  `small_s2x`, no `&production` group): the final fields are bitwise identical on the GPU and differ by
  5e-15 (relative) on the CPU, the planning noise.  The 34 runs that existed pass unchanged.

`tests/test_split_stats.f90` checks every column of `split_runtime.dat` against a reference summed
the other way round (box mean subtracted from the field first, plain loops, `S2 = 0` and `S2 = 0.3`) to
1e-14, and on 1, 2 and 4 ranks (x-z pencils and y slabs) the file agrees with one rank to 3e-13.

### 5.5 Seeded bugs

`tests/split_bug_audit.py` plants each bug by exact text replacement in a scratch copy, builds,
runs the 19 Kelvin decks (or the budget run), and gives the margin = largest error / tolerance:

| bug | detected by | margin |
| --- | --- | --- |
| `glu`, `gorr` swapped | 17 of 19 decks (`a_lu0orr1_osc`: eta) | 1.6e7 |
| `(1 - gorr)` written as `gorr` | 18 of 19 | 5.4e5 |
| extra term not stored in `oldrhs` | 15 of 19 and the order decks | 1.0e5; order 0.0 |
| `der(iy, 0, j)` for `der(iy, 1, j)` | 15 of 19 | 5.4e5 |
| `s2now` missing in the extra `d2v` term | 15 of 19 | 2.7e5 |
| `s2now` missing in the `eta` source | 8 of 19 (`b_lu1orr0_const`) | 9.6e4 |
| `glu = prod_lu` (no `G`) | the two filter decks | 9.8e5 |
| `gorr = prod_orr` (no `G`) | the two filter decks | 3.8e4 |
| `eta` source uses `gorr` | 17 of 19 | 2.5e7 |
| statistics: `gP_LU` with `gorr` | budget | 12.6 |
| statistics: `P_Orr` sign | identity of `P` | 1e11 |
| statistics: `(0, 0)` column left out of `E_tor` | identity of `E` | 3e9 |
| statistics: `P_LU` with `a` for `b` | identity of `P` | 5e10 |

* A term missing from `oldrhs` is not a first-order scheme, as the guide expects: the term is then
  integrated with the wrong total weight, the scheme is inconsistent, and the observed order is 0.
* `S1` (a wrong weight in the sum `gP_LU`, `gorr` for `glu`, 0.3 against 0.5) is the least visible
  bug of all, with 12.6 over the budget tolerance.

The table is from the CPU build, and is the audit run on the final tree.  The device mapping of `glu` and `gorr` (the last row of the guide's
table) needs the GPU build; two planted variants, run on the GTX 1650:

| variant | result |
| --- | --- |
| `glu`, `gorr` not mapped at all | **passes**: the arrays are mapped implicitly at every kernel launch, so the numbers are right and only the speed would suffer; no test can see it |
| mapped before they are filled (a stale device copy) | fails on every deck tried: errors 0.06 to 1 in `v`, `eta`, energy (the CPU build passes) |

so a stale mapping is caught by running the suite on the GPU, as the guide expects, and a missing one is
not a correctness problem with this compiler.

## 6. Run protocol

Not part of the code: reference run (3:2:1, `Re_z = 1000`, `S2 = 0`, to `S t = 2000`, a field every
`Delta (S t) = 50` after 200), switch-off runs restarted from it with only `&production` changed
(first RK substep does not use `oldrhs`: changing the weights at a restart is clean; during a run
only at a step boundary, which is what `prod_lu_start` and `prod_orr_start` do: the switch-off can also be
made inside one run, section 9; the history before the switch is then in the same files and `ensemble`
takes `--t-switch`), `split_runtime.dat` and fields at `Delta (S t)` = 0, 5, 10, 20, 50, 100, 200,
300 after the switch; one pilot realisation per set, 8 and then 16.  Nothing of it has been run.

## 7. Post-processing

`python3 -m post.python ensemble RUN1 RUN2 ... --tau-max 300 --dtau 1 -o ens.dat` aligns runs on
`tau = t - t_switch`, interpolates onto a common grid and writes the mean and the standard error of
`q2`, `diss`, `uv`, `vw`, the anisotropy `b_ij` and the split quantities `E_tor`, `E_pol`, `P_LU`,
`P_Orr`, `gP_LU`, `gP_Orr` (`--selftest`: three synthetic runs of known mean).  `S*` is not
written (its normalisation is a convention).  The maps of 7.2 (over `(k_par, k_perp)`) need the snapshots
and are not made.

## 8. Extensions (not done)

Band-shaped weights (replace the scalars in `fill_weights`, the place where `in_orr_set` of section 10 already makes the weight of a column depend on it; the kernels do not change), a
ramp `lambda(t)` instead of the step of section 9 (the weights become scalars times `gprod` in the kernels,
or `update_production_weights` is called at every stage), more than one switch of a mechanism, separate weights on the
`S` and `S2` parts of each term, the Stokes layer (not combined with the weights).

## 9. Weights that take effect at a time: `prod_lu_start`, `prod_orr_start`

The switch-off of section 6 does not need a restart: in one run, a mechanism has the weight `G` alone
(the production filter as it is, 1 without it) until its start time and `prod_lu G` (`prod_orr G`) from
it.

```fortran
! lift-up as it is until t = 2000, then removed; the Orr transfer untouched
&production  prod_kc = 0.0, prod_lu = 0.0, prod_orr = 1.0, prod_lu_start = 2000.0 /

! both, at different times, in the filtered box
&production  prod_kc = 3.6276, prod_edge = 0.3, prod_lu = 0.0, prod_orr = 0.0, prod_lu_start = 2000.0, prod_orr_start = 2100.0 /
```

The default start time, `-huge`, is "from the start" (the code is as it was, also after a restart).  A
start time before the time of a restart is in effect from its first step; one after it switches at its
time, so the same deck can be restarted at any time (a SLURM segment).  The weights are a function of the
time alone: nothing about the switch is in the restart file.

**How.**  `update_production_weights(t)` (`hst_production.f90`) rebuilds `glu` and `gorr` on the host and
copies them to the device when a switch time has been reached; otherwise it does nothing, so it costs a
comparison per step.  It is called at the start of each step (`timestep`), by `outstats` (so that a
statistics row shows the weights in effect at its time: at a switch time the new ones), and after the
restart has set the time.  A step has one set of weights, those of its start.

`production_clip_dt(t, dt)` is applied in `new_timestep` of `hst.f90`: the step that would cross a switch
time is shortened to end on it (the time step of the CFL or `deltat` is the upper bound).  So the switch is
always at a step boundary and the three RK substeps never see a jump (the first substep does not use
`oldrhs`; the order in time stays 3).  A switch time is "reached" within `1e-9 max(1, |t_s|)` (the clipped
step ends on it up to round-off); a switch time already reached cuts nothing.  One step per switch is
shorter than usual, nothing else changes.  The log says it:

```
   production weights from time      2000.000000000: lift-up   0.0000,  Orr transfer   1.0000  (times the filter G)
```

with the weights now in effect, when they change after the start.

**Not done.**  Switching on a mechanism that was off (the weight before the start time is `G`, not an
input), a second switch of the same mechanism, a ramp (section 8).  `tests/kelvin_checks.py order`, the stand-alone
script, knows nothing of switch times; the order test across switches runs in `test_kelvin_s2`.

### 9.1 Tests

* **Kelvin modes** (`test_kelvin_s2`, decks `kelvin_split_sw_*`, `kelvin_split_order_sw_b_eta`): the reference is
  piecewise in time, `v = v0 E (k0^2/k_s^2)^pb (k_s^2/k^2)^pa` after the switch of the Orr weight at
  `t_s` (`p = (1 + g_Orr)/2` before and after, `k_s = k(t_s)`) and `eta = E [eta0 - i v0 int g_LU(t) b(t) F(t) dt]`
  with `F = v/(v0 E)`, the integral cut at the switch times.  The decks: the lift-up or the Orr weight
  1 to 0 after three periods (`kx = 0`); both switching at different times inside a filter (so that the weight
  before is `G`, not 1); constant `S2` with the switch times in the opposite order to the mechanisms; a
  start time at and before the start of the run, and one after its end; and the order of accuracy of `eta`
  with two switches (observed 3.00 and 2.99 in the finest pairs, required 2.8).  Errors are 1e-7 against the
  tolerance 1e-5, as in the other decks.  After **every step** the weights of the solver (on the device) are
  compared with the deck's for that step, computed independently from the deck and taken at the middle of the
  step (a switch time is on the grid, so the middle is unambiguous): a weight updated on the host only, a
  step late or early, or for the wrong mechanism, fails there.  The test does not cut its steps (it
  steps on a fixed grid), so its switch times must be multiples of the coarsest step from the start; it
  stops otherwise.  The piecewise closed form is checked against an independent integration of the
  `(v, eta, ky)` equations, switching included, in `kelvin_ref.py --selftest` (worst 3.5e-11), and six of
  the decks write their table for `kelvin_ref.py --compare`.
* **Unit test** `test_production_switch`: the weights in every column on the host and on the device before,
  at and after each switch time (a time just short of it, one 1e-12 short of it, the time set back, the same
  state twice), `production_clip_dt` in twelve cases (including the earlier of two times, one already
  reached, the default), and hst's loop (clip, update, advance) at three step sizes: the steps land on both
  switch times to 1e-12, none straddles one, and the weights of a step are those of its start.
* **`test_split_stats`**, two more cases: with the lift-up start time at 5, the statistics at `t = 0` (not yet
  in effect) and at `t = 5` (just reached) against the reference with the weights of the deck.  `outstats` has to
  bring the weights up to date by itself, as there is no step in between.
* **hst end to end**, `split_budget_switch.in` (nonlinear, `exact_shift`, switch times 0.2037 and 0.4511, neither
  on the step grid of 0.002): `split_budget.py --switch 0.2037 0.4511` checks that the log says the weights
  changed at exactly these times (1e-8: the steps were cut), the identities of section 5.3 to round-off, and the
  budget with the four rows whose difference stencil straddles a switch left out (the central difference
  averages the two rates there; with them in, the residual is 2.5e-2 against 7.8e-4 without them: the
  budget sees the jump).  Residual 7.8e-4, limit 2e-3.

### 9.2 Seeded bugs

`tests/split_bug_audit.py` (the 26 Kelvin decks now; `--only B10,B11,...`) with the bugs of the switch
times.  Margin = largest error / tolerance; the correct solver passes all 26 decks.

| bug | detected by | margin |
| --- | --- | --- |
| the switch times ignored (`prod_lu G` from the start) | 6 of 26 (`sw_a_lu_osc`: eta) | 9.9e4 |
| inverted (`prod_lu G` before the time, `G` after it) | 7 of 26 (`sw_a_early`: energy) | 6.3e5 |
| the lift-up follows `prod_orr_start` | 4 of 26 (`sw_a_lu_osc`) | 9.9e4 |
| weights updated at the end of the step, not its start | 5 of 26 (`order_sw_b_eta`: eta); observed order 1.01 | 184 |
| `timestep` does not update the weights (only `outstats` and the set-up do) | 5 of 26 (`sw_a_lu_osc`: energy) | 2.4e5 |
| before the switch the weight is 1, not `G` | `sw_b_late` and `sw_b_mix_filter` (energy) | 1.6e6 |
| a switch time reached only for `t >= t_s` exactly (no tolerance) | 2 of 26 (`sw_b_swapped_const`: energy); observed order 1.00 | 581 |
| hst does not cut its steps to end on the switch times | `split_budget_switch`: logged switch times | 9.0e4 |
| the cut ignores `prod_orr_start` | `split_budget_switch`: logged switch times | 6.0e4 |
| `production_clip_dt` never cuts | `test_production_switch` fails | |
| a switch time already reached still cuts (to a step of length 0) | `test_production_switch` fails (the loop of the test did not end at first: it has a guard and the audit a time limit now) | |
| the cut ends 1e-8 short of the switch time | `test_production_switch` fails | |
| `outstats` does not bring the weights up to date | `test_split_stats` fails | |

* A step late is a first-order scheme (observed order 1.0 in the order deck), as is a switch that misses
  the step boundary by round-off (1.0): the order deck across two switches is what sees both with a margin
  of over 100, which the other decks, whose tolerance is 1e-5 at a step of 0.025, see at 184 and 581.
* The device copy (GPU, GTX 1650), a variant with the `target update to(glu, gorr)` of
  `update_production_weights` left out (the host arrays are right, the device ones stay at the weights of
  the set-up): fails `kelvin_split_sw_a_lu_osc` and `sw_b_mix_filter` (eta 0.90 and 0.36, energy 2.4 and 0.62; the
  weights check flags all 624 steps) and `test_production_switch`; `kelvin_split_a_mix_osc`, with no switch
  time, passes, since its weights are mapped after they are filled.  The full suite passes on the GPU
  (68 runs, `regression.sh`), as on the CPU, on one rank; the budget run of the switch deck gives the same
  numbers on 1, 2 and 4 ranks (residual 7.77e-4, log of the switch times identical).

## 10. The Orr weight in a set of columns only: `prod_orr_set`

Where does the deficit without the Orr transfer come from: from the 2D modes (`kz = 0`, `kx /= 0`, which
have no lift-up when `S2 = 0` and are the pure Orr columns), or from the rest?  `prod_orr_set` in `&production`
says which columns `prod_orr` applies to.

| `prod_orr_set` | columns with the weight `prod_orr G` | the others |
| --- | --- | --- |
| `'all'` (default) | every column | |
| `'2d'` | the 2D modes: `kz = 0` and `kx /= 0` (one column per `kx > 0`: `nx` of them) | `G` alone |
| `'non2d'` | every other column (all the columns with `kz /= 0`; the `(0, 0)` column has no Orr term) | `G` alone |

```fortran
! no Orr transfer in the 2D modes only           ! no Orr transfer in all the other columns
&production                                      &production
  prod_kc = 0.0, prod_edge = 0.0                   prod_kc = 0.0, prod_edge = 0.0
  prod_lu = 1.0, prod_orr = 0.0                    prod_lu = 1.0, prod_orr = 0.0
  prod_orr_set = '2d'                              prod_orr_set = 'non2d'
/                                                /
```

The input is case-insensitive; any other value stops the run with a message on every rank.  The sets are
**the lab-frame `kz = 0`**, which is the set of the columns with `k_perp = 0` (`b = S kz - S2 kx = 0`) only for
`S2 = 0`; with `prod_orr_set /= 'all'` and `S2 /= 0` the run header warns.  The `kx = 0` columns (streaks) have no
Orr term at `S2 = 0` (`a = S kx + S2 kz = 0`), so the set does not matter for them then.  The header prints the set,
the number of columns in it and the number of columns with `gorr < 1`, summed over the ranks, each column once (with
y slabs, `npy > 1`, the slabs hold the same columns and only the first counts them; the header counts of the weights
were doubled with `npy = 2` before this was found by `test_orr_set` on 4 ranks).

**Where.**  `in_orr_set(ix, iz)` in `hst_production.f90` decides from the wavenumbers `alfa0*ix`, `beta0*iz` (`ix`
is the global x index on every rank, `nx0:nxN` are global indices) and `fill_weights` builds `gorr`: `prod_orr*gprod`
in the set (when the Orr weight is in effect), `gprod` outside; the `'all'` branch is the expression it was, so
the weights at 1 and the sets at `prod_orr = 1` give the same bits.  `fill_weights` is also what
`update_production_weights` calls at a switch time of section 9, so the set is **built there and not only in
`production_setup`**: a set built once at the set-up would be lost at `prod_orr_start`.  The device copy is
updated at every rebuild.  Changing `prod_orr_set` at a restart is as clean as changing the weights.

### 10.1 Tests

* **Kelvin modes** (`test_kelvin_s2`, 15 decks `kelvin_orrset_*`): `S2 = 0`, `prod_orr = 0` and 0.3, both sets, a 2D mode
  `(1, 0)`, an oblique mode `(1, 1)` and a streak mode `(0, 1)`: the 2D mode follows `g_Orr = prod_orr` with `'2d'` and
  `g_Orr = 1` with `'non2d'`, the oblique mode the other way round, the streak mode is the same in both.  Three more
  decks have the Orr weight start at `t = 4` (`'2d'` with the 2D and with the oblique mode, `'non2d'` with the 2D mode:
  the set must survive the switch).  The test works the weight of the mode out from the set by itself and compares
  it with the solver's, on the device, after every step.  Errors 1e-9 to 1.5e-7 (tolerance 1e-5).
  `tests/orrset_check.py` takes each table (and the deck) and works `g_Orr` out again by the rule of the specification, compares
  with the table, and compares `v` and `eta` with `reference_split` of `kelvin_ref.py` (the `(v, eta, ky)` equations; `Mode.ode`
  for the three switch decks): errors as above, and it checks that the deck can tell: with the other weight (1 in the set,
  `prod_orr` outside it) the reference differs by 0.3 to 6, and for the streak mode the two references agree to 1e-12.
* **Weights array by array** (`test_orr_set`, 1, 2 and 4 ranks): every column against the rule worked out from the indices, `==`
  (the `'all'` branch is `prod_orr*G`, not `1 + mask (prod_orr - 1)`, whose last bit differs for 0.3), for 3 sets x 4 values of
  `prod_orr` with a smooth filter, at the set-up and before and after a switch time; the sets at `prod_orr = 1` are `'all'` at
  `prod_orr = 1` bit for bit; `'2d' + 'non2d' = (1 + prod_orr) G`; `glu` is untouched; the 2D set has `nx` columns over the ranks.
* **Regression**: (a) old binary (`production_filter` 3337284, before the sets) against this one, `'all'`, for
  `(prod_lu, prod_orr)` = (1, 1), (0, 1), (1, 0), (0.5, 0.3), (0.3, 0.7), (0, 0), with the filter on and off:
  **GPU: the final fields are identical, byte for byte, in all 12** (`cmp`); CPU: 0 to 1.1e-14 relative, the level of two runs of
  the old binary against each other (9.3e-15: `FFTW_MEASURE`).  (b) `'2d'` and `'non2d'` with `prod_orr = 1`, with and without the
  lift-up weight, against `'all'` at `prod_orr = 1`: **GPU identical**, CPU 1.2e-14.  (c) `regression.sh` now has, besides the
  five decks of before, `small_split_lu0` and `small_split_orr0` (references from the old binary), `small_prod_2d` and
  `small_prod_non2d` (reference `small_prod.fld`, from the binary before the weights existed) and `small_orrset_2d` and
  `small_orrset_non2d` (from this code, guarding later changes; they differ from `small_split` by 1.8e-2 and 1.1e-2, so the sets act).
* **Complementarity in a nonlinear run** (`orrset_comp_2d.in`, `orrset_comp_non2d.in`: filter off, `S2 = 0`, `prod_orr = 0`,
  15 x 64 x 15, 21 samples; `tests/orrset_complement.py`): from the columns of `split_runtime.dat`, `'2d'`: `gP_Orr = P_Orr - P_Orr(k_perp = 0)` to
  9.1e-15 (relative to max `|P_Orr|`), `'non2d'`: `gP_Orr = P_Orr(k_perp = 0)` exactly (the same sum).  Both runs have a real 2D
  transfer (`P_Orr(k_perp = 0)` is 0.34 and 2.1 of max `|P_Orr|`) and weights that act.
* **Budget** (`split_budget_orrset.in`: the deck of section 5.3 with `'2d'`, `prod_orr = 0.5`, no weight on the lift-up, no filter,
  `S2 = 0.3 + 0.5 sin(pi t)`, hence the warning): the identities to 3e-14, the budget residual 7.4e-4 (limit 2e-3); the unweighted budget
  misses by 4.2 times more than the weighted one (limit 2: the weight acts only in `nx` columns).
* `hst` refuses `prod_orr_set = 'xx'` with a message (a check in `run_tests.sh`).

### 10.2 Seeded bugs

`tests/split_bug_audit.py --only B17,B18,B19,B20,S5,S6,U5,U6` (now 41 Kelvin decks: the 26 of before and the 15 `kelvin_orrset_*`;
the correct solver passes all 41).  The four of the specification, and the ones the design asked for:

| bug | detected by | margin |
| --- | --- | --- |
| the 2D set built on `kx = 0` instead of `kz = 0` | 10 of 41 decks (`kelvin_orrset_2d_m2d_w0`: the 2D mode) | 4.8e6 |
| `'2d'` and `'non2d'` swapped | 15 of 41 (the 2D and the oblique modes, `kelvin_orrset_2d_m2d_w0` first) | 4.8e6 |
| the set applied to `glu` instead of `gorr` | 7 of 41 (the 2D mode: no lift-up there at `S2 = 0`, so `gorr = 1` shows alone) | 4.8e6 |
| `gorr` rebuilt after the device map, no update (**GPU only**) | `kelvin_orrset_2d_m2d_w03` (error 3.0 in `v`, the weights check flags all 320 steps), `kelvin_orrset_non2d_oblique_w03` (0.93), `test_orr_set`; the decks whose mode is outside the affected columns, and `kelvin_split_a_mix_osc`, pass | |
| the switch time rebuilds the weights without the set (the set built at the set-up only) | 2 of 41 (`kelvin_orrset_non2d_m2d_sw`, `2d_oblique_sw`) | 9.2e4 |
| statistics: `gP_Orr` summed with `glu`, or with the 2D weight in every column | `orrset_complement.py` | 2.7e12 |
| the `'all'` branch written as `1 + mask (prod_orr - 1)` | `test_orr_set` (`==`: the last bit of `0.3 G`); no Kelvin deck can see it | |
| the 2D set decided from the local index `ix - nx0` | `test_orr_set` on 2 ranks (rank 1 starts at `nx0 = 8`) | |

The fourth row is a build of the working tree with the set applied to the host array after the `target enter data`, run on the
GTX 1650 (the CPU build, where the kernels read the host array, cannot see it).
