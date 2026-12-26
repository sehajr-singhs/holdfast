# P1 result: continuous SCR, SCR error bounds and a certified power ceiling

Scripts: `verify/cells3d.py` (proofs), `verify/cellkern.c` (C port of the box integrator), `verify/export_cells3d.py`,
`guard/holdfast_guard.c`, `guard/test_guard.c`, `bench/cell3d_soundness.py`, `bench/derate_table.py`,
`bench/benchmark_scr_interval.py`, `bench/cell3d_tightness.py`, `bench/repro_check.py`, `verify/make_result_p1.py` (this file).
Data: `verify/cells3d.json`, `verify/cells3d_p0.json`, `verify/cellkern_check.json`, `bench/cell3d_soundness.json`,
`bench/derate_table.json`, `bench/benchmark_scr_interval.json`, `bench/cell3d_tightness.json`, `bench/repro_check.json`,
`guard/test_guard.json`.

## What is proved

Each cell is a box H x D x Xg (Xg = 1/SCR is the grid reactance) and, in the power table, x P0. The proved time T
means: for every parameter point in the box, every sag depth (0.05, 0.3, 0.5 pu) and every fault of length up to T,
the angle never reaches u_lo afterwards, where u_lo is at or below the unstable equilibrium of every member of the box.

- Fault-on part: validated first-order interval integration (as in `cells.py`) with H, D, Xg and P0 all intervals.
  Power over an angle box and an Xg box: corner values plus Lipschitz pads in angle and in Xg. The Xg bound is
  E IMAX / |R + j(XV + Xg)| (saturated power does not depend on Xg), with 5% extra.
- Post-fault part: the same energy certificate, W = H w^2 + V(delta), but V is taken against a lower bound of
  P - P0 over the whole Xg and P0 box (fine angle table, 64 Xg slices, padded). So one check covers every member.
- Initial state: the pre-fault equilibrium is not one point when Xg and P0 are intervals. The proof starts from an
  angle interval that brackets it for every member, found from the sign of the same rigorous bounds.
- Each proof is run on the cell inflated by a relative 1e-6 in Xg (and 1e-6 in P0), so float32 table edges and the
  guard's float arithmetic stay inside what was proved.
- Cells: the SCR grid intervals 1.5 to 2, 2 to 3, 3 to 5, 5 to 10 and 10 to infinity are each cut into 16 cells
  of equal Xg width (80 SCR cells), times the 12 (H, D) cells of the old grid. Branch and bound splits H
  and D (depth 3 for the rated table, 2 for the power table). Time step 0.2 ms, cap 250 ms.
- The C kernel gives exactly the Python reference values: 360 of 360 random boxes identical,
  and all 2880 rated-table values identical (920 s in Python on a shared laptop, 49 s in C).
  The power table was computed with the C kernel (477 s, 1535040 boxes).

## Rated power table (P0 = 1.0)

Proved ride-through time [ms] for every SCR in the whole grid interval (minimum over its sub-cells), every (H, D) in
the cell, all three sags. The guard uses the sub-cells, so a narrow SCR interval gets more than this.

| H cell [s] | D cell | SCR 1.5 to 2 | SCR 2 to 3 | SCR 3 to 5 | SCR 5 to 10 | SCR 10 to inf |
|---|---|---|---|---|---|---|
| 0.5 to 1.0 | 5.0 to 10.0 | 6.4 | 12.4 | 17.0 | 19.8 | 20.4 |
| 0.5 to 1.0 | 10.0 to 20.0 | 6.4 | 12.8 | 17.6 | 20.2 | 20.8 |
| 0.5 to 1.0 | 20.0 to 40.0 | 6.6 | 13.4 | 18.6 | 21.4 | 21.2 |
| 1.0 to 2.0 | 5.0 to 10.0 | 9.0 | 17.6 | 24.0 | 27.8 | 28.8 |
| 1.0 to 2.0 | 10.0 to 20.0 | 9.0 | 17.8 | 24.6 | 28.4 | 29.2 |
| 1.0 to 2.0 | 20.0 to 40.0 | 9.2 | 18.4 | 25.6 | 29.4 | 29.8 |
| 2.0 to 4.0 | 5.0 to 10.0 | 12.8 | 24.8 | 33.8 | 39.2 | 40.8 |
| 2.0 to 4.0 | 10.0 to 20.0 | 12.8 | 25.0 | 34.4 | 39.6 | 41.2 |
| 2.0 to 4.0 | 20.0 to 40.0 | 13.0 | 25.6 | 35.4 | 40.8 | 42.0 |
| 4.0 to 8.0 | 5.0 to 10.0 | 18.0 | 35.0 | 47.8 | 55.2 | 57.8 |
| 4.0 to 8.0 | 10.0 to 20.0 | 18.2 | 35.4 | 48.2 | 55.8 | 58.2 |
| 4.0 to 8.0 | 20.0 to 40.0 | 18.2 | 35.8 | 49.2 | 57.0 | 59.0 |

Against the old guard at off-grid SCR (it snapped SCR down to a grid value and returned an unproved number):
over 2000 random (SCR, H, D) with SCR 1.5 to 10, the proved value divided by the old unproved value has
median 1.15, range 1.03 to 16.25; it is lower in 0 of 2000. Cases where it is higher, by SCR band: {'1.5-2': 313, '2-10': 1687}.
(The old 2-D cells at SCR 1.5 are weak: 0.8 to 2.6 ms in `verify/cells.json`, against 7.5 to 30.2 ms at the grid points.)

At a grid SCR with zero error the guard still uses the old 2-D tables, unchanged, so published results reproduce.
`hf_guard_admit_range` at a grid SCR takes the larger of the 2-D and 3-D bounds (both are proofs).

## SCR estimation error

`hf_guard_admit_range(scr_lo, scr_hi, H, D, t_req)` admits only if every SCR in the interval is covered, and returns
the minimum proved value over the overlapping cells. `hf_guard_admit` now passes [scr_est (1 - e), scr_est (1 + e)].
Cheapest grid (H, D) admitted at rated power (H first, then D), and the derated ceiling when none is:

| SCR interval | t_req [ms] | rated: cheapest admitted (H, D), proved [ms] | derate: P_max [pu], (H, D), proved [ms] |
|---|---|---|---|
| 1.50 to 2.00 | 20.0 | none | 0.95 (cell 0.90 to 0.95), (4.0, 5.0), 27.6 |
| 1.50 to 2.00 | 40.0 | none | 0.90 (cell 0.85 to 0.90), (4.0, 5.0), 43.0 |
| 1.50 to 2.00 | 80.0 | none | 0.75 (cell 0.70 to 0.75), (4.0, 5.0), 89.6 |
| 1.50 to 2.00 | 150.0 | none | 0.55 (cell 0.50 to 0.55), (4.0, 5.0), 152.8 |
| 2.00 to 3.00 | 20.0 | (2.0, 5.0), 24.8 | 1.00 (cell 0.95 to 1.00), (2.0, 5.0), 20.6 |
| 2.00 to 3.00 | 40.0 | none | 0.95 (cell 0.90 to 0.95), (4.0, 5.0), 43.0 |
| 2.00 to 3.00 | 80.0 | none | 0.80 (cell 0.75 to 0.80), (4.0, 5.0), 84.8 |
| 2.00 to 3.00 | 150.0 | none | no proved power |
| 3.00 to 5.00 | 20.0 | (1.0, 5.0), 23.4 | 1.00 (cell 0.95 to 1.00), (1.0, 5.0), 20.0 |
| 3.00 to 5.00 | 40.0 | (4.0, 5.0), 46.6 | 1.00 (cell 0.95 to 1.00), (4.0, 5.0), 40.0 |
| 3.00 to 5.00 | 80.0 | none | 0.80 (cell 0.75 to 0.80), (4.0, 5.0), 90.0 |
| 3.00 to 5.00 | 150.0 | none | no proved power |
| 5.00 to 10.00 | 20.0 | (0.5, 10.0), 20.2 | 1.00 (cell 0.95 to 1.00), (1.0, 5.0), 23.8 |
| 5.00 to 10.00 | 40.0 | (2.0, 20.0), 40.8 | 1.00 (cell 0.95 to 1.00), (4.0, 5.0), 47.4 |
| 5.00 to 10.00 | 80.0 | none | 0.85 (cell 0.80 to 0.85), (4.0, 5.0), 80.6 |
| 5.00 to 10.00 | 150.0 | none | no proved power |
| 10.00 to inf | 20.0 | (0.5, 5.0), 20.4 | 1.00 (cell 0.95 to 1.00), (1.0, 5.0), 24.8 |
| 10.00 to inf | 40.0 | (2.0, 5.0), 40.8 | 1.00 (cell 0.95 to 1.00), (4.0, 5.0), 49.8 |
| 10.00 to inf | 80.0 | none | 0.80 (cell 0.75 to 0.80), (4.0, 5.0), 80.4 |
| 10.00 to inf | 150.0 | none | no proved power |
| 1.80 to 2.20 | 20.0 | (2.0, 5.0), 20.8 | 1.00 (cell 0.95 to 1.00), (4.0, 5.0), 23.6 |
| 1.80 to 2.20 | 40.0 | none | 0.90 (cell 0.85 to 0.90), (4.0, 5.0), 52.2 |
| 1.80 to 2.20 | 80.0 | none | 0.80 (cell 0.75 to 0.80), (4.0, 5.0), 81.4 |
| 1.80 to 2.20 | 150.0 | none | 0.55 (cell 0.50 to 0.55), (4.0, 5.0), 151.4 |
| 1.60 to 2.40 | 20.0 | (4.0, 5.0), 22.8 | 0.95 (cell 0.90 to 0.95), (2.0, 5.0), 22.6 |
| 1.60 to 2.40 | 40.0 | none | 0.90 (cell 0.85 to 0.90), (4.0, 5.0), 47.0 |
| 1.60 to 2.40 | 80.0 | none | 0.75 (cell 0.70 to 0.75), (4.0, 5.0), 92.6 |
| 1.60 to 2.40 | 150.0 | none | 0.55 (cell 0.50 to 0.55), (4.0, 5.0), 150.2 |
| 2.70 to 3.30 | 20.0 | (1.0, 5.0), 22.4 | 1.00 (cell 0.95 to 1.00), (2.0, 5.0), 27.0 |
| 2.70 to 3.30 | 40.0 | (4.0, 5.0), 44.6 | 0.95 (cell 0.90 to 0.95), (4.0, 5.0), 51.0 |
| 2.70 to 3.30 | 80.0 | none | 0.80 (cell 0.75 to 0.80), (4.0, 5.0), 89.4 |
| 2.70 to 3.30 | 150.0 | none | no proved power |
| 2.40 to 3.60 | 20.0 | (1.0, 5.0), 21.0 | 1.00 (cell 0.95 to 1.00), (2.0, 5.0), 25.2 |
| 2.40 to 3.60 | 40.0 | (4.0, 5.0), 41.8 | 0.95 (cell 0.90 to 0.95), (4.0, 5.0), 48.6 |
| 2.40 to 3.60 | 80.0 | none | 0.80 (cell 0.75 to 0.80), (4.0, 5.0), 88.2 |
| 2.40 to 3.60 | 150.0 | none | no proved power |
| 4.50 to 5.50 | 20.0 | (0.5, 20.0), 20.6 | 1.00 (cell 0.95 to 1.00), (1.0, 5.0), 23.0 |
| 4.50 to 5.50 | 40.0 | (4.0, 5.0), 53.4 | 1.00 (cell 0.95 to 1.00), (4.0, 5.0), 46.0 |
| 4.50 to 5.50 | 80.0 | none | 0.85 (cell 0.80 to 0.85), (4.0, 5.0), 80.6 |
| 4.50 to 5.50 | 150.0 | none | no proved power |
| 4.00 to 6.00 | 20.0 | (0.5, 20.0), 20.2 | 1.00 (cell 0.95 to 1.00), (1.0, 5.0), 22.6 |
| 4.00 to 6.00 | 40.0 | (4.0, 5.0), 52.4 | 1.00 (cell 0.95 to 1.00), (4.0, 5.0), 45.0 |
| 4.00 to 6.00 | 80.0 | none | 0.85 (cell 0.80 to 0.85), (4.0, 5.0), 80.4 |
| 4.00 to 6.00 | 150.0 | none | no proved power |
| 9.00 to 11.00 | 20.0 | (0.5, 5.0), 20.6 | 1.00 (cell 0.95 to 1.00), (1.0, 5.0), 25.0 |
| 9.00 to 11.00 | 40.0 | (2.0, 5.0), 41.0 | 1.00 (cell 0.95 to 1.00), (4.0, 5.0), 49.8 |
| 9.00 to 11.00 | 80.0 | none | 0.85 (cell 0.80 to 0.85), (4.0, 5.0), 80.2 |
| 9.00 to 11.00 | 150.0 | none | no proved power |
| 8.00 to 12.00 | 20.0 | (0.5, 5.0), 20.6 | 1.00 (cell 0.95 to 1.00), (1.0, 5.0), 24.8 |
| 8.00 to 12.00 | 40.0 | (2.0, 5.0), 40.8 | 1.00 (cell 0.95 to 1.00), (4.0, 5.0), 49.6 |
| 8.00 to 12.00 | 80.0 | none | 0.85 (cell 0.80 to 0.85), (4.0, 5.0), 80.0 |
| 8.00 to 12.00 | 150.0 | none | no proved power |

## Certified active-power ceiling

The model already had P0. The power table proves cells P0 in [0.2, 0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0] (pairs of neighbours) on the same SCR
cells. `hf_guard_derate(scr_lo, scr_hi, p_req, H, D, t_req)` searches from the P0 cell that contains p_req downwards
and returns the highest one where a setting is proved for t_req over the whole SCR interval, with proved = 1. The
proof then holds for every P0 in [p_cell_lo, p_max]. If H > 0 only that (H, D) is tried; otherwise the cheapest cell
corner. Existing results are untouched: every earlier script still runs at P0 = 1.0 with the same code.

Largest proved P0 cell [pu, upper edge] per SCR grid interval and t_req, any (H, D), whole interval:

| SCR interval | t_req 40.0 ms | t_req 80.0 ms | t_req 120.0 ms | t_req 150.0 ms |
|---|---|---|---|---|
| 1.5 to 2 | 0.90 | 0.75 | 0.65 | 0.55 |
| 2 to 3 | 0.95 | 0.80 | 0.65 | none |
| 3 to 5 | 1.00 | 0.80 | 0.65 | none |
| 5 to 10 | 1.00 | 0.85 | 0.55 | none |
| 10 to inf | 1.00 | 0.80 | none | none |

The cap is 250 ms, so no cell can prove more than that.

## Soundness check by simulation

Every sample is strictly inside proved cells, simulated (RK4, `model.simulate`) at the proved time minus 1 ms on all
three sags. A slip is a soundness failure. The bracket column checks the one assumption that is not proved (see
limits): the model's own ds lies in the proof's initial angle interval and its du is at or above u_lo.

| check | samples | faults simulated | slips | bracket violations |
|---|---|---|---|---|
| off-grid SCR point, rated power (SCR 1.50 to 833) | 1000 | 3000 | 0 | 0 |
| SCR interval, 5 SCR values per interval incl. both ends | 300 (284 proved) | 4260 | 0 | 0 |
| derate (any HD), random P0 and SCR in the returned cell | 300 (255 proved, 173 below 1 pu) | 2295 | 0 | 0 |
| derate (fixed HD), random P0 and SCR in the returned cell | 300 (185 proved, 132 below 1 pu) | 1665 | 0 | 0 |
| power table directly, random (P0, SCR, H, D) inside cells | 1000 | 3000 | 0 | 0 |
| **total** | | **14220** | **0** | |

Tightness (`bench/cell3d_tightness.py`): at 300 random off-grid (SCR, H, D), rated power, the proved value is a median
0.50 of the simulated CCT (range 0.22 to 0.77; scan step 5 ms). Proved values above the
simulated CCT plus one scan step: 0. Where the simulated CCT is at least 50 ms (241 points): median 0.49.

Faults with a proved time below 1 ms are not simulated (they are counted out of "faults simulated").

## Guard

`guard/test_guard.c`: 426 checks, 0 failed. Mean time per decision on this laptop
(x86, gcc -O2, other jobs running; not an embedded timing claim):

| call | ns per decision |
|---|---|
| `hf_guard_admit`, SCR error 20% (interval path) | 324 |
| `hf_guard_admit_range`, one SCR value | 181 |
| `hf_guard_admit_range`, SCR +-20% | 282 |
| `hf_guard_derate`, fixed (H, D) | 565 |
| `hf_guard_derate`, any (H, D) | 1999 |

## Published results

- `bench/benchmark.py` re-run against the new DLL: exit code 0, JSON identical to the committed file: True.
- `bench/cell_soundness.py` re-run against the new DLL: exit code 0, JSON identical to the committed file: True.
- `bench/benchmark_learned.py` re-run against the new DLL: exit code 0, JSON identical to the committed file: True.
- `bench/benchmark_learned.py` now calls `hf_guard_admit_snap`, which is the old `hf_guard_admit` code unchanged, so
  its published numbers stay what they meant. Its SCR error sweep with the new guard is below.

## SCR error sweep with the new guard (`bench/benchmark_scr_interval.py`)

Same learned policy, sites (SCR 1.5, 2, 3, 5, 10), errors and T_REQ = 40 ms as `RESULTS_learned.md`. The guard now
needs every SCR in [scr_est 0.7, scr_est 1.3] covered. Where nothing is admitted, the site derates instead.

| error e | guarded fails | no setting at rated power | derated (proved) | derated sites that fail in simulation | still no proved power | sites where the true SCR is outside the interval |
|---|---|---|---|---|---|---|
| -0.30 | 0 | 3 | 0 | 0 | 3 | 5 |
| -0.15 | 0 | 3 | 1 | 0 | 2 | 0 |
| +0.00 | 0 | 3 | 1 | 0 | 2 | 0 |
| +0.15 | 0 | 2 | 1 | 0 | 1 | 0 |
| +0.30 | 0 | 2 | 1 | 0 | 1 | 0 |

Derated sites:

| error e | SCR | P_max [pu] | (H, D) | proved [ms] | rides through all sags at 40 ms |
|---|---|---|---|---|---|
| -0.15 | 3.0 | 0.90 | (4.0, 5.0) | 52.2 | True |
| +0.00 | 3.0 | 0.95 | (4.0, 5.0) | 44.6 | True |
| +0.15 | 2.0 | 0.90 | (4.0, 5.0) | 47.0 | True |
| +0.30 | 2.0 | 0.90 | (4.0, 5.0) | 53.0 | True |

Where the true SCR lies outside [0.7 scr_est, 1.3 scr_est] (last column of the summary), the proof does not cover the
true grid; the simulation is still run on the true SCR.

## Limits

- Same phasor model of one generic inverter as the rest of the repo. Not EMT, not hardware.
- Conservative: the proved time is a median 0.50 of the simulated CCT at off-grid points, against 0.82 for the
  grid-point certificate in the README.
- Not proved: that P - P0 has a single up-crossing between -0.5 rad and the upper end of the pre-fault bracket for
  every member (no second equilibrium pair inside the bracket). It holds at every simulated point above (bracket
  violations column), but that is sampling, not a proof.
- Float rounding is not directed. The 1e-6 inflation covers the table edges and the guard's float math, not every
  operation inside the proof. Margins are much larger than rounding error.
- The (H, D) cells are the old grid (0.5 to 8 s, 5 to 40); H or D outside is rejected as before. SCR below 1.5 is
  rejected. P0 below 0.2 pu is not in the power table.
- Proved values are capped at 250 ms; first-order integration loses tightness for long faults.
- The SCR interval must actually contain the true SCR. The guard trusts the bound it is given; no estimator is
  implemented here.
- The derated setting assumes the inverter really runs at a pre-fault power in [p_cell_lo, p_max]. If the source
  drops below p_cell_lo, the supervisor has to query the guard again.
