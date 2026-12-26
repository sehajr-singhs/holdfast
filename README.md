# Holdfast

Certified physical AI for grid-forming inverters. A supervisory layer (fixed rules today, a learned policy next)
proposes controller settings; a certificate decides whether they are allowed. This repository is the first
end-to-end slice of that stack: verifier, generated C guard, and a closed-loop benchmark.

Status: research prototype, phasor (RMS) model, one inverter on a Thevenin grid. Not EMT, not hardware.

## Pieces

| folder | what it is |
|---|---|
| `verify/model.py` | generic grid-forming inverter (virtual synchronous machine, circular current limiter) against a grid of strength SCR |
| `verify/certify.py` | energy (Lyapunov) certificate with the basin condition; certified critical clearing time (CCT) |
| `verify/envelope.py` | certifies CCT over a family (SCR x H x D x sag depth), checks soundness and tightness by simulation, exports `guard/holdfast_envelope_autogen.h` |
| `guard/` | `holdfast_guard.c`: C99, no heap, admits a proposed (H, D) for a measured SCR only if the certified CCT covers the required ride-through time. `test_guard.c`: unit checks and timing |
| `bench/benchmark.py` | fixed tuning vs test-list adaptive tuning vs guarded adaptive tuning, calling the C guard through ctypes |
| `site/` | whitepaper page |

## Results (all reproducible with the commands below)

**Envelope** (`verify/envelope.py`): 300 points (SCR 1.5 to 10, H 0.5 to 8 s, D 5 to 40, sags to 0.05 / 0.3 / 0.5 pu, rated power).
- Soundness: a fault 1 ms shorter than every certified CCT was simulated at all 300 points: **0 violations**.
- Tightness: certified CCT is a median 0.82 of the simulated CCT (where the simulated CCT is at least 50 ms: median 0.77,
  range 0.33 to 1.12; values above 1 are within the 10 ms step used to find the simulated CCT).

**Guard** (`guard/test_guard.exe`): all unit checks pass; about 90 ns per decision with the cell lookup on a laptop CPU (x86, -O2). That
is not an embedded timing claim; a C2000 or similar target still has to be measured.

**Benchmark** (`bench/benchmark.py`, required ride-through 40 ms for all three sags):

| policy | sites failing a required sag | sites flagged "no certified setting" | mean H where a setting was used |
|---|---|---|---|
| fixed (one setting for every site) | 1 of 5 (SCR 1.5) | 0 | 4.00 s |
| adaptive, tuned on a test list (shallow sag only) | 2 of 5 (SCR 1.5, 2) | 0 | 0.60 s |
| adaptive + Holdfast guard | **0 of 5** | 1 (SCR 1.5) | 1.88 s |

The test-list policy looks fine on the cases it was tuned on and fails the deep sags. The guarded policy never
fails, uses less than half the inertia of the fixed setting, and instead of failing at SCR 1.5 it reports that no
certified setting exists there, which is the honest answer (that site needs power curtailment or a different mode).

## Limits

- Phasor model of one generic inverter; no EMT replay in this repo yet, no unbalanced faults or phase jumps.
- The C guard uses the proved cell values (`guard/holdfast_cells_autogen.h`, from `verify/export_cells.py`), so any
  (H, D) inside the table is covered by a proof at a grid SCR. SCR between grid values is snapped down to the next
  grid value and the decision is marked `proved = 0`, because CCT is not monotone in SCR (worst step down 0.004 s).
- The benchmark's adaptive policy is a rule; the learned policy is in `learn/` (see below).
- SCR is assumed known; the guard takes an uncertainty margin, but no estimator is implemented.

## Proof between grid points (`verify/cells.py`)

The guard table above is certified at grid points. `cells.py` proves a ride-through time for every (H, D) inside each
grid cell at once: validated interval integration of the fault-on trajectory with H and D as intervals, an analytic
Lipschitz bound on the limiter's power curve, the energy certificate checked on the whole enclosure at every step,
and branch and bound (cells split up to 3 times). Result over all 60 cells (`verify/cells.json`): the proved value is a
median 77% of the corner minimum (range 10% to 83%). SCR is still fixed per run, so SCR between grid values is not
covered yet, and float rounding is not directed (margins are far larger than rounding error).

Compiled into the guard, the cells were checked end to end (`bench/cell_soundness.py`): 400 random (H, D) settings
strictly between grid points at grid SCRs, each simulated at its proved time minus 1 ms for all three sag depths:
1,185 faults, 0 slips (`bench/cell_soundness.json`). The benchmark results are unchanged with the new guard.

## OpenIBR adapter (`adapters/openibr/`)

Certifies Heron Power's open OpenIBR controller (through a corrected phasor model of its machine model) over 162
settings and replays the certified boundary in OpenIBR's own EMT test harness: 50 of 162 points replayed (100 EMT
runs), 50 of 50 ride through at the certified time and 50 of 50 at the certified time plus 0.1 s. See
`adapters/openibr/RESULT_openibr.md`. Requires a local OpenIBR clone with the harness patch from
[openibr-ride-through](https://github.com/sehajr-singhs/openibr-ride-through).

## Learned layer

`learn/policy.py` trains a small numpy MLP that maps estimated SCR to a proposed (H, D) setting from the certified grid, using `verify/model.simulate` on off-grid SCR values. `bench/benchmark_learned.py` compares the learned policy with the fixed setting, the test-list rule and the C guard, and runs an SCR estimation error sweep. See `RESULTS_learned.md` for the tables and limits.

## Run

```
pip install numpy
cd verify && python envelope.py          # about 9 minutes on a laptop
cd ../guard && gcc -std=c99 -O2 -o test_guard test_guard.c holdfast_guard.c && ./test_guard
gcc -std=c99 -O2 -shared -o holdfast_guard.dll holdfast_guard.c   # .so on Linux
cd ../bench && python benchmark.py
```

Apache 2.0. Sehaj Randhir Singh.

## Phase jumps and frequency events

`verify/phasejump.py` certifies the maximum grid phase jump in both directions with the energy certificate and checks soundness by simulation over the full grid. `verify/phasejump_ieee.py` compares the certified jump with the IEEE 2800-2022 phase jump requirement. `verify/freq_event.py` simulates grid frequency steps and ROCOF ramps; these are simulation only, not a certificate. See `RESULT_H3.md` for the tables and limits.

## Fleet: four inverters on one feeder (`verify/fleet/`)

Four copies of the Holdfast VSM, each with its own (H, D) from the cell table, on a lossy radial feeder with a weak tie, Kron-reduced. Two grid-tie strengths (`base`, `weak`). See `RESULT_FLEET.md` for every table and the limits.

- Monolithic Lur'e certificate over all 16 states with the current limiter as sector channels, solved as an LMI and re-proved in interval arithmetic. It is proved only on boxes where no limiter is active (7 of 16 boxes at rated power); every box that reaches the limit fails a necessary vertex test. Certified clearing times are 0.02 to 0.21 ms against simulated 60 to 400 ms. This is a negative result: the certificate shows the fleet is locally stable, nothing more.
- Interaction screen: every inverter picks a cell its own guard admits at its planning SCR (t_req = 20 ms). Base grid tie: 0 of 8,100 combos fail as a fleet. Weak shared grid tie: 992 of 2,916 combos fail a 20 ms grid sag as a fleet while every member rides the same sag through alone. Local certificates are not a fleet guarantee when the inverters share a weak tie.
- A per-inverter passivity condition that would imply the fleet certificate holds for 0 of 8,100 combos: the network's allowance is short by a factor above 4e4.
- Using a fleet-aware SCR in the guard instead admits nothing in either network, so it is safe but rejects every combo that works.

```
cd verify/fleet && python check_single.py && python certify_fleet.py && python screen.py
FLEET_NET=weak python screen.py && python local_condition.py && python remedy_scr.py && python make_result_fleet.py
```
The screens took 53 min (weak) and 90 min (base) on 2 Modal CPU cores; the certificate and local-condition runs about 6 min each.
