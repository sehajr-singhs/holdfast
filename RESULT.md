# H3 result: Holdfast phase jumps and frequency events

Scripts: `verify/phasejump.py`, `verify/phasejump_ieee.py`, `verify/freq_event.py`, `verify/make_result_h3.py`. Raw data: `verify/phasejump.json`, `verify/phasejump_ieee.json`, `verify/freq_event.json`.

## Phase jump certificate (`verify/phasejump.py`)

A grid phase jump of size theta is an instant shift of the rotor angle delta -> delta + theta with w unchanged, and the post-event grid is healthy. With w = 0, the energy is W(ds + theta, 0) = U(ds + theta), with U built by the same potential table approach as `verify/certify.py`. The jump is certified iff W(ds + theta, 0) < W(du, 0) and ds - 2 pi < ds + theta < du. The certified maximum is computed separately for the positive and negative directions.

The energy check for an instant jump does not depend on H or D, because w = 0 at the jump and only the post-event potential curve enters W. This was verified numerically over the full H x D grid: the maximum spread across all points is 0.000 deg (independent = True).

Certified maximum positive phase jump [deg], rows P0, columns SCR:

| P0 | SCR 1.5 | SCR 2.0 | SCR 3.0 | SCR 5.0 | SCR 10.0 |
|---|---|---|---|---|---|
| 0.5 | 108.3 | 113.4 | 118.4 | 122.2 | 125.1 |
| 0.8 | 57.8 | 67.1 | 75.6 | 82.0 | 86.7 |
| 1.0 | 15.7 | 29.5 | 40.9 | 49.2 | 55.1 |

Certified maximum negative phase jump [deg], rows P0, columns SCR:

| P0 | SCR 1.5 | SCR 2.0 | SCR 3.0 | SCR 5.0 | SCR 10.0 |
|---|---|---|---|---|---|
| 0.5 | 56.5 | 54.5 | 50.4 | 46.7 | 43.9 |
| 0.8 | 29.4 | 30.4 | 29.6 | 27.3 | 24.5 |
| 1.0 | 8.3 | 12.8 | 14.7 | 14.6 | 13.7 |

Soundness: at every grid point (P0 x SCR x H x D) the script simulated a jump of (certified maximum minus the margin), starting at delta = ds + theta, w = 0 on the healthy grid, and checked that delta never leaves the basin boundaries.

| direction | margin [deg] | points simulated | slips | max swing up [deg] | max swing down [deg] |
|---|---|---|---|---|---|
| positive | 0.5 | 300 | 0 | 124.6 | 50.4 |
| negative | 0.5 | 300 | 0 | 82.7 | 56.0 |

## IEEE 2800-2022 phase jump requirement (`verify/phasejump_ieee.py`)

IEEE 2800-2022 requires ride-through of phase jumps up to 25 degrees. The comparison below marks a (SCR, P0) point when the certified maximum in that direction is below the requirement.

| P0 | SCR | certified positive [deg] | positive below requirement | certified negative [deg] | negative below requirement |
|---|---|---|---|---|---|
| 0.5 | 1.5 | 108.3 | no | 56.5 | no |
| 0.5 | 2.0 | 113.4 | no | 54.5 | no |
| 0.5 | 3.0 | 118.4 | no | 50.4 | no |
| 0.5 | 5.0 | 122.2 | no | 46.7 | no |
| 0.5 | 10.0 | 125.1 | no | 43.9 | no |
| 0.8 | 1.5 | 57.8 | no | 29.4 | no |
| 0.8 | 2.0 | 67.1 | no | 30.4 | no |
| 0.8 | 3.0 | 75.6 | no | 29.6 | no |
| 0.8 | 5.0 | 82.0 | no | 27.3 | no |
| 0.8 | 10.0 | 86.7 | no | 24.5 | yes |
| 1.0 | 1.5 | 15.7 | yes | 8.3 | yes |
| 1.0 | 2.0 | 29.5 | no | 12.8 | yes |
| 1.0 | 3.0 | 40.9 | no | 14.7 | yes |
| 1.0 | 5.0 | 49.2 | no | 14.6 | yes |
| 1.0 | 10.0 | 55.1 | no | 13.7 | yes |

Points below the requirement in the positive direction: 1 of 15: (SCR 1.5, P0 1.0).

Points below the requirement in the negative direction: 6 of 15: (SCR 10.0, P0 0.8), (SCR 1.5, P0 1.0), (SCR 2.0, P0 1.0), (SCR 3.0, P0 1.0), (SCR 5.0, P0 1.0), (SCR 10.0, P0 1.0).

## Frequency events (simulation, not a certificate) (`verify/freq_event.py`)

Label: simulation, not a certificate. Model: grid frequency deviation df(t) adds -2 pi df(t) to delta' in the rotor frame. Events: frequency steps of 0.5, 1 and 2 Hz (both signs), and frequency ramps of 1 and 5 Hz/s from nominal to a 1 Hz shift then held (both signs). Run time T = 10.0 s, step dt = 0.001 s. Slip rule: delta leaves (du - 2 pi, du) during the run.

Overall ride-through counts:

| event | rides through / total |
|---|---|
| step +0.5 Hz | 289 / 300 |
| step +1.0 Hz | 268 / 300 |
| step +2.0 Hz | 204 / 300 |
| step -0.5 Hz | 195 / 300 |
| step -1.0 Hz | 89 / 300 |
| step -2.0 Hz | 20 / 300 |
| ramp +1.0 Hz/s to +1 Hz | 299 / 300 |
| ramp +5.0 Hz/s to +1 Hz | 275 / 300 |
| ramp -1.0 Hz/s to -1 Hz | 155 / 300 |
| ramp -5.0 Hz/s to -1 Hz | 105 / 300 |

Which settings ride through: each cell is the number of (H, D) settings that ride through out of 20 for that (P0, SCR). Full per-setting booleans are in `verify/freq_event.json`.

### step +0.5 Hz

| P0 | SCR 1.5 | SCR 2.0 | SCR 3.0 | SCR 5.0 | SCR 10.0 |
|---|---|---|---|---|---|
| 0.5 | 20 | 20 | 20 | 20 | 20 |
| 0.8 | 20 | 20 | 20 | 20 | 20 |
| 1.0 | 15 | 17 | 19 | 19 | 19 |

### step +1.0 Hz

| P0 | SCR 1.5 | SCR 2.0 | SCR 3.0 | SCR 5.0 | SCR 10.0 |
|---|---|---|---|---|---|
| 0.5 | 20 | 20 | 20 | 20 | 20 |
| 0.8 | 17 | 18 | 18 | 19 | 19 |
| 1.0 | 13 | 14 | 16 | 17 | 17 |

### step +2.0 Hz

| P0 | SCR 1.5 | SCR 2.0 | SCR 3.0 | SCR 5.0 | SCR 10.0 |
|---|---|---|---|---|---|
| 0.5 | 14 | 14 | 14 | 15 | 15 |
| 0.8 | 14 | 14 | 14 | 15 | 15 |
| 1.0 | 11 | 11 | 12 | 13 | 13 |

### step -0.5 Hz

| P0 | SCR 1.5 | SCR 2.0 | SCR 3.0 | SCR 5.0 | SCR 10.0 |
|---|---|---|---|---|---|
| 0.5 | 20 | 20 | 20 | 20 | 20 |
| 0.8 | 11 | 12 | 16 | 18 | 18 |
| 1.0 | 0 | 1 | 4 | 7 | 8 |

### step -1.0 Hz

| P0 | SCR 1.5 | SCR 2.0 | SCR 3.0 | SCR 5.0 | SCR 10.0 |
|---|---|---|---|---|---|
| 0.5 | 11 | 11 | 12 | 13 | 14 |
| 0.8 | 3 | 4 | 5 | 7 | 7 |
| 1.0 | 0 | 0 | 0 | 1 | 1 |

### step -2.0 Hz

| P0 | SCR 1.5 | SCR 2.0 | SCR 3.0 | SCR 5.0 | SCR 10.0 |
|---|---|---|---|---|---|
| 0.5 | 3 | 3 | 4 | 4 | 4 |
| 0.8 | 0 | 0 | 0 | 1 | 1 |
| 1.0 | 0 | 0 | 0 | 0 | 0 |

### ramp +1.0 Hz/s to +1 Hz

| P0 | SCR 1.5 | SCR 2.0 | SCR 3.0 | SCR 5.0 | SCR 10.0 |
|---|---|---|---|---|---|
| 0.5 | 20 | 20 | 20 | 20 | 20 |
| 0.8 | 20 | 20 | 20 | 20 | 20 |
| 1.0 | 19 | 20 | 20 | 20 | 20 |

### ramp +5.0 Hz/s to +1 Hz

| P0 | SCR 1.5 | SCR 2.0 | SCR 3.0 | SCR 5.0 | SCR 10.0 |
|---|---|---|---|---|---|
| 0.5 | 20 | 20 | 20 | 20 | 20 |
| 0.8 | 18 | 18 | 19 | 19 | 20 |
| 1.0 | 14 | 15 | 17 | 17 | 18 |

### ramp -1.0 Hz/s to -1 Hz

| P0 | SCR 1.5 | SCR 2.0 | SCR 3.0 | SCR 5.0 | SCR 10.0 |
|---|---|---|---|---|---|
| 0.5 | 15 | 15 | 15 | 19 | 19 |
| 0.8 | 7 | 8 | 12 | 14 | 14 |
| 1.0 | 0 | 2 | 3 | 5 | 7 |

### ramp -5.0 Hz/s to -1 Hz

| P0 | SCR 1.5 | SCR 2.0 | SCR 3.0 | SCR 5.0 | SCR 10.0 |
|---|---|---|---|---|---|
| 0.5 | 11 | 12 | 12 | 15 | 16 |
| 0.8 | 3 | 5 | 7 | 8 | 9 |
| 1.0 | 0 | 0 | 1 | 3 | 3 |

## Honest limits

- Phasor (RMS) model of one grid-forming inverter on a Thevenin grid. Not EMT, not hardware.
- Single inverter; no inverter to inverter interaction and no network dynamics.
- Phase jump is an instant idealization: delta jumps by theta with w unchanged, grid healthy after the event. A real phase jump has a finite rise time and may coincide with a fault or a frequency event; combined events are not covered.
- The phase jump certificate is the post-event energy certificate at w = 0. It proves entry into the basin at the instant of the jump, not a time-domain trajectory margin.
- IEEE 2800-2022 comparison uses only the stated requirement and the two jump directions separately; no other clause of the standard is claimed.
- Frequency events are simulated only, not certified. Ride-through is a 10 s time-domain simulation at the stated step, using the stated basin slip rule. A different window or slip rule can change borderline points.
- The frequency ramps are defined here as a ramp from nominal to a 1 Hz shift then hold. The 5 Hz/s ramp is the IEEE 2800 mention; no other ROCOF claim is made.
- Results are only at the listed grid points (SCR, H, D, P0). No interpolation between points is claimed.

## Reproduce

```
cd verify
python phasejump.py
python phasejump_ieee.py
python freq_event.py
python make_result_h3.py
```
