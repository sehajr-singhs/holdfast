# Holdfast virtual HIL: the C guard inside OpenIBR's EMT loop

Software in the loop at a fixed step. The compiled C99 guard (`guard/holdfast_guard.c`, unchanged) runs every 50 us inside OpenIBR's 80 kHz EMT test-harness loop, next to OpenIBR's own controller, with measurement non-idealities and an online grid strength estimator in front of it. Code: `adapters/openibr/sil/`. Every number below comes from a JSON file written by `run_sil.py` from runs of `sil_host.exe`; this file is written by `make_result.py`.

All timing is on an x86 laptop under Windows. It is not a DSP measurement.

## Setup

| piece | what runs |
|---|---|
| plant | OpenIBR `ieee_cigre_dll/test_harness/ac_network.c` and `converter_sim.c` (branch `harness/scripted-fault-sweeps`), linked unchanged: Thevenin grid of strength HARNESS_SCR, balanced grid EMF sag to HARNESS_VF for HARNESS_TF, 80 kHz forward Euler |
| controller | OpenIBR `gfm_battery_app.c` with machine_model_A and the companion modules, linked unchanged, called at its own 5 kHz (200 us), the same calls the IEEE/CIGRE DLL wrapper makes |
| supervisory loop | 50 us fixed step (every 4 plant steps): ADC model, estimator, tuner, guard |
| ADC | 12-bit, full scale 1.5 pu (V) and 2.5 pu (I) peak, Gaussian noise sigma 0.005 pu (V) and 0.005 pu (I) per sample |
| transport delay | 2 samples of 50 us (100 us) on V and I, seen by the estimator AND by OpenIBR's controller |
| PLL / estimator lag | SRF-PLL (5 Hz) used for frequency only; estimator frame integrates the PLL frequency through a 0.5 s low-pass (30 s once estimation starts); one-cycle moving average plus a first-order low-pass of 0.05 s on the dq phasors |
| excitation | reactive power dither 0.1 pu at 3 Hz added to Q_request from t = 2.2 s |
| dispatch | P_request = 1.0 MW (1.0 pu) from t = 0.5 s; PWM starts once OpenIBR's acChecks qualify the grid (requalify time 2 s, set in `gfm_battery_app.c`) |
| timeline | estimator runs from 2.6 s, setting committed once at 5.5 s, fault at 6.0 s, run ends 4 s after clearing |

The guard source is compiled byte for byte (SHA-256 in `sil_footprint.json`). Its two table headers are generated from `adapters/openibr/envelope_openibr.json` by `gen_tables.py`: certified CCT at P = 1.0 pu, minimum over sags 0, 0.3, 0.5 pu, SCR {2, 3, 5}, H {1, 2.5, 5} s, D {1, 2, 4}. The cell table is all zero, because no between-grid-point proofs exist for the OpenIBR model, so the guard can only admit grid values of (H, D). The repo's own generic tables (D 5 to 40) do not match OpenIBR's damping scale and are not used in the loop.

The setting is changed mid-run by calling OpenIBR's own `set_machineModel_MECHANICAL_CFG_InertialConstant`, `set_machineModel_MECHANICAL_CFG_kDamper` and `machineModel_update_derived_config`, the calls `app_task_init` makes. The IEEE/CIGRE DLL interface itself does not expose a runtime parameter change.

## 1. Online SCR estimator with a bound

Model `V = E0 + E1 (t - t_c) + Z I` (complex, network per unit), recursive least squares with forgetting 0.999 at 1 kHz. The linear EMF term absorbs slow rotation of the estimator frame. Bound: if every equation error is at most ebar, `|Z_hat - Z| <= ebar * sum_k w_k |g_k|` with `g_k` the row of the RLS gain for Z (worst case over all bounded error sequences), plus a decaying prior term. ebar is NOT known: it is 1.5 times the largest residual of the current fit (two tiers: last 2 s, older). So the interval is an assumption-based worst case, not a proof. `[SCR_lo, SCR_hi] = [1/(|Z_hat| + dz), 1/(|Z_hat| - dz)]` goes to the guard; the guard is called at SCR_lo and at every grid SCR inside the interval, and admits only if all calls admit.

### Design grid (how the dither and filter were chosen)

No fault, seed 1, value at the commit time. Width = dz / |Z_true|. Covered = the true |Z| stayed inside the bound for every supervisory step from 3.6 s to 6.0 s.

| dither Hz | filter s | delay | width SCR 1.5 | width SCR 3 | width SCR 10 | median width | all covered |
|---|---|---|---|---|---|---|---|
| 1 | 0.01 | 0 | 1.09 | 2.80 | 0.39 | 1.09 | yes |
| 1 | 0.01 | 2 | 1.00 | 1.13 | 0.20 | 1.00 | yes |
| 1 | 0.02 | 0 | 1.11 | 2.79 | 0.34 | 1.11 | yes |
| 1 | 0.02 | 2 | 0.83 | 0.99 | 0.15 | 0.83 | yes |
| 1 | 0.05 | 0 | 1.18 | 2.83 | 0.31 | 1.18 | yes |
| 1 | 0.05 | 2 | 0.69 | 0.84 | 0.11 | 0.69 | yes |
| 2 | 0.01 | 0 | 1.54 | 2.93 | 0.28 | 1.54 | yes |
| 2 | 0.01 | 2 | 0.93 | 0.90 | 0.21 | 0.90 | yes |
| 2 | 0.02 | 0 | 1.54 | 2.96 | 0.27 | 1.54 | yes |
| 2 | 0.02 | 2 | 0.74 | 0.67 | 0.17 | 0.67 | yes |
| 2 | 0.05 | 0 | 1.55 | 3.26 | 0.27 | 1.55 | yes |
| 2 | 0.05 | 2 | 0.69 | 0.58 | 0.14 | 0.58 | yes |
| 3 | 0.01 | 0 | 1.28 | 2.77 | 0.34 | 1.28 | yes |
| 3 | 0.01 | 2 | 0.96 | 0.78 | 0.24 | 0.78 | yes |
| 3 | 0.02 | 0 | 1.30 | 2.88 | 0.34 | 1.30 | yes |
| 3 | 0.02 | 2 | 0.83 | 0.62 | 0.22 | 0.62 | yes |
| 3 | 0.05 | 0 | 1.34 | 3.49 | 0.40 | 1.34 | yes |
| 3 | 0.05 | 2 | 0.76 | 0.53 | 0.19 | 0.53 | yes |
| 5 | 0.01 | 0 | 1.33 | 2.99 | 0.40 | 1.33 | yes |
| 5 | 0.01 | 2 | 0.96 | 0.94 | 0.31 | 0.94 | yes |
| 5 | 0.02 | 0 | 1.33 | 3.32 | 0.41 | 1.33 | yes |
| 5 | 0.02 | 2 | 0.82 | 0.75 | 0.31 | 0.75 | yes |
| 5 | 0.05 | 0 | 1.33 | 4.45 | 0.53 | 1.33 | NO |
| 5 | 0.05 | 2 | 0.72 | 0.70 | 0.33 | 0.70 | yes |
| 8 | 0.01 | 0 | 1.32 | 3.24 | 0.47 | 1.32 | yes |
| 8 | 0.01 | 2 | 1.11 | 1.25 | 0.38 | 1.11 | yes |
| 8 | 0.02 | 0 | 1.30 | 3.80 | 0.54 | 1.30 | yes |
| 8 | 0.02 | 2 | 1.04 | 1.03 | 0.38 | 1.03 | yes |
| 8 | 0.05 | 0 | 1.29 | 4.75 | 0.82 | 1.29 | NO |
| 8 | 0.05 | 2 | 0.79 | 1.03 | 0.43 | 0.79 | yes |

Chosen (smallest median width among fully covered rows at the default 2-sample delay): 3 Hz dither, 0.05 s filter. The selection used SCR 1.5, 3 and 10 with seed 1; the accuracy table below adds SCR values and seeds that were not used to choose.

### Accuracy vs the true harness SCR (no fault, 5 noise seeds each)

True SCR: nominal HARNESS_SCR and the exact 60 Hz Thevenin value of the harness network (R = 0.02 pu, X = 1/SCR, plus the 30 pu shunt and its 400 us solver filter). Error is against the exact value. Values at the commit time (5.5 s). Coverage: fraction of supervisory steps from 3.6 s to 6.0 s with the true |Z| inside the bound (worst-case bound) and inside a statistical 3-sigma band for comparison.

| SCR nominal | SCR exact | SCR_hat (min to max over seeds) | error % (mean) | SCR_lo (min) | SCR_hi (max) | bound coverage | 3-sigma coverage |
|---|---|---|---|---|---|---|---|
| 1.5 | 1.496 | 1.28 to 1.36 | -11.8 | 0.78 | 4.41 | 100.0% | 0.0% |
| 2 | 1.995 | 1.63 to 1.65 | -18.1 | 1.02 | 4.04 | 100.0% | 0.0% |
| 2.5 | 2.494 | 2.05 to 2.10 | -16.5 | 1.24 | 6.88 | 100.0% | 0.0% |
| 3 | 2.992 | 2.35 to 2.41 | -20.2 | 1.47 | 5.88 | 100.0% | 0.0% |
| 4 | 3.985 | 3.20 to 3.29 | -18.4 | 1.54 | unbounded | 100.0% | 0.0% |
| 5 | 4.974 | 4.33 to 4.37 | -12.6 | 2.07 | unbounded | 100.0% | 0.0% |
| 7 | 6.932 | 6.53 to 6.67 | -4.8 | 2.99 | unbounded | 100.0% | 3.4% |
| 10 | 9.807 | 9.77 to 9.87 | +0.3 | 8.16 | 12.44 | 100.0% | 90.0% |

The worst-case interval held the true value at every pre-fault step in 40 of 40 runs. The point estimate is biased low (it reads the grid as weaker than it is) for SCR 1.5 to 7, and is within about 1% at SCR 10. The statistical 3-sigma band misses almost always below SCR 10, so the error is a bias, not noise. A low SCR reading makes the guard more conservative, not less.

### Which non-ideality causes the bias (no fault, seed 1)

| variant | SCR | SCR exact | SCR_hat | error % | SCR_lo | SCR_hi |
|---|---|---|---|---|---|---|
| all on (default) | 1.5 | 1.496 | 1.36 | -9.2 | 0.80 | 4.41 |
| all on (default) | 3 | 2.992 | 2.41 | -19.5 | 1.69 | 4.19 |
| all on (default) | 10 | 9.807 | 9.87 | +0.7 | 8.26 | 12.27 |
| no transport delay | 1.5 | 1.496 | 0.97 | -35.0 | 0.52 | 7.41 |
| no transport delay | 3 | 2.992 | 2.18 | -27.2 | 0.62 | unbounded |
| no transport delay | 10 | 9.807 | 9.93 | +1.2 | 7.06 | 16.70 |
| 1 sample delay | 1.5 | 1.496 | 1.16 | -22.7 | 0.45 | unbounded |
| 1 sample delay | 3 | 2.992 | 3.07 | +2.5 | 1.68 | 17.94 |
| 1 sample delay | 10 | 9.807 | 9.84 | +0.3 | 6.41 | 21.08 |
| no sensor noise | 1.5 | 1.496 | 1.29 | -14.0 | 0.87 | 2.50 |
| no sensor noise | 3 | 2.992 | 2.38 | -20.4 | 1.83 | 3.41 |
| no sensor noise | 10 | 9.807 | 9.85 | +0.4 | 8.65 | 11.43 |
| controller sees ideal signals | 1.5 | 1.496 | 0.97 | -35.0 | 0.52 | 7.27 |
| controller sees ideal signals | 3 | 2.992 | 2.18 | -27.0 | 0.62 | unbounded |
| controller sees ideal signals | 10 | 9.807 | 9.93 | +1.2 | 7.12 | 16.39 |
| 16-bit ADC | 1.5 | 1.496 | 1.35 | -9.7 | 0.89 | 2.76 |
| 16-bit ADC | 3 | 2.992 | 2.42 | -19.2 | 1.67 | 4.35 |
| 16-bit ADC | 10 | 9.807 | 9.87 | +0.7 | 8.30 | 12.19 |

Dither and filter here are the chosen ones; they were chosen with the delay on, so the no-delay rows are not tuned.

Spectrum of the dq current before the fault at SCR 3 (`sil_spectrum.json`, 3.5 to 5.5 s, frequencies in the estimator frame). `filtered` is what the RLS sees. `raw` is the unfiltered current sampled every 1 ms, so anything above 500 Hz is aliased and the listed frequency is not the true one.

| delay samples | SCR_hat | filtered: largest components (Hz: pu) | raw: largest components (Hz: pu) |
|---|---|---|---|
| 0 | 2.18 | -0.5: 0.0319, +0.5: 0.0257, -3.0: 0.0091 | -0.5: 0.0320, +0.5: 0.0258, -3.0: 0.0128 |
| 1 | 3.07 | +3.0: 0.0070, -3.0: 0.0069, +2.5: 0.0037 | -326.7: 0.0583, -327.2: 0.0568, -326.2: 0.0371 |
| 2 | 2.41 | +3.0: 0.0070, -3.0: 0.0065, -0.5: 0.0041 | -136.6: 0.0723, -137.1: 0.0621, -136.1: 0.0219 |

With 1 or 2 samples of delay the unfiltered current carries a large fast oscillation (aliased in this trace); without delay the filtered current carries a slow 0.5 Hz component instead. The estimate error does not move monotonically with the delay. I did not isolate the mechanism of the bias.

## 2. Closed loop: tuner, guard, EMT fault sweep

Required ride-through time t_req = 0.3 s (a design choice for this study). Sweep: SCR [1.5, 2.0, 3.0, 5.0, 10.0], sag to [0.0, 0.3, 0.5] pu, fault duration [0.1, 0.2, 0.3, 0.45, 0.6] s, P = 1.0 pu, seed 1.

Policies (the setting is chosen once at 5.5 s and held):

- `fixed`: OpenIBR's default H = 2.5 s, D = 2 everywhere.
- `tuner`: a test-list tuner. From SCR_hat (nearest grid SCR) it takes the cheapest setting (lowest H, then lowest D) whose certified CCT for the shallow 0.5 pu sag alone covers t_req. Applied without a check.
- `guarded`: the same proposal through the guard with the estimator interval. A rejected proposal steps to the next setting in cost order until one is admitted. If none is admitted: `no certified setting`, keep the OpenIBR default, flag it.
- `guarded_oracle`: the same, but the guard gets the exact true SCR (zero width). Separates the estimator's effect from the guard's.

Ride-through = no pole slip (rotor angle swing vs the 60 Hz grid below 180 deg), settled frequency in the last 0.5 s (mean within 0.05 Hz and angle spread below 0.05 rad), and PWM never disabled after the fault starts.

Run stalls: 2 sil_host processes in the sweeps stalled past the 120 s timeout, were killed and rerun with the same inputs (listed under `retries` in the JSON files). Each counted run is a completed rerun.

### Totals per policy

| policy | runs | ride through | slip | PWM trip | not settled (no slip) | no certified setting | settings used |
|---|---|---|---|---|---|---|---|
| fixed | 75 | 75 | 0 | 0 | 0 | 0 | (2.5, 2) |
| tuner | 75 | 75 | 0 | 0 | 0 | 0 | (1, 1) |
| guarded | 75 | 75 | 0 | 0 | 0 | 45 | (1, 1), (1, 4), (2.5, 2) |
| guarded_oracle | 75 | 75 | 0 | 0 | 0 | 30 | (1, 1), (1, 2), (1, 4), (2.5, 2) |

### Per SCR (counts over 3 sags x 5 durations = 15 faults)

| SCR | policy | setting (H, D) | guard verdict on the tuner's proposal | rides through | slips | max swing deg |
|---|---|---|---|---|---|---|
| 1.5 | fixed | (2.5, 2) | - | 15/15 | 0 | 25.8 |
| 1.5 | tuner | (1, 1) | - | 15/15 | 0 | 41.5 |
| 1.5 | guarded | (2.5, 2) (no certified setting) | rejected | 15/15 | 0 | 25.8 |
| 1.5 | guarded_oracle | (2.5, 2) (no certified setting) | rejected | 15/15 | 0 | 25.8 |
| 2 | fixed | (2.5, 2) | - | 15/15 | 0 | 9.5 |
| 2 | tuner | (1, 1) | - | 15/15 | 0 | 14.5 |
| 2 | guarded | (2.5, 2) (no certified setting) | rejected | 15/15 | 0 | 9.5 |
| 2 | guarded_oracle | (2.5, 2) (no certified setting) | rejected | 15/15 | 0 | 9.5 |
| 3 | fixed | (2.5, 2) | - | 15/15 | 0 | 30.2 |
| 3 | tuner | (1, 1) | - | 15/15 | 0 | 47.6 |
| 3 | guarded | (2.5, 2) (no certified setting) | rejected | 15/15 | 0 | 30.2 |
| 3 | guarded_oracle | (1, 4) | rejected | 15/15 | 0 | 19.7 |
| 5 | fixed | (2.5, 2) | - | 15/15 | 0 | 29.8 |
| 5 | tuner | (1, 1) | - | 15/15 | 0 | 46.9 |
| 5 | guarded | (1, 4) | rejected | 15/15 | 0 | 19.5 |
| 5 | guarded_oracle | (1, 2) | rejected | 15/15 | 0 | 32.0 |
| 10 | fixed | (2.5, 2) | - | 15/15 | 0 | 22.5 |
| 10 | tuner | (1, 1) | - | 15/15 | 0 | 35.7 |
| 10 | guarded | (1, 1) | admitted | 15/15 | 0 | 35.7 |
| 10 | guarded_oracle | (1, 1) | admitted | 15/15 | 0 | 35.7 |

Guard rejections of the tuner's proposal at the commit: 60 of 75 guarded runs with the estimator interval, 60 of 75 with the true SCR.

### Guard admitted a setting and the EMT run lost synchronism

Admitted and slipped: 0 runs; of these, with fault duration at or below t_req (inside the certified duty): 0.


### EMT vs the phasor certificate

For every run, the phasor certificate of the setting actually used, at the grid SCR at or below the exact true SCR and at that sag, predicts ride-through if the fault duration is at most the certified CCT. Note the exact SCR of the harness network is a little below the nominal value (1.995 at nominal 2, 2.992 at 3, 4.974 at 5, 9.807 at 10, from R = 0.02 pu and the shunt), so nominal SCR 2 falls below the table (no certificate, and the oracle guard finds no certified setting there), SCR 3 uses the SCR 2 row, 5 uses 3, and 10 uses 5.

| outcome | runs |
|---|---|
| cert says ride, EMT rides | 144 |
| cert says ride, EMT FAILS | 0 |
| cert says not certified, EMT rides | 36 |
| cert says not certified, EMT fails | 0 |
| no certificate (SCR below table) | 120 |

The two disagree only in the conservative direction in this sweep: the certificate never predicted a ride-through that EMT missed, and every run the certificate did not cover still rode through in EMT.


No run in the sweep slipped a pole, under any policy.


### Long sags far beyond t_req (0 pu, 1 to 3 s)

No run in the main sweep slipped, so the same four policies were run on 0 pu sags of 1, 2 and 3 s to find where the EMT plant loses synchronism at all. These durations are far beyond every certified CCT (at most 0.60 s), so a slip here is not a soundness violation of the guard.

| SCR | duration s | fixed (2.5, 2) | tuner | guarded | guarded_oracle |
|---|---|---|---|---|---|
| 1.5 | 1 | (2.5, 2) rides 47 deg | (1, 1) rides 66 deg | (2.5, 2) rides 47 deg | (2.5, 2) rides 47 deg |
| 1.5 | 2 | (2.5, 2) rides 108 deg | (1, 1) rides 129 deg | (2.5, 2) rides 108 deg | (2.5, 2) rides 108 deg |
| 1.5 | 3 | (2.5, 2) SLIP 380 deg | (1, 1) SLIP 365 deg | (2.5, 2) SLIP 380 deg | (2.5, 2) SLIP 380 deg |
| 2 | 1 | (2.5, 2) rides 17 deg | (1, 1) rides 23 deg | (2.5, 2) rides 17 deg | (2.5, 2) rides 17 deg |
| 2 | 2 | (2.5, 2) rides 40 deg | (1, 1) rides 48 deg | (2.5, 2) rides 40 deg | (2.5, 2) rides 40 deg |
| 2 | 3 | (2.5, 2) rides 64 deg | (1, 1) rides 72 deg | (2.5, 2) rides 64 deg | (2.5, 2) rides 64 deg |
| 3 | 1 | (2.5, 2) rides 58 deg | (1, 1) rides 81 deg | (2.5, 2) rides 58 deg | (1, 4) rides 40 deg |
| 3 | 2 | (2.5, 2) rides 140 deg | (1, 1) rides 171 deg | (2.5, 2) rides 140 deg | (1, 4) rides 107 deg |
| 3 | 3 | (2.5, 2) SLIP 377 deg | (1, 1) SLIP 375 deg | (2.5, 2) SLIP 377 deg | (1, 4) SLIP 189 deg |
| 5 | 1 | (2.5, 2) rides 57 deg | (1, 1) rides 80 deg | (1, 4) rides 39 deg | (1, 2) rides 60 deg |
| 5 | 2 | (2.5, 2) rides 133 deg | (1, 1) rides 161 deg | (1, 4) rides 101 deg | (1, 2) rides 137 deg |
| 5 | 3 | (2.5, 2) SLIP 379 deg | (1, 1) SLIP 380 deg | (1, 4) rides 173 deg | (1, 2) SLIP 374 deg |
| 10 | 1 | (2.5, 2) rides 44 deg | (1, 1) rides 62 deg | (1, 1) rides 62 deg | (1, 1) rides 62 deg |
| 10 | 2 | (2.5, 2) rides 102 deg | (1, 1) rides 122 deg | (1, 1) rides 122 deg | (1, 1) rides 122 deg |
| 10 | 3 | (2.5, 2) rides 162 deg | (1, 1) SLIP 183 deg | (1, 1) SLIP 183 deg | (1, 1) SLIP 183 deg |

Slips in the long-sag set: 14 of 60 runs, all at 3 s. 
Guard-admitted settings that slipped there: 4 (all at 3 s, 5x or more beyond the certified CCT).


## 3. Timing and footprint (x86 laptop, Windows; not a DSP)

Serial runs, one process, HIGH_PRIORITY_CLASS and a TIME_CRITICAL thread pinned to one core, SCR 1.5, 3 and 10, guarded policy, 0 pu sag for 0.3 s. QPC ticks are 100 ns, too coarse for one guard call, so each call is also timed with `rdtsc` between `lfence`s (TSC rate from QPC over the run). Per-call numbers include the timer overhead (shown). Step numbers come from runs with the per-call timers off. Budget per supervisory step: 50 us.

| rep | SCR | guard calls | per call p50 / p99 / p99.9 TSC ticks | per call p50 / p99 / max ns | rdtsc pair p50 ticks | step p50 / p99 / p99.9 / max us | steps over 50 us | full SIL steps over 50 us | wall s for sim s |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 1.5 | 5284006 | 70 / 106 / 136 | 35 / 53 / 30913 | 38 | 0.5 / 1.4 / 1.6 / 43 | 0 of 154000 | 1 of 205999 | 0.23 for 10.3 |
| 0 | 3 | 4983238 | 68 / 80 / 82 | 34 / 40 / 43588 | 36 | 0.5 / 1.4 / 1.8 / 40 | 0 of 154000 | 0 of 205999 | 0.23 for 10.3 |
| 0 | 10 | 3243269 | 68 / 80 / 82 | 34 / 40 / 29335 | 40 | 0.5 / 1.5 / 1.8 / 447 | 1 of 154000 | 1 of 205999 | 0.21 for 10.3 |
| 1 | 1.5 | 5284006 | 70 / 84 / 106 | 35 / 42 / 99759 | 36 | 0.5 / 1.3 / 1.5 / 46 | 0 of 154000 | 0 of 205999 | 0.23 for 10.3 |
| 1 | 3 | 4983238 | 70 / 84 / 88 | 35 / 42 / 33576 | 36 | 0.5 / 1.4 / 2.0 / 36 | 0 of 154000 | 0 of 205999 | 0.23 for 10.3 |
| 1 | 10 | 3243269 | 70 / 80 / 100 | 35 / 40 / 54173 | 38 | 0.5 / 1.5 / 1.8 / 37 | 0 of 154000 | 0 of 205999 | 0.21 for 10.3 |
| 2 | 1.5 | 5284006 | 74 / 88 / 96 | 37 / 44 / 34744 | 36 | 0.6 / 1.5 / 1.8 / 37 | 0 of 154000 | 0 of 205999 | 0.26 for 10.3 |
| 2 | 3 | 4983238 | 68 / 82 / 98 | 34 / 41 / 54433 | 36 | 0.5 / 1.3 / 1.5 / 42 | 0 of 154000 | 0 of 205999 | 0.23 for 10.3 |
| 2 | 10 | 3243269 | 68 / 80 / 82 | 34 / 40 / 57187 | 38 | 0.5 / 1.5 / 1.9 / 34 | 0 of 154000 | 0 of 205999 | 0.22 for 10.3 |

TSC ticks are at the invariant TSC rate, not core clock cycles. The core clock follows the laptop's power state, so these times hold for the state the laptop was in during these runs. Per-call p50 minus the rdtsc pair overhead: 28 to 38 ticks over the 9 runs.

TSC rate measured 2.00 GHz. The supervisory step includes the estimator (PLL, moving average, RLS, a 100-sample slice of the bound pass) and the guard search (up to 9 candidates, each checked over the SCR interval). The max column is not a worst-case execution time: it includes operating-system preemption, and Windows is not a real-time OS.

Guard object size (gcc, x86-64, `objdump -h`, `sil_footprint.json`):

| object | flags | code (.text) bytes | constant tables (.rdata) bytes | RAM (.data + .bss) bytes |
|---|---|---|---|---|
| guard, OpenIBR tables (used in the loop) | -O2 | 928 | 256 | 0 |
| guard, OpenIBR tables | -Os | 576 | 256 | 0 |
| guard, repo generic tables | -O2 | 784 | 768 | 0 |
| guard, repo generic tables | -Os | 560 | 768 | 0 |
| estimator code (state is separate) | -O2 | 4944 | 208 | 16 |

The guard uses no RAM of its own (no globals, no heap); its stack use is a few locals. The estimator state (`sil_est`, mostly the 8000-sample history for the bound) is 427344 bytes, too large for many DSPs as written; a shorter history or a recursive bound would be needed there.

## Limits

- Software in the loop on a PC, not hardware in the loop: no real ADC, PWM or DSP. The fixed step is simulated time; the loop is not paced to a wall clock. Overruns above count compute time against the 50 us budget.
- One inverter, OpenIBR's own test network (a Thevenin source behind R + jX with a solver filter), balanced EMF sags only. No unbalanced faults, phase jumps, or frequency events in this loop.
- The guard tables come from the phasor certificate of the OpenIBR model at P = 1.0 pu, on a 3 x 3 x 3 grid with no cell proofs, so only 27 settings can ever be admitted, and SCR between grid values is snapped down (decision marked not proved). SCR above 5 uses the SCR 5 row.
- The estimator interval is worst case only under its own assumption (equation errors at most 1.5 times the largest fit residual). It held in these runs; it is not a proof. The point estimate is biased low at SCR 1.5 to 7 with the transport delay on.
- The estimator needs a 0.1 pu reactive dither. That is a real cost and is larger than a "small" natural variation.
- The tuner is a simple test-list rule for this model, not the learned policy in `learn/` (that policy outputs the generic model's settings, D 5 to 40, which OpenIBR does not use).
- The design grid for the estimator was chosen on SCR 1.5, 3 and 10, seed 1; these are part of the evaluation set.
- Peak instantaneous phase current after fault onset, as sampled by the ADC model, ranged 1.61 to 3.85 pu of rated peak across the main sweep, above OpenIBR's 1.6 pu current limit setting (field `imax_pu`). I did not analyse it.
- One seed in the fault sweep. Timing is x86 under Windows; a C2000 or similar target still has to be measured.

## Reproduce

```
sh adapters/openibr/sil/build.sh          # needs ~/OpenIBR on branch harness/scripted-fault-sweeps and gcc (msys64 ucrt64)
cd adapters/openibr/sil
python run_sil.py design
python run_sil.py estimator
python run_sil.py nonideal
python run_sil.py closed
python run_sil.py spectrum
python run_sil.py timing     # run alone
python run_sil.py footprint
python make_result.py
```

OpenIBR is Apache 2.0, copyright 2025 Heron Power Electronics Company. The SIL links its sources from a local checkout at build time and does not copy them into this repo.
