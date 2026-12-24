# Holdfast adapter for OpenIBR: certified boundary replayed in OpenIBR's own EMT harness

## Setup
- Machine model: OpenIBR `machine_model_A`, phasor model `openibr_smib_v2.py` (rotor power taken before the current limiter) and its `certify_classical` energy certificate with basin check.
- Fixed parameters: kDroop = 1.0, Xs = 0.3, Ilim = 1.6, f0 = 60 Hz.
- Grid: P in [0.8, 1.0] pu, SCR in [2.0, 3.0, 5.0], H in [1.0, 2.5, 5.0] s, D in [1.0, 2.0, 4.0], sag depth VF in [0.0, 0.3, 0.5] pu. 162 points.
- Certified CCT: longest Tf on a 0.02 s scan from 0.02 s to 0.60 s where certify_classical is True. A CCT equal to the top of the scan is capped by the scan.
- Certified CCT range over the grid: 0.12 s to 0.60 s. Points with certified CCT > 0: 162 of 162.
- CCT capped at the top of the scan (0.60 s) at 109 points.

## EMT replay at the certified boundary
- Harness: OpenIBR controller DLL (`ieee_cigre_dll/build`, branch emt-sweep) in OpenIBR's C test harness via `holdfast-gfm/emt/run_emt.py`, 80 kHz converter and network, grid EMF sag.
- Point settings sent to the DLL: HF_H = H, HF_D = D, HF_KDROOP = 1.0, HF_XS = 0.3, HF_ILIM = 1.6; HF_P = P, HF_SCR = SCR, HF_VF = VF, HF_TF = Tf.
- Points with certified CCT > 0: 162. Replayed: 50 points. Subsample: even subsample over the ordered list of positive-CCT points (stride over the list); 50 of 162 points, 100 of the allowed 150 EMT runs, cap set to 100 runs because each run took about 26 to 30 s on this machine (100 EMT runs, max 100).
- Ride-through = no pole slip (angle swing below pi) and settled rotor frequency at the end.

## Soundness (EMT at Tf = certified CCT)
- EMT ride-throughs: 50 of 50.
- Failures: 0.
- No EMT failure at a certified CCT on the replayed points.
- Max swing at the certified CCT over the replayed points: max 58.7 deg, median 36.7 deg.

## Margin (EMT at Tf = certified CCT + 0.1 s)
- EMT ride-throughs: 50 of 50; slipped or not settled: 0.
- Max swing at CCT + 0.1 s: max 70.6 deg, median 42.0 deg.

## Per-point results (replayed points)

| P | SCR | H | D | VF | certified CCT [s] | EMT @ CCT ok | EMT @ CCT+0.1 ok | max swing @ CCT [deg] | max swing @ CCT+0.1 [deg] |
|---|---|---|---|---|---|---|---|---|---|
| 0.8 | 2.0 | 1.0 | 1.0 | 0.0 | 0.30 | True | True | 52.4 | 70.6 |
| 0.8 | 2.0 | 1.0 | 2.0 | 0.0 | 0.46 | True | True | 54.4 | 68.7 |
| 0.8 | 2.0 | 1.0 | 4.0 | 0.3 | 0.60 | True | True | 38.7 | 43.9 |
| 0.8 | 2.0 | 2.5 | 1.0 | 0.3 | 0.54 | True | True | 58.7 | 65.4 |
| 0.8 | 2.0 | 2.5 | 2.0 | 0.3 | 0.60 | True | True | 50.6 | 57.6 |
| 0.8 | 2.0 | 2.5 | 4.0 | 0.3 | 0.60 | True | True | 38.5 | 43.7 |
| 0.8 | 2.0 | 5.0 | 1.0 | 0.5 | 0.60 | True | True | 48.8 | 51.6 |
| 0.8 | 2.0 | 5.0 | 2.0 | 0.5 | 0.60 | True | True | 41.6 | 45.6 |
| 0.8 | 2.0 | 5.0 | 4.0 | 0.5 | 0.60 | True | True | 34.7 | 37.9 |
| 0.8 | 3.0 | 1.0 | 2.0 | 0.0 | 0.56 | True | True | 51.2 | 62.5 |
| 0.8 | 3.0 | 1.0 | 4.0 | 0.0 | 0.60 | True | True | 35.4 | 43.2 |
| 0.8 | 3.0 | 2.5 | 1.0 | 0.0 | 0.38 | True | True | 44.2 | 57.5 |
| 0.8 | 3.0 | 2.5 | 2.0 | 0.0 | 0.56 | True | True | 48.2 | 59.1 |
| 0.8 | 3.0 | 2.5 | 4.0 | 0.3 | 0.60 | True | True | 26.8 | 30.8 |
| 0.8 | 3.0 | 5.0 | 1.0 | 0.3 | 0.60 | True | True | 42.4 | 46.2 |
| 0.8 | 3.0 | 5.0 | 2.0 | 0.3 | 0.60 | True | True | 34.6 | 39.1 |
| 0.8 | 3.0 | 5.0 | 4.0 | 0.5 | 0.60 | True | True | 23.2 | 25.5 |
| 0.8 | 5.0 | 1.0 | 1.0 | 0.5 | 0.60 | True | True | 13.5 | 13.6 |
| 0.8 | 5.0 | 1.0 | 2.0 | 0.5 | 0.60 | True | True | 14.0 | 14.5 |
| 0.8 | 5.0 | 1.0 | 4.0 | 0.5 | 0.60 | True | True | 12.6 | 13.7 |
| 0.8 | 5.0 | 2.5 | 2.0 | 0.0 | 0.60 | True | True | 27.5 | 33.3 |
| 0.8 | 5.0 | 2.5 | 4.0 | 0.0 | 0.60 | True | True | 18.4 | 22.4 |
| 0.8 | 5.0 | 5.0 | 1.0 | 0.0 | 0.48 | True | True | 26.1 | 32.8 |
| 0.8 | 5.0 | 5.0 | 2.0 | 0.3 | 0.60 | True | True | 18.1 | 19.7 |
| 0.8 | 5.0 | 5.0 | 4.0 | 0.3 | 0.60 | True | True | 14.4 | 16.1 |
| 1.0 | 2.0 | 1.0 | 1.0 | 0.3 | 0.24 | True | True | 43.4 | 56.1 |
| 1.0 | 2.0 | 1.0 | 2.0 | 0.3 | 0.40 | True | True | 46.8 | 57.0 |
| 1.0 | 2.0 | 1.0 | 4.0 | 0.5 | 0.60 | True | True | 45.1 | 49.3 |
| 1.0 | 2.0 | 2.5 | 1.0 | 0.5 | 0.42 | True | True | 52.8 | 58.3 |
| 1.0 | 2.0 | 2.5 | 2.0 | 0.5 | 0.60 | True | True | 53.8 | 59.3 |
| 1.0 | 2.0 | 5.0 | 1.0 | 0.0 | 0.14 | True | True | 38.2 | 46.6 |
| 1.0 | 2.0 | 5.0 | 2.0 | 0.0 | 0.22 | True | True | 37.7 | 45.0 |
| 1.0 | 2.0 | 5.0 | 4.0 | 0.0 | 0.38 | True | True | 42.5 | 48.9 |
| 1.0 | 3.0 | 1.0 | 1.0 | 0.0 | 0.24 | True | True | 38.7 | 55.2 |
| 1.0 | 3.0 | 1.0 | 2.0 | 0.3 | 0.60 | True | True | 47.2 | 52.8 |
| 1.0 | 3.0 | 1.0 | 4.0 | 0.3 | 0.60 | True | True | 35.2 | 40.8 |
| 1.0 | 3.0 | 2.5 | 1.0 | 0.3 | 0.46 | True | True | 48.3 | 54.0 |
| 1.0 | 3.0 | 2.5 | 2.0 | 0.5 | 0.60 | True | True | 36.5 | 39.1 |
| 1.0 | 3.0 | 2.5 | 4.0 | 0.5 | 0.60 | True | True | 30.3 | 33.6 |
| 1.0 | 3.0 | 5.0 | 1.0 | 0.5 | 0.60 | True | True | 42.2 | 43.3 |
| 1.0 | 3.0 | 5.0 | 2.0 | 0.5 | 0.60 | True | True | 36.9 | 39.9 |
| 1.0 | 5.0 | 1.0 | 1.0 | 0.0 | 0.30 | True | True | 26.3 | 35.5 |
| 1.0 | 5.0 | 1.0 | 2.0 | 0.0 | 0.46 | True | True | 27.7 | 35.2 |
| 1.0 | 5.0 | 1.0 | 4.0 | 0.0 | 0.60 | True | True | 24.6 | 30.1 |
| 1.0 | 5.0 | 2.5 | 1.0 | 0.3 | 0.60 | True | True | 24.4 | 24.7 |
| 1.0 | 5.0 | 2.5 | 2.0 | 0.3 | 0.60 | True | True | 23.1 | 24.9 |
| 1.0 | 5.0 | 2.5 | 4.0 | 0.3 | 0.60 | True | True | 19.0 | 21.4 |
| 1.0 | 5.0 | 5.0 | 1.0 | 0.3 | 0.60 | True | True | 26.5 | 27.1 |
| 1.0 | 5.0 | 5.0 | 2.0 | 0.5 | 0.60 | True | True | 20.1 | 21.2 |
| 1.0 | 5.0 | 5.0 | 4.0 | 0.5 | 0.60 | True | True | 16.9 | 18.5 |

## Honest limits
- The certificate is phasor (RMS), not EMT.
- Only balanced grid EMF sags are checked; no unbalanced faults, no phase jumps.
- Single inverter (one machine against a Thevenin grid), not a multi-machine plant.
- The harness network is OpenIBR's test network, not a real plant.
- The EMT replay covers an even subsample of the certified points, not all of them; see the list above.
- A certified CCT equal to the top of the scan (0.60 s) is limited by the scan range.

## Reproduce
```
python adapters/openibr/envelope_openibr.py
python adapters/openibr/replay.py
python adapters/openibr/make_result.py
```
