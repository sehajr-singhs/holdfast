# Holdfast learned layer and SCR estimation error

## What was built

- `learn/policy.py`: a numpy-only MLP (`input` = estimated SCR, `hidden` = 8 tanh, softmax over the discrete (H, D) grid). Weights are saved to `learn/policy.json`.
- Training objective: minimize H plus a penalty of 100.0 when any of the three sags [0.05, 0.3, 0.5] fails at T_REQ = 0.04 s, at P0 = 1.0 pu, using `verify/model.simulate`.
- Training set: 25 SCR values from 1.6 to 9.5, drawn off the certified grid. The policy has no P0 input: it is trained and evaluated at P0 = 1.0 pu only, because the certificate table and the guard cover P0 = 1.0 only.
- Training result: loss 20.405623954502172 to 0.5000018737402228, final expected cost 0.5000018726642755, mean per-site best achievable cost 0.5, seed 0, 5000 epochs, learning rate 0.05.
- `bench/benchmark_learned.py`: evaluates the fixed setting, the test-list rule, the learned policy without guard, and the learned policy with the C guard on the certified grid SCR values. It also runs the SCR estimation error sweep (guard `scr_rel_err` = 0.3). Output: `bench/benchmark_learned.json`.
- `bench/make_result.py`: generates this file from `learn/policy.json` and `bench/benchmark_learned.json`.
- No changes to `verify/model.py`, `verify/certify.py`, `guard/holdfast_guard.c`, `guard/holdfast_guard.h`, `verify/envelope.py` or `site/`. `verify/envelope.py` was not re-run.

## Training note

The MLP was trained with a softmax over its action costs. The objective only charges H, with no charge for D, so the policy chooses H = 0.5, D = 40.0 on the test grid. The training set starts above the weakest test grid point, so the learned policy fails the deepest sag at SCR 1.5 when it is not guarded.

## Benchmark on the certified grid (no estimation error)

Required ride-through time T_REQ = 0.04 s for all three sags. Fixed setting: H = 4.0, D = 5.0 (certified at weakest grid SCR = 2.0).

| policy | sites failing a required sag | sites flagged "no certified setting" | mean H where a setting was used |
|---|---|---|---|
| fixed | 1 | 0 | 4.0 s |
| test_list | 2 | 0 | 0.6 s |
| learned | 1 | 0 | 0.5 s |
| learned_guarded | 0 | 1 | 1.875 s |

Per-site results:

| SCR | fixed | test_list | learned | learned_guarded |
|---|---|---|---|---|
| 1.5 | H=4.0, D=5.0, rides_all=False, failed_sags=[0.05, 0.3] | H=1.0, D=20.0, rides_all=False, failed_sags=[0.05, 0.3] | H=0.5, D=40.0, rides_all=False, failed_sags=[0.05] | no certified setting |
| 2.0 | H=4.0, D=5.0, rides_all=True, failed_sags=[] | H=0.5, D=20.0, rides_all=False, failed_sags=[0.05] | H=0.5, D=40.0, rides_all=True, failed_sags=[] | H=4.0, D=5.0, rides_all=True, failed_sags=[] |
| 3.0 | H=4.0, D=5.0, rides_all=True, failed_sags=[] | H=0.5, D=20.0, rides_all=True, failed_sags=[] | H=0.5, D=40.0, rides_all=True, failed_sags=[] | H=2.0, D=20.0, rides_all=True, failed_sags=[] |
| 5.0 | H=4.0, D=5.0, rides_all=True, failed_sags=[] | H=0.5, D=20.0, rides_all=True, failed_sags=[] | H=0.5, D=40.0, rides_all=True, failed_sags=[] | H=1.0, D=40.0, rides_all=True, failed_sags=[] |
| 10.0 | H=4.0, D=5.0, rides_all=True, failed_sags=[] | H=0.5, D=20.0, rides_all=True, failed_sags=[] | H=0.5, D=40.0, rides_all=True, failed_sags=[] | H=0.5, D=40.0, rides_all=True, failed_sags=[] |

## SCR estimation error sweep

Policy and guard see SCR_est = SCR_true * (1 + e) for e in [-0.3, -0.15, 0.0, 0.15, 0.3]. The guard is given scr_rel_err = 0.3. Simulation always uses SCR_true.

| e | learned fails | learned no certified setting | learned mean H | learned_guarded fails | learned_guarded off-grid failures | learned_guarded on-grid failures | learned_guarded no certified setting | learned_guarded mean H | admitted with off-grid guard SCR | admitted with on-grid guard SCR |
|---|---|---|---|---|---|---|---|---|---|---|
| -0.30 | 1 | 0 | 0.5 s | 0 | 0 | 0 | 3 | 3.0 s | 2 | 0 |
| -0.15 | 1 | 0 | 0.5 s | 0 | 0 | 0 | 3 | 2.5 s | 2 | 0 |
| +0.00 | 1 | 0 | 0.5 s | 0 | 0 | 0 | 2 | 2.3333333333333335 s | 3 | 0 |
| +0.15 | 1 | 0 | 0.5 s | 0 | 0 | 0 | 2 | 2.3333333333333335 s | 3 | 0 |
| +0.30 | 1 | 0 | 0.5 s | 0 | 0 | 0 | 2 | 2.3333333333333335 s | 3 | 0 |

Important note on off-grid SCR: the guard is proven sound only when the SCR value it evaluates is a grid point. With `scr_rel_err` = 0.3, the guard evaluates scr_est * (1 - scr_rel_err), which is off-grid for every admitted setting in this sweep, including at e = 0. Off-grid SCR makes the guard use the minimum over the cell corners, which is NOT proven sound: CCT is not monotone in H on this grid (README limits), so the corner bound is not a guarantee at intermediate SCR values. In this sweep every failure of learned_guarded that happened in the off-grid case is counted in the off-grid failures column; any failure in the on-grid case is counted separately in the on-grid failures column. The sweep observed 0 off-grid failures and 0 on-grid failures across all e. This is an observed result on this sweep, not a soundness proof for off-grid SCR.

## Limits

- Phasor (RMS) model of one inverter on a Thevenin grid. No EMT, no hardware, no unbalanced faults.
- The learned policy takes only SCR and is trained at P0 = 1.0 pu. Other load levels are not supported because the certificate and the guard cover only P0 = 1.0.
- Training uses 25 off-grid SCR values in [1.6, 9.5] and a fixed failure penalty. The policy chooses D = 40.0 everywhere because D carries no cost in the objective.
- The learned unguarded policy fails at SCR 1.5 because the training range starts above 1.5. The guard solves this by rejecting and reporting no certified setting, at the cost of higher H.
- The guard is sound only at grid points (SCR, H, D). In the error sweep the 0.3 relative uncertainty margin pushes the guard's SCR evaluation off-grid, so every admitted sweep setting used the corner bound. No failure occurred in that sweep, but the corner bound is not proven sound.
- SCR estimation error is a synthetic multiplicative error on SCR, not a real estimator. No estimator is implemented in this repository.
- The fixed policy and the test-list rule are copied from the existing benchmark logic; no new certificate or simulation model was added.

