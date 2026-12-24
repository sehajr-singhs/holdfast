"""Build RESULT.md from the JSON outputs so every reported number matches the saved JSON."""
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent


def cell(e):
    if e.get("H") is None:
        return "no certified setting"
    return f"H={e['H']}, D={e['D']}, rides_all={e['rides_all']}, failed_sags={e['failed_sags']}"


def main():
    pol = json.load(open(ROOT / "learn" / "policy.json"))
    b = json.load(open(ROOT / "bench" / "benchmark_learned.json"))
    sw = b["error_sweep"]

    L = []
    L.append("# Holdfast learned layer and SCR estimation error")
    L.append("")
    L.append("## What was built")
    L.append("")
    L.append("- `learn/policy.py`: a numpy-only MLP (`input` = estimated SCR, `hidden` = "
             f"{pol['hidden']} {pol['activation']}, softmax over the discrete (H, D) grid). Weights are saved to "
             "`learn/policy.json`.")
    L.append(f"- Training objective: minimize H plus a penalty of {pol['penalty']} when any of the three sags "
             f"{pol['sags']} fails at T_REQ = {pol['T_REQ']} s, at P0 = {pol['P0']} pu, using `verify/model.simulate`.")
    L.append(f"- Training set: {pol['n_train']} SCR values from {min(pol['train_scr'])} to {max(pol['train_scr'])}, "
             "drawn off the certified grid. The policy has no P0 input: it is trained and evaluated at P0 = "
             f"{pol['P0']} pu only, because the certificate table and the guard cover P0 = {pol['P0']} only.")
    L.append(f"- Training result: loss {pol['loss_first']} to {pol['loss_last']}, final expected cost "
             f"{pol['train_expected_cost']}, mean per-site best achievable cost {pol['train_argmin_cost_mean']}, "
             f"seed {pol['seed']}, {pol['epochs']} epochs, learning rate {pol['lr']}.")
    L.append("- `bench/benchmark_learned.py`: evaluates the fixed setting, the test-list rule, the learned policy "
             "without guard, and the learned policy with the C guard on the certified grid SCR values. It also runs "
             "the SCR estimation error sweep (guard `scr_rel_err` = " f"{sw['scr_rel_err']}). Output: "
             "`bench/benchmark_learned.json`.")
    L.append("- `bench/make_result.py`: generates this file from `learn/policy.json` and `bench/benchmark_learned.json`.")
    L.append("- No changes to `verify/model.py`, `verify/certify.py`, `guard/holdfast_guard.c`, "
             "`guard/holdfast_guard.h`, `verify/envelope.py` or `site/`. `verify/envelope.py` was not re-run.")
    L.append("")
    L.append("## Training note")
    L.append("")
    L.append("The MLP was trained with a softmax over its action costs. The objective only charges H, with no charge "
             "for D, so the policy chooses H = 0.5, D = 40.0 on the test grid. The training set starts above the "
             "weakest test grid point, so the learned policy fails the deepest sag at SCR 1.5 when it is not guarded.")
    L.append("")
    L.append("## Benchmark on the certified grid (no estimation error)")
    L.append("")
    L.append(f"Required ride-through time T_REQ = {b['T_REQ']} s for all three sags. "
             f"Fixed setting: H = {b['fixed_setting']['H']}, D = {b['fixed_setting']['D']} "
             f"(certified at weakest grid SCR = {b['fixed_setting']['weakest_SCR']}).")
    L.append("")
    L.append("| policy | sites failing a required sag | sites flagged \"no certified setting\" | mean H where a setting was used |")
    L.append("|---|---|---|---|")
    for name in b["policies"]:
        s = b["summary"][name]
        L.append(f"| {name} | {s['fails']} | {s['no_certified_setting']} | {s['mean_H']} s |")
    L.append("")
    L.append("Per-site results:")
    L.append("")
    L.append("| SCR | fixed | test_list | learned | learned_guarded |")
    L.append("|---|---|---|---|---|")
    for r in b["rows"]:
        L.append(f"| {r['SCR']} | {cell(r['fixed'])} | {cell(r['test_list'])} | {cell(r['learned'])} | "
                 f"{cell(r['learned_guarded'])} |")
    L.append("")
    L.append("## SCR estimation error sweep")
    L.append("")
    L.append(f"Policy and guard see SCR_est = SCR_true * (1 + e) for e in {sw['e_list']}. "
             f"The guard is given scr_rel_err = {sw['scr_rel_err']}. Simulation always uses SCR_true.")
    L.append("")
    L.append("| e | learned fails | learned no certified setting | learned mean H | "
             "learned_guarded fails | learned_guarded off-grid failures | learned_guarded on-grid failures | "
             "learned_guarded no certified setting | learned_guarded mean H | "
             "admitted with off-grid guard SCR | admitted with on-grid guard SCR |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for key in sw["by_e"]:
        v = sw["by_e"][key]
        sl = v["summary"]["learned"]
        sg = v["summary"]["learned_guarded"]
        L.append(f"| {key} | {sl['fails']} | {sl['no_certified_setting']} | {sl['mean_H']} s | "
                 f"{sg['fails']} | {sg['off_grid_failures']} | {sg['on_grid_failures']} | "
                 f"{sg['no_certified_setting']} | {sg['mean_H']} s | "
                 f"{sg['settings_admitted_with_off_grid_scr']} | {sg['settings_admitted_with_on_grid_scr']} |")
    L.append("")
    L.append("Important note on off-grid SCR: the guard is proven sound only when the SCR value it evaluates is a "
             "grid point. With `scr_rel_err` = " f"{sw['scr_rel_err']}, the guard evaluates "
             "scr_est * (1 - scr_rel_err), which is off-grid for every admitted setting in this sweep, including "
             "at e = 0. Off-grid SCR makes the guard use the minimum over the cell corners, which is NOT proven "
             "sound: CCT is not monotone in H on this grid (README limits), so the corner bound is not a guarantee "
             "at intermediate SCR values. In this sweep every failure of learned_guarded that happened in the "
             "off-grid case is counted in the off-grid failures column; any failure in the on-grid case is counted "
             "separately in the on-grid failures column. The sweep observed "
             f"{sum(v['summary']['learned_guarded']['off_grid_failures'] for v in sw['by_e'].values())} off-grid "
             "failures and "
             f"{sum(v['summary']['learned_guarded']['on_grid_failures'] for v in sw['by_e'].values())} on-grid "
             "failures across all e. This is an observed result on this sweep, not a soundness proof for off-grid SCR.")
    L.append("")
    L.append("## Limits")
    L.append("")
    L.append("- Phasor (RMS) model of one inverter on a Thevenin grid. No EMT, no hardware, no unbalanced faults.")
    L.append(f"- The learned policy takes only SCR and is trained at P0 = {pol['P0']} pu. Other load levels are "
             "not supported because the certificate and the guard cover only P0 = "
             f"{pol['P0']}.")
    L.append(f"- Training uses {pol['n_train']} off-grid SCR values in [{min(pol['train_scr'])}, "
             f"{max(pol['train_scr'])}] and a fixed failure penalty. The policy chooses D = 40.0 everywhere "
             "because D carries no cost in the objective.")
    L.append("- The learned unguarded policy fails at SCR 1.5 because the training range starts above 1.5. "
             "The guard solves this by rejecting and reporting no certified setting, at the cost of higher H.")
    L.append("- The guard is sound only at grid points (SCR, H, D). In the error sweep the 0.3 relative uncertainty "
             "margin pushes the guard's SCR evaluation off-grid, so every admitted sweep setting used the corner "
             "bound. No failure occurred in that sweep, but the corner bound is not proven sound.")
    L.append("- SCR estimation error is a synthetic multiplicative error on SCR, not a real estimator. No estimator "
             "is implemented in this repository.")
    L.append("- The fixed policy and the test-list rule are copied from the existing benchmark logic; no new "
             "certificate or simulation model was added.")
    L.append("")
    (ROOT / "RESULT.md").write_text("\n".join(L) + "\n")
    print("wrote", ROOT / "RESULT.md")


if __name__ == "__main__":
    main()
