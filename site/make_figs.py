"""Figures for the Holdfast site (PNG, site/figs) and whitepaper (PDF, site/whitepaper/figs).

Every plotted value is read from a results JSON in this repo. One accent color, grays for everything else.
Run: python site/make_figs.py
"""
import json, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT_PNG = ROOT / "site" / "figs"; OUT_PNG.mkdir(exist_ok=True)
OUT_PDF = ROOT / "site" / "whitepaper" / "figs"; OUT_PDF.mkdir(parents=True, exist_ok=True)
INK, INK2, GRID, LIGHT = "#111111", "#6b6b6b", "#e8e8e8", "#bdbdbd"
ACC = "#2353d8"
ACC_RAMP = ["#a9bcf0", "#6687e4", "#2353d8"]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "legend.frameon": False,
                     "figure.dpi": 170, "pdf.fonttype": 42, "axes.axisbelow": True, "lines.linewidth": 2})


def J(rel):
    return json.load(open(ROOT / rel, encoding="utf-8"))


def save(fig, name):
    fig.tight_layout()
    fig.savefig(OUT_PNG / f"{name}.png", facecolor="white")
    fig.savefig(OUT_PDF / f"{name}.pdf", facecolor="white")
    plt.close(fig); print("wrote", name)


# 1. certified envelope at grid points, SCR x H at D = 20
env = J("verify/envelope.json")
SCR, H, D = env["SCR"], env["H"], env["D"]
cct = np.array(env["cct"], float); true = np.array(env["true_cct"], float); envl = np.array(env["envelope"], float)
k = D.index(20.0)
fig, ax = plt.subplots(figsize=(6.4, 3.2))
cmap = matplotlib.colors.LinearSegmentedColormap.from_list("b", ["#f3f6fd", "#0f2f8a"])
v = envl[:, :, k] * 1000
im = ax.imshow(v, cmap=cmap, origin="lower", aspect="auto")
for i in range(len(SCR)):
    for j in range(len(H)):
        ax.text(j, i, f"{v[i, j]:.0f}", ha="center", va="center", fontsize=8.5, color="white" if v[i, j] > v.max() * 0.6 else INK)
ax.set_xticks(range(len(H)), [f"{h:g}" for h in H]); ax.set_yticks(range(len(SCR)), [f"{s:g}" for s in SCR])
ax.set_xlabel("virtual inertia H [s]"); ax.set_ylabel("grid strength (SCR)"); ax.grid(False)
fig.colorbar(im, label="certified ride-through [ms]")
save(fig, "f1_envelope")

# 2. certified vs simulated ride-through limit at the grid points
fig, ax = plt.subplots(figsize=(4.6, 4.0))
c = cct.ravel() * 1000; t = true.ravel() * 1000
top = max(t) * 1.05
ax.plot([0, top], [0, top], color=INK2, lw=1, ls="--")
ax.text(top * 0.62, top * 0.66, "certified = simulated", color=INK2, fontsize=8, rotation=38)
ax.scatter(t, c, s=12, color=ACC, alpha=0.75, edgecolor="none")
ax.set_xlim(0, top); ax.set_ylim(0, top)
ax.set_xlabel("simulated ride-through limit [ms] (10 ms steps)"); ax.set_ylabel("certified ride-through [ms]")
ax.text(0.04, 0.95, f"{c.size} points, {env['soundness_violations']} violations\nat certified time minus 1 ms",
        transform=ax.transAxes, va="top", fontsize=8.5, color=INK)
save(fig, "f2_certified_vs_true")

# 3. rule benchmark
b = J("bench/benchmark.json")
names = [("fixed", "one fixed setting"), ("adaptive", "tuned on a test list"), ("guarded", "adaptive + guard")]
n = len(b["rows"])
fails = [sum(1 for r in b["rows"] if r[k_]["rides_all"] is False) for k_, _ in names]
meanH = [np.mean([r[k_]["H"] for r in b["rows"] if r[k_]["H"] is not None]) for k_, _ in names]
fig, ax = plt.subplots(1, 2, figsize=(7.6, 2.5))
cols = [LIGHT, LIGHT, ACC]
ax[0].barh([l for _, l in names], fails, color=cols, height=0.5); ax[0].set_xlabel(f"sites failing a required sag (of {n})")
ax[0].invert_yaxis(); ax[0].set_xlim(0, n); ax[0].grid(axis="y", visible=False)
for i, x in enumerate(fails): ax[0].text(x + 0.08, i, str(x), va="center", fontsize=9, color=INK)
ax[1].barh([l for _, l in names], meanH, color=cols, height=0.5); ax[1].set_xlabel("mean inertia H used [s]")
ax[1].invert_yaxis(); ax[1].set_yticklabels([]); ax[1].grid(axis="y", visible=False)
for i, x in enumerate(meanH): ax[1].text(x + 0.05, i, f"{x:.2f}", va="center", fontsize=9, color=INK)
save(fig, "f3_benchmark")

# 4. 2-D cells: proved for the whole cell vs corner minimum
cl = J("verify/cells.json"); ec = np.array(cl["env_cell"], float) * 1000; co = np.array(cl["corner"], float) * 1000
fig, ax = plt.subplots(figsize=(4.6, 4.0))
top = co.max() * 1.05
ax.plot([0, top], [0, top], color=INK2, lw=1, ls="--")
ax.scatter(co.ravel(), ec.ravel(), s=16, color=ACC, edgecolor="none")
ax.set_xlim(0, top); ax.set_ylim(0, top)
ax.set_xlabel("corner minimum (heuristic) [ms]"); ax.set_ylabel("proved for the whole cell [ms]")
save(fig, "f4_cells")

# 5. continuous SCR: proved time per SCR cell, one line per H cell (D cell 5 to 10)
A = J("verify/cells3d.json")
ca = np.array(A["env_cell"], float) * 1000                # [scr cell][H cell][D cell], Xg ascending
xe = np.array(A["x_edges"], float)                          # Xg edges, 0 = SCR infinity
fig, ax = plt.subplots(figsize=(6.4, 3.2))
Hc = A["H"]
ylab = [ca[-1, j, 0] for j in range(len(Hc) - 1)]
for j in range(1, len(ylab)):                     # keep end labels at least 3.2 ms apart
    ylab[j] = max(ylab[j], ylab[j - 1] + 3.2)
for j in range(len(Hc) - 1):
    y = ca[:, j, 0]
    col = ACC if j == len(Hc) - 2 else [LIGHT, "#9a9a9a", INK2][j % 3]
    ax.stairs(y, xe, color=col, lw=1.8, baseline=None)
    ax.text(xe[-1] * 1.01, ylab[j], f"H {Hc[j]:g} to {Hc[j + 1]:g} s", va="center", fontsize=8, color=INK)
ax.set_xlim(0, xe[-1] * 1.22)
ticks = [10, 5, 3, 2, 1.5]
ax.set_xticks([1 / s for s in ticks], [f"{s:g}" for s in ticks])
for s in ticks: ax.axvline(1 / s, color=GRID, lw=0.8, zorder=0)
ax.set_xlabel(f"grid strength SCR (axis linear in grid reactance 1/SCR, {ca.shape[0]} proved SCR cells)")
ax.set_ylabel("proved ride-through [ms]"); ax.grid(axis="x", visible=False)
ax.set_title(f"D cell {A['D'][0]:g} to {A['D'][1]:g}, every SCR inside each cell, all sags", fontsize=9, color=INK2, loc="left")
save(fig, "f5_scr_cells")

# 6. SIL estimator: worst-case interval vs the exact harness SCR
S = J("adapters/openibr/sil/sil_summary.json")
est = S["estimator"]
fig, ax = plt.subplots(figsize=(6.4, 3.6))
for i, x in enumerate(est):
    hi = x["hi_max"] if (x["hi_max"] is not None and x["hi_max"] > 0) else None
    top = hi if hi else 40
    ax.plot([i, i], [x["lo_min"], top], color=LIGHT, lw=6, solid_capstyle="butt")
    if hi is None: ax.text(i, 38, "unbounded", ha="center", va="top", fontsize=7, color=INK2, rotation=90)
    ax.plot([i - 0.25, i + 0.25], [x["exact"]] * 2, color=INK, lw=1.5)
    ax.plot([i, i], [x["hat_min"], x["hat_max"]], color=ACC, lw=3, solid_capstyle="butt")
    ax.plot([i], [x["hat_min"]], "o", color=ACC, ms=5, mec="white", mew=1)
ax.set_yscale("log"); ax.set_ylim(0.5, 40)
ax.set_yticks([0.5, 1, 2, 3, 5, 10, 20], ["0.5", "1", "2", "3", "5", "10", "20"]); ax.minorticks_off()
ax.set_xticks(range(len(est)), [f"{x['scr']:g}" for x in est]); ax.set_xlabel("nominal harness SCR")
ax.set_ylabel("SCR"); ax.grid(axis="x", visible=False)
ax.plot([], [], color=LIGHT, lw=6, label="worst-case interval sent to the guard")
ax.plot([], [], "o", color=ACC, ms=5, label="point estimate (lowest seed)")
ax.plot([], [], color=INK, lw=1.5, label="exact harness SCR")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, fontsize=7.2)
save(fig, "f6_estimator")

# 7. phase jump certificate vs the IEEE 2800 25 degree requirement
pj = J("verify/phasejump.json"); req = J("verify/phasejump_ieee.json")["requirement_deg"]
fig, ax = plt.subplots(1, 2, figsize=(7.6, 2.9), sharey=True)
for a, key, ttl in [(ax[0], "theta_pos_deg", "positive jump"), (ax[1], "theta_neg_deg", "negative jump")]:
    for i, p0 in enumerate(pj["P0"]):
        a.plot(pj["SCR"], pj[key][i], color=ACC_RAMP[i], marker="o", ms=4)
        yl = pj[key][i][-1]
        if abs(yl - req) < 4: yl = req + 5
        a.text(pj["SCR"][-1] * 1.04, yl, f"P0 {p0:g}", va="center", fontsize=8, color=INK)
    a.axhline(req, color=INK, lw=1, ls="--")
    if a is ax[0]:
        a.text(3.6, req - 9, f"IEEE 2800-2022: {req:g} deg", fontsize=7.5, color=INK)
    a.set_xscale("log"); a.set_xticks(pj["SCR"], [f"{s:g}" for s in pj["SCR"]]); a.minorticks_off()
    a.set_xlim(pj["SCR"][0] * 0.9, pj["SCR"][-1] * 1.6)
    a.set_xlabel("SCR"); a.set_title(ttl, fontsize=9, color=INK2, loc="left")
ax[0].set_ylabel("certified max jump [deg]")
save(fig, "f7_phasejump")
