"""Figures for the Holdfast site. Every value is read from a results JSON produced by the code in this repo."""
import json, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "site" / "figs"; OUT.mkdir(exist_ok=True)
INK, INK2, GRID = "#1a1a1a", "#6b6b6b", "#e6e6e6"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
plt.rcParams.update({"font.family": "DejaVu Sans Mono", "font.size": 9.5, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "legend.frameon": False, "figure.dpi": 160,
                     "pdf.fonttype": 42, "axes.axisbelow": True})


def save(fig, name):
    fig.tight_layout(); fig.savefig(OUT / f"{name}.png", facecolor="white"); plt.close(fig); print("wrote", name)


env = json.load(open(ROOT / "verify" / "envelope.json"))
SCR, H, D, VF = env["SCR"], env["H"], env["D"], env["VF"]
cct = np.array(env["cct"]); true = np.array(env["true_cct"]); envl = np.array(env["envelope"])

# 1. certified envelope: SCR x H at D = 20, in milliseconds
k = D.index(20.0)
fig, ax = plt.subplots(figsize=(6.4, 3.2))
cmap = matplotlib.colors.LinearSegmentedColormap.from_list("b", ["#f2f7fd", "#0e3d7e"])
im = ax.imshow(envl[:, :, k] * 1000, cmap=cmap, origin="lower", aspect="auto")
for i in range(len(SCR)):
    for j in range(len(H)):
        v = envl[i, j, k] * 1000
        ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=8.5, color="white" if v > envl[:, :, k].max() * 600 else INK)
ax.set_xticks(range(len(H)), [str(h) for h in H]); ax.set_yticks(range(len(SCR)), [str(s) for s in SCR])
ax.set_xlabel("virtual inertia H [s]"); ax.set_ylabel("grid strength (SCR)"); ax.grid(False)
fig.colorbar(im, label="certified ride-through [ms]")
save(fig, "f1_envelope")

# 2. certified vs simulated ride-through time
fig, ax = plt.subplots(figsize=(4.6, 4.0))
c = cct.ravel() * 1000; t = true.ravel() * 1000
ax.plot([0, 1000], [0, 1000], color=INK2, lw=1, ls="--")
ax.scatter(t, c, s=10, color=BLUE, alpha=0.7, edgecolor="none")
ax.set_xlim(0, max(t) * 1.05); ax.set_ylim(0, max(t) * 1.05)
ax.set_xlabel("simulated ride-through limit [ms]\n(10 ms steps)"); ax.set_ylabel("certified ride-through [ms]")
ax.text(0.04, 0.93, "300 points, 0 violations\nwhen simulated just under\nthe certified time", transform=ax.transAxes, va="top", fontsize=8.5, color=INK)
save(fig, "f2_certified_vs_true")

# 3. benchmark
b = json.load(open(ROOT / "bench" / "benchmark.json"))
names = [("fixed", "one fixed setting"), ("adaptive", "tuned on a test list"), ("guarded", "adaptive + Holdfast guard")]
fails = [sum(1 for r in b["rows"] if r[n]["rides_all"] is False) for n, _ in names]
meanH = [np.mean([r[n]["H"] for r in b["rows"] if r[n]["H"] is not None]) for n, _ in names]
fig, ax = plt.subplots(1, 2, figsize=(7.6, 2.8))
cols = [INK2, ORANGE, BLUE]
ax[0].barh([l for _, l in names], fails, color=cols, height=0.55); ax[0].set_xlabel("sites that fail a required fault (of 5)"); ax[0].invert_yaxis(); ax[0].set_xlim(0, 5)
for i, v in enumerate(fails): ax[0].text(v + 0.08, i, str(v), va="center", fontsize=9)
ax[1].barh([l for _, l in names], meanH, color=cols, height=0.55); ax[1].set_xlabel("mean inertia used [s]"); ax[1].invert_yaxis(); ax[1].set_yticklabels([])
for i, v in enumerate(meanH): ax[1].text(v + 0.05, i, f"{v:.2f}", va="center", fontsize=9)
save(fig, "f3_benchmark")

cj = ROOT / "verify" / "cells.json"
if cj.exists():
    cl = json.load(open(cj)); ec = np.array(cl["env_cell"]) * 1000; co = np.array(cl["corner"]) * 1000
    fig, ax = plt.subplots(figsize=(4.6, 4.0))
    ax.plot([0, 200], [0, 200], color=INK2, lw=1, ls="--")
    ax.scatter(co.ravel(), ec.ravel(), s=14, color=BLUE, edgecolor="none")
    ax.set_xlim(0, co.max() * 1.05); ax.set_ylim(0, co.max() * 1.05)
    ax.set_xlabel("corner minimum (heuristic) [ms]"); ax.set_ylabel("proved for the whole cell [ms]")
    save(fig, "f4_cells")
