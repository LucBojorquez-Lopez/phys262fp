"""
Figure for the budding demonstration.

    python budding_figure.py RUN_DIR

Reads budding.json / control.json (and their snapshots) written by budding_demo.py and writes
RUN_DIR/budding_demo.png. Four panels:
  (a) snapshots of the triangular array as the islands grow and are released;
  (b) size of the largest island against sweeps, with and without release;
  (c) the island free energy F(n) = -dmu*n + sigma*L(n) at several driving forces, with the
      coverage range reported for the real assembled layer marked;
  (d) composition of the released buds against the composition imposed on the reservoir.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import budding_demo as bd  # noqa: E402
import full_simulator as fs  # noqa: E402
import plotting as pl  # noqa: E402

RUN = Path(sys.argv[1])
bud = json.loads((RUN / "budding.json").read_text())
ctl = json.loads((RUN / "control.json").read_text())
snaps = np.load(RUN / "budding_snapshots.npy")
p = bud["params"]
L_ROWS, L_COLS = p["n_rows"], p["n_cols"]
N_SHELL = bud["N_SHELL"]
lat = fs.build_lattice(L_ROWS, L_COLS, "triangular")
# recompute the line tension over all saved configurations rather than trusting the stored value
_V = fs.energy_tables(fs.Params(V_GP=p["V_GP"], V_PP=p["V_PP"]))[0]
_sig = [bd.measure_line_tension(st, lat.bonds, _V) for st in snaps]
SIGMA = float(np.nanmean(_sig))
SIGMA_SMOOTH = 1.0          # a smooth close-packed edge: 2 rim bonds per spacing, each half a bond

fig = plt.figure(figsize=(13.5, 6.6))
gs = fig.add_gridspec(2, 4, height_ratios=[0.52, 1.0], hspace=0.30, wspace=0.33,
                      left=0.055, right=0.985, top=0.775, bottom=0.10)

# ---- (a) snapshots -----------------------------------------------------------------------------
HEX = np.stack([np.cos(np.radians(30 + 60 * np.arange(6))),
                np.sin(np.radians(30 + 60 * np.arange(6)))], axis=1) / np.sqrt(3)
cells = lat.xy[:, None, :] + HEX[None, :, :]
palette = np.array([pl.COLOR[fs.G], pl.COLOR[fs.P], pl.COLOR[fs.E]])
pick = np.linspace(1, len(snaps) - 1, 4).astype(int)
for j, k in enumerate(pick):
    ax = fig.add_subplot(gs[0, j])
    st = snaps[k]
    ax.add_collection(PolyCollection(cells, facecolors=palette[st], edgecolors=palette[st],
                                     linewidths=0.25))
    ax.set_xlim(lat.xy[:, 0].min() - 1, lat.xy[:, 0].max() + 1)
    ax.set_ylim(lat.xy[:, 1].min() - 1, lat.xy[:, 1].max() + 1)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    n_rel = sum(h["released"] for h in bud["history"] if h["sweep"] <= bud["snapshot_sweeps"][k])
    ax.set_title(f"{bud['snapshot_sweeps'][k]} sweeps\n{n_rel} buds released so far", fontsize=8)
fig.text(0.055, 0.845, "(a)  triangular array, one hexagon per assembly unit "
                       "(G blue, P orange, empty grey); the box is a periodic parallelogram",
         fontsize=9, weight="bold")

# ---- (b) largest island against time -------------------------------------------------------
ax = fig.add_subplot(gs[1, 0:2])
for res, lab, col in ((ctl, "no release (control)", "#7a7a7a"), (bud, "with release", "#2a78d6")):
    sw = np.array([h["sweep"] for h in res["history"]])
    big = np.array([h["largest"] for h in res["history"]]) / N_SHELL
    ax.plot(sw / 1000, big, color=col, lw=1.0, label=lab)
ax.axhline(bud["F_BUD"], color="#b3261e", ls="--", lw=1.0, label=f"release at {bud['F_BUD']:.2f}")
ax.set_xlabel("sweeps (thousands)")
ax.set_ylabel("largest island / complete shell")
ax.set_title("(b)  release turns runaway growth into a sawtooth", fontsize=9, weight="bold")
ax.legend(frameon=False, fontsize=7.5)
ax.spines[["top", "right"]].set_visible(False)
ax.grid(color="0.93", lw=0.6)

# ---- (c) free energy of an island ------------------------------------------------------------
ax = fig.add_subplot(gs[1, 2])
n = np.arange(0, N_SHELL + 1)
ax.axvspan(0.40, 0.67, color="#ffe9b0", zorder=0, label="reported coverage, 40-67%")
for dmu, col in ((0.30, "#2a78d6"), (0.10, "#7b4fb5"), (0.03, "#d95f02")):
    F = bd.free_energy(n, dmu, SIGMA) / p["T"]
    ax.plot(n / N_SHELL, F, color=col, lw=1.2, label=f"driving force {dmu:.2f} per site")
    crit = int(np.argmax(F))
    ax.plot(crit / N_SHELL, F[crit], "o", color=col, ms=4)
ax.axhline(0, color="0.6", lw=0.8)
ax.set_xlabel("coverage, island / complete shell")
ax.set_ylabel("F(n) / T")
ax.set_title(f"(c)  critical size (dot) moves into the\nreported band as the driving force falls",
             fontsize=9, weight="bold")
ax.legend(frameon=False, fontsize=6.5, loc="lower left",
          title=f"sigma = {SIGMA:.2f}|V_GG| (rough rim;\nsmooth edge would give "
                f"{SIGMA_SMOOTH:.2f})", title_fontsize=6.5)
ax.spines[["top", "right"]].set_visible(False)
ax.grid(color="0.93", lw=0.6)

# ---- (d) composition of the released buds ----------------------------------------------------
ax = fig.add_subplot(gs[1, 3])
imposed = bd.P_FRACTION / (1 + bd.P_FRACTION)
if bud["buds"]:
    xp = np.array([b["x_P"] for b in bud["buds"]])
    ax.hist(xp, bins=np.linspace(0, max(0.06, xp.max() * 1.3), 13), color="#2a78d6",
            edgecolor="white", linewidth=0.6)
    ax.axvline(xp.mean(), color="#2a78d6", lw=1.4, label=f"buds: {xp.mean():.3f}")
ax.axvline(imposed, color="#b3261e", ls="--", lw=1.2, label=f"reservoir: {imposed:.3f}")
ax.set_xlabel("P fraction of the released bud")
ax.set_ylabel("buds")
ax.set_title("(d)  the minority species is\nleft behind", fontsize=9, weight="bold")
ax.legend(frameon=False, fontsize=7)
ax.spines[["top", "right"]].set_visible(False)

fig.suptitle(f"Budding demonstration: triangular array {L_ROWS}x{L_COLS}, grand canonical, "
             f"T = {p['T']:g}, V_GG = {p['V_GG']:g}, V_GP = {p['V_GP']:g}, V_PP = {p['V_PP']:g}; "
             f"a complete shell is {N_SHELL} units\n"
             f"Curvature enters only through the rim of the spherical cap "
             f"(measured line tension {SIGMA:.2f}|V_GG| per lattice spacing). "
             f"DEMONSTRATION -- see the caveats in budding_demo.py",
             fontsize=9.5)
fig.savefig(RUN / "budding_demo.png", dpi=150)
print("wrote", RUN / "budding_demo.png")

released = bud["buds"]
print(f"buds released: {len(released)}")
if released:
    cov = np.array([b["coverage"] for b in released])
    xp = np.array([b["x_P"] for b in released])
    print(f"  coverage at release: mean {cov.mean():.2f}, range {cov.min():.2f}-{cov.max():.2f}")
    print(f"  P fraction in buds:  mean {xp.mean():.4f} vs {imposed:.4f} imposed on the reservoir "
          f"(ratio {xp.mean() / imposed:.2f})")
for res, lab in ((bud, "with release"), (ctl, "control")):
    big = np.array([h["largest"] for h in res["history"]]) / N_SHELL
    print(f"  {lab:13s}: largest island, final {big[-1]:.2f}, max {big.max():.2f}, "
          f"mean over last half {big[len(big) // 2:].mean():.2f} shells")
