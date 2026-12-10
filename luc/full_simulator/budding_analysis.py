"""
Analysis and figures for budding_scan.py runs (Budding Agent, 2026-12-09).

    python budding_analysis.py OUT_DIR [--tag pilot]

Reads OUT_DIR/summary.csv and OUT_DIR/runs/*.json and writes OUT_DIR/analysis/:
    rate_map.png        growth rate over (|V_GG|, Delta), one panel per p_flip, with the
                        measured target contour k*N_shell = 18 molecules/s
    traces.png          N_G(t) against PHYSICAL time, with the truncated-exponential fit
    snapshots.png       the final configuration of a selection of runs
    fits.csv            per run: the fitted k, N_inf and t_90 of N(t) = N0 + (Ninf-N0)(1-e^-kt)
and, with --shape (for the long runs), THE SHAPE TEST:
    long_accumulation.png   N(t) per |V_GG|, every replica, against the measured curve (k = 0.005/s)
    long_shape.png          ln(1 - f) against t, f = fraction of the rise done: a straight line
                            IS the truncated exponential, curvature is a different law
    long_summary.png        k, beta, gamma against |V_GG|
    long_shape.csv          per point: k, t_90 (fitted and read off directly), beta, gamma
where beta and gamma come from fitting the growth law dN/dt ~ (1 - x)^beta x^gamma, x = N/N_inf.
Luc's truncated exponential is beta = 1, gamma = 0 (bare adsorption onto the remaining free area);
rim-limited growth of a compact island is gamma ~ 1/2 early (rim ~ sqrt N) and beta ~ 1/2 late
(a closing hole).  The rates come from FIRST-PASSAGE times at fixed levels of x, so replicas whose
timing differs are pooled in x, not averaged in t (averaging S-curves in time fakes an exponential).
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import uniform_filter1d
from scipy.optimize import curve_fit

import full_simulator as fs
import budding_scan as bs

SPECIES_COLOUR = {fs.G: "#2d6fd0", fs.P: "#e8761b", fs.E: "#d9d9d9"}


def _n(r):
    """Occupied sites over time: Gag + Gag-Pol (what the tension term and the measured 40-66%
    occupancy count).  Runs from before Gag-Pol was switched on only recorded n_G, which is
    the same thing there."""
    return np.array(r.get("n_occ", r["n_G"]))


def load(out_dir):
    out = Path(out_dir)
    rows = []
    for jp in sorted((out / "runs").glob("*.json")):
        r = json.loads(jp.read_text())
        if r.get("status") == "ok":
            rows.append(r)
    return rows


# ---------------------------------------------------------------- the accumulation fit
def trunc_exp(t, N0, Ninf, k):
    return N0 + (Ninf - N0) * (1.0 - np.exp(-k * t))


def fit_accumulation(t, n):
    """Fit N(t) = N0 + (Ninf - N0)(1 - exp(-kt)).  Returns (N0, Ninf, k, rms, t90) or None.
    t90 is when the curve has covered 90% of its rise, ln(10)/k."""
    t, n = np.asarray(t, float), np.asarray(n, float)
    if len(t) < 8 or t[-1] <= 0 or n.max() <= n[0]:
        return None
    span = max(n.max() - n[0], 1.0)
    p0 = [n[0], n.max(), 1.0 / max(t[-1], 1e-9)]
    try:
        popt, _ = curve_fit(trunc_exp, t, n, p0=p0, maxfev=20000,
                            bounds=([-np.inf, n[0], 1e-9], [np.inf, n[0] + 1e4 * span, 1e6]))
    except Exception:                                   # noqa: BLE001 - a failed fit is a result
        return None
    rms = float(np.sqrt(np.mean((trunc_exp(t, *popt) - n) ** 2)))
    return dict(N0=float(popt[0]), Ninf=float(popt[1]), k=float(popt[2]), rms=rms,
                t90=float(np.log(10) / popt[2]))


# ---------------------------------------------------------------- figures
def rate_map(rows, path, target=None):
    """Growth rate over (|V_GG|, Delta), one panel per p_flip."""
    target = target or bs.K_ACCUM_S * bs.N_SHELL
    pf = sorted({r["spec"]["p_flip"] for r in rows})
    allrate = np.array([r["rate_per_s"] for r in rows], float)
    good = allrate[np.isfinite(allrate) & (allrate > 0)]
    vmin = float(np.log10(good.min())) if good.size else -2.0
    vmax = float(np.log10(good.max())) if good.size else 6.0
    fig, axes = plt.subplots(1, len(pf), figsize=(4.4 * len(pf), 4.2), squeeze=False)
    for ax, f in zip(axes[0], pf):
        sel = [r for r in rows if r["spec"]["p_flip"] == f]
        V = np.array([r["spec"]["V_GG"] for r in sel])
        D = np.array([r["spec"]["Delta"] for r in sel])
        rate = np.array([r["rate_per_s"] for r in sel], float)
        runaway = ~np.isfinite(rate)
        grew = np.isfinite(rate) & (rate > 0)
        shrank = np.isfinite(rate) & (rate <= 0)
        sc = ax.scatter(V[grew], D[grew], c=np.log10(rate[grew]), s=170, marker="s",
                        cmap="viridis", vmin=vmin, vmax=vmax)
        if shrank.any():          # the seed shrank: it was below the critical nucleus
            ax.scatter(V[shrank], D[shrank], facecolors="none", edgecolors="crimson", s=170,
                       marker="s", linewidths=1.6)
        if runaway.any():         # filled the box before a rate could be fitted
            ax.scatter(V[runaway], D[runaway], color="0.45", s=170, marker="X", linewidths=0)
        near = grew & (np.abs(np.log10(np.where(grew, rate, 1.0)) - np.log10(target)) < 0.3)
        if near.any():
            ax.scatter(V[near], D[near], facecolors="none", edgecolors="white", s=360,
                       marker="s", linewidths=3.0)
        ax.axvline(bs.T_C_HONEYCOMB, color="k", ls=":", lw=1)
        ax.set_title(f"p_flip = {f:g}", fontsize=10)
        ax.set_xlabel("|V_GG|  (kT)")
        plt.colorbar(sc, ax=ax, label="log10 growth rate (molecules/s)")
    axes[0][0].set_ylabel("supersaturation  Delta = 1.5|V_GG| - h_G")
    fig.suptitle(f"Gag island growth rate.  WHITE RING: within 2x of the target "
                 f"k*N_shell = {target:.0f} molecules/s.  RED OPEN SQUARE: the seed SHRANK, so "
                 f"it was below the critical nucleus.  GREY X: ran away and filled the box too "
                 f"fast to fit a rate.  Dotted line: |V_GG| = {bs.T_C_HONEYCOMB:.2f}, below "
                 f"which there are no islands at all.", fontsize=9)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(path, dpi=130)
    plt.close(fig)


def traces(rows, path, max_curves=24):
    """N_G against physical time, with the truncated-exponential fit where it converges."""
    rows = _near_target_first(rows)[:max_curves]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 4.6))
    for r in rows:
        t = np.array(r["sweeps"]) * r["t_sweep_s"]
        n = _n(r)
        sp = r["spec"]
        lab = f"V {sp['V_GG']:g} D {sp['Delta']:g} E_a {bs.Ea_from_p_flip(sp['p_flip']):.1f}"
        ax.plot(t, n, lw=1.1, label=lab)
        ax2.plot(t, n, lw=1.1)
    for a in (ax, ax2):
        a.axhline(bs.N_SHELL, color="k", ls="--", lw=1)
        a.set_xlabel("physical time (s)")
        a.set_ylabel("Gag on the membrane")
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax.set_title("accumulation, linear")
    ax2.set_title("the same, log-log (a flat island grows as t^2, slope 2)")
    ax.legend(fontsize=6, ncol=2)
    fig.suptitle(f"dashed: one complete shell, N_shell = {bs.N_SHELL:.0f} sites", fontsize=9)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(path, dpi=130)
    plt.close(fig)


def _near_target_first(rows, target=None):
    """Runs ordered by how close their growth rate is to the target, unfittable ones last.
    These are the runs the morphology question is actually about."""
    target = target or bs.K_ACCUM_S * bs.N_SHELL

    def key(r):
        rate = r["rate_per_s"]
        if rate is None or not np.isfinite(rate) or rate <= 0:
            return 1e6
        return abs(np.log(rate / target))
    return sorted(rows, key=key)


def snapshots(rows, out_dir, path, n_show=12):
    """Final configuration of a selection of runs, drawn in the true honeycomb geometry.
    Near-target runs first."""
    rows = _near_target_first(rows)[:n_show]
    if not rows:
        return
    cols = min(4, len(rows))
    nrows = int(np.ceil(len(rows) / cols))
    fig, axes = plt.subplots(nrows, cols, figsize=(3.4 * cols, 3.4 * nrows), squeeze=False)
    for ax in axes.ravel():
        ax.axis("off")
    for ax, r in zip(axes.ravel(), rows):
        npz = Path(out_dir) / "runs" / f"{r['run_id']}.npz"
        if not npz.exists():
            continue
        with np.load(npz) as d:
            s = d["snapshots"][-1]
        p = r["params"]
        lat = fs.build_lattice(p["n_rows"], p["n_cols"], p.get("lattice", "honeycomb"))
        for st in (fs.E, fs.P, fs.G):
            m = s == st
            if m.any():
                ax.scatter(lat.xy[m, 0], lat.xy[m, 1], s=1.4, marker="o", linewidths=0,
                           color=SPECIES_COLOUR[st])
        ax.set_aspect("equal")
        ax.axis("off")
        sp = r["spec"]
        ax.set_title(f"V {sp['V_GG']:g}  D {sp['Delta']:g}  E_a {bs.Ea_from_p_flip(sp['p_flip']):.1f}\n"
                     f"N_G {r['final_n_G']} ({r['final_n_G'] / bs.N_SHELL:.2f} shell), "
                     f"{r['final_islands']} islands\n{r['seconds_physical']:.2f} s physical",
                     fontsize=7)
    fig.suptitle("Final configurations.  Blue = Gag, grey = empty.", fontsize=9)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(path, dpi=130)
    plt.close(fig)


def _recentre(xy, occ, box):
    """Plot coordinates shifted so the occupied sites' circular mean sits mid-box.  The lattice
    is periodic, so this is only a change of view; it keeps an island from being drawn split
    across the edges."""
    out = xy.copy()
    for d, L in enumerate(box):
        if occ.any():
            ang = 2 * np.pi * xy[occ, d] / L
            c = np.arctan2(np.sin(ang).mean(), np.cos(ang).mean()) / (2 * np.pi) * L
        else:
            c = L / 2
        out[:, d] = (xy[:, d] - c + L / 2) % L
    return out


def _fmt_t(t):
    """A physical time with a readable unit (the early frames are microseconds to seconds)."""
    if t == 0:
        return "0"
    if t < 1e-3:
        return f"{t * 1e6:.0f} \u00b5s"
    if t < 1.0:
        return f"{t * 1e3:.0f} ms"
    return f"{t:.0f} s" if t >= 10 else f"{t:.1f} s"


def _draw_lattice(ax, lat, s, size=4.0):
    xy = _recentre(lat.xy, s != fs.E, lat.box_size)
    for st in (fs.E, fs.P, fs.G):
        m = s == st
        if m.any():
            ax.scatter(xy[m, 0], xy[m, 1], s=size, marker="o", linewidths=0,
                       color=SPECIES_COLOUR[st])
    ax.set_xlim(0, lat.box_size[0])
    ax.set_ylim(0, lat.box_size[1])
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_color("#bbbbbb")


def evolution_figure(out_dir, runs, path, times=(0, 30, 60, 100, 150, 200, 275, 350, 450, 600,
                                                    850, 1200), show=0):
    """How one point evolves: N(t) of every replica (the one drawn below highlighted, its frames
    marked), then 12 frames of that replica in the true honeycomb geometry."""
    runs = sorted(runs, key=lambda r: r["spec"]["seed"])
    r0 = runs[show]
    p = r0["params"]
    lat = fs.build_lattice(p["n_rows"], p["n_cols"], p.get("lattice", "honeycomb"))
    with np.load(Path(out_dir) / "runs" / f"{r0['run_id']}.npz") as d:
        snaps = d["snapshots"]
    ts = np.array(r0["snapshot_sweeps"]) * r0["t_sweep_s"]
    pick = sorted({int(np.argmin(np.abs(ts - x))) for x in times})

    pol_on = any(int(np.max(r.get("n_P", [0]))) > 0 for r in runs)
    fig = plt.figure(figsize=(15, 9.6))
    gs = fig.add_gridspec(3, 6, height_ratios=[1.0, 1.25, 1.25], hspace=0.32, wspace=0.06)
    if pol_on:      # a separate panel for the Gag-Pol share (never a second y-axis)
        top = gs[0, :].subgridspec(1, 2, width_ratios=[2.3, 1.0], wspace=0.16)
        ax, axp = fig.add_subplot(top[0, 0]), fig.add_subplot(top[0, 1])
    else:
        ax = fig.add_subplot(gs[0, :])
    for r in runs:
        t = np.array(r["sweeps"]) * r["t_sweep_s"]
        f = _n(r) / bs.N_SHELL
        main = r is r0
        ax.plot(t, f, lw=1.6 if main else 1.0, color=SPECIES_COLOUR[fs.G] if main else "#a6a6a6",
                label=f"replica {r['spec']['seed']}" + (" (frames below)" if main else ""),
                zorder=3 if main else 2)
    t0 = np.array(r0["sweeps"]) * r0["t_sweep_s"]
    n0 = _n(r0) / bs.N_SHELL
    plateau = n0[t0 > 0.6 * t0[-1]].mean()
    tt = np.linspace(0, t0[-1], 400)
    ax.plot(tt, trunc_exp(tt, n0[0], plateau, K_TARGET), "k--", lw=1.2,
            label="measured law, k = 0.005/s", zorder=1)
    ax.plot(ts[pick], np.interp(ts[pick], t0, n0), "o", ms=8, mfc="white",
            mec=SPECIES_COLOUR[fs.G], mew=1.5, zorder=4, label="frames below")
    sp = r0["spec"]
    tau = sp.get("tau", 0.0)
    title = (f"|V_GG| = {sp['V_GG']:g} kT,  Delta = {sp['Delta']:g} kT,  tau = {tau:.3g} "
             f"(sigma = {tau * bs.KT_J / (bs.AREA_SITE_NM2 * 1e-18) * 1e3:.2f} mN/m),  "
             f"E_a = {bs.Ea_from_p_flip(sp['p_flip']):.2f} kT")
    if pol_on:
        title += (f"\nGag-Pol: V_GP = {sp.get('V_GP', 0):g}, V_PP = {sp.get('V_PP', 0):g}, "
                  f"V_PE = {sp.get('V_PE', 0):g} kT;  arrives 1:{float(sp.get('pol_ratio') or 0):g};  "
                  f"Gag <-> Gag-Pol exchange {'on' if sp.get('exchange', True) else 'off'}")
    ax.set_title(title, fontsize=10)
    ax.set_xlabel("physical time (s)")
    ax.set_ylabel("f = N / N_shell")
    ax.set_ylim(0, max(0.75, plateau * 1.12))
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.grid(alpha=0.25, lw=0.6)
    ax.legend(fontsize=8, loc="lower right", frameon=False)
    if pol_on:
        for r in runs:
            t = np.array(r["sweeps"]) * r["t_sweep_s"]
            nocc, nP = np.array(r["n_occ"], float), np.array(r["n_P"], float)
            fr = 100.0 * uniform_filter1d(nP / np.maximum(nocc, 1), 25)   # 0/1, not NaN, at start
            fr[nocc == 0] = np.nan
            main = r is r0
            axp.plot(t, fr, lw=1.6 if main else 1.0,
                     color=SPECIES_COLOUR[fs.P] if main else "#a6a6a6", zorder=3 if main else 2)
        ratio = float(sp.get("pol_ratio") or 20.0)
        axp.axhline(100.0 / (1.0 + ratio), color="k", ls="--", lw=1.0,
                    label=f"cytosol, 1:{ratio:g} = {100.0 / (1.0 + ratio):.1f}%")
        axp.set_xlabel("physical time (s)")
        axp.set_ylabel("Gag-Pol share of bound (%)")
        axp.set_ylim(bottom=0)
        for s_ in ("top", "right"):
            axp.spines[s_].set_visible(False)
        axp.grid(alpha=0.25, lw=0.6)
        axp.legend(fontsize=8, loc="upper right", frameon=False)

    for k, i in enumerate(pick[:12]):
        a = fig.add_subplot(gs[1 + k // 6, k % 6])
        s = snaps[i]
        if pol_on:
            _draw_pol(a, lat, s, size=4.0)       # Gag-Pol enlarged: the minority to be seen
        else:
            _draw_lattice(a, lat, s)
        sz = bs.island_sizes(s, lat.bonds)
        n_isl = int((sz >= 5).sum())
        nP = int((s == fs.P).sum())
        a.set_title(f"t = {_fmt_t(ts[i])}\nf = {(s != fs.E).sum() / bs.N_SHELL:.2f}, "
                    f"{n_isl} island{'s' if n_isl != 1 else ''}"
                    + (f", {nP} Pol" if nP else ""), fontsize=8.5)
    fig.suptitle("One bud forming in a virion-sized patch (64 x 56 honeycomb, periodic; each "
                 "frame centred on the bud).  Blue = Gag, orange = Gag-Pol"
                 + (" (drawn enlarged)" if pol_on else "") + ", grey = bare membrane.",
                 fontsize=10.5)
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)


def finals_figure(out_dir, runs, path):
    """The final configuration of every replica of one point, side by side."""
    runs = sorted(runs, key=lambda r: r["spec"]["seed"])
    fig, axes = plt.subplots(1, len(runs), figsize=(3.3 * len(runs), 4.6), squeeze=False)
    for a, r in zip(axes[0], runs):
        p = r["params"]
        lat = fs.build_lattice(p["n_rows"], p["n_cols"], p.get("lattice", "honeycomb"))
        with np.load(Path(out_dir) / "runs" / f"{r['run_id']}.npz") as d:
            s = d["snapshots"][-1]
        _draw_lattice(a, lat, s)
        sz = bs.island_sizes(s, lat.bonds)
        nG = int((s != fs.E).sum())                     # occupied: Gag + Gag-Pol
        a.set_title(f"replica {r['spec']['seed']}: f = {nG / bs.N_SHELL:.2f}\n"
                    f"largest island {sz[0] if sz.size else 0}, free Gag "
                    f"{nG - (sz[0] if sz.size else 0)}", fontsize=8.5)
    fig.suptitle(f"Final configurations at t = {r['seconds_physical']:.0f} s", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(path, dpi=130)
    plt.close(fig)


def edge_figure(runs, path):
    """Edge length (occupied-empty bonds) against filling f, every replica, compared with the
    SHAPE of two geometries (each scaled to the data at f = 0.5, so only shapes are compared):
    a spherical cap's rim ~ sqrt(f (1 - f)) and a flat disc's edge ~ sqrt(f)."""
    fig, ax = plt.subplots(figsize=(7.2, 4.3))
    allL = []
    for r in sorted(runs, key=lambda r: r["spec"]["seed"]):
        ti = np.array(r["island_sweeps"])
        t = np.array(r["sweeps"])
        f = np.interp(ti, t, _n(r)) / bs.N_SHELL
        L = np.array(r["island_interface"], float)
        ax.plot(f, L, ".", ms=3, alpha=0.6, label=f"replica {r['spec']['seed']}")
        allL.append((f, L))
    f_all = np.concatenate([a for a, _ in allL])
    L_all = np.concatenate([b for _, b in allL])
    near = np.abs(f_all - 0.5) < 0.04
    L5 = np.median(L_all[near]) if near.any() else np.median(L_all)
    ff = np.linspace(0.05, 0.95, 200)
    ax.plot(ff, L5 * np.sqrt(ff * (1 - ff)) / 0.5, "k-", lw=1.4, label="cap rim ~ sqrt(f(1-f))")
    ax.plot(ff, L5 * np.sqrt(ff / 0.5), "k:", lw=1.4, label="flat disc ~ sqrt(f)")
    ax.axvspan(0.40, 0.66, color="g", alpha=0.12, label="observed occupancy 40-66%")
    ax.set_xlabel("f = N / N_shell")
    ax.set_ylabel("edge length (Gag-empty bonds)")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, None)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.grid(alpha=0.25, lw=0.6)
    ax.legend(fontsize=8, frameon=False, loc="lower center")
    ax.set_title("Edge length during growth (curves scaled to the data at f = 0.5)", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def growth_law(rows, path, n_show=8, smooth=15):
    """dN/dt against N -- the sharpest discriminator between the two growth mechanisms.

      bare adsorption anywhere on free membrane  ->  dN/dt proportional to (N_inf - N),
                                                     a straight line falling to zero: this is
                                                     exactly N(t) = N_inf(1 - e^-kt);
      attachment at the island rim               ->  dN/dt proportional to sqrt(N) while the
                                                     island is small and to sqrt(N_inf - N)
                                                     once it nearly fills the patch: an arch.
    """
    rows = _near_target_first(rows)[:n_show]
    if not rows:
        return
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.2))
    for r in rows:
        t = np.array(r["sweeps"]) * r["t_sweep_s"]
        n = _n(r).astype(float)
        if len(n) < 3 * smooth:
            continue
        k = np.ones(smooth) / smooth                       # moving average before differencing
        ns = np.convolve(n, k, mode="valid")
        ts = np.convolve(t, k, mode="valid")
        dn = np.gradient(ns, ts)
        sp = r["spec"]
        lab = f"V {sp['V_GG']:g} D {sp['Delta']:g} E_a {bs.Ea_from_p_flip(sp['p_flip']):.1f}"
        ax.plot(ns, dn, lw=1.2, label=lab)
        cap = r["params"]["n_rows"] * r["params"]["n_cols"]     # the patch really available
        peak = np.nanmax(dn)
        if peak > 0:
            ax2.plot(ns / cap, dn / peak, lw=1.2, label=lab)
    ax.axvline(bs.N_SHELL, color="k", ls="--", lw=1)
    ax.set_xlabel("N, Gag on the membrane")
    ax.set_ylabel("dN/dt  (molecules/s)")
    ax.set_title("raw; dashed line = one complete shell", fontsize=10)
    ax.legend(fontsize=7)
    x = np.linspace(0, 1, 300)
    ax2.plot(x, 1 - x, "k--", lw=1.8, label="(N_inf - N): the truncated exponential")
    ax2.plot(x, 2 * np.sqrt(np.clip(x * (1 - x), 0, 1)), "k:", lw=1.8,
             label="sqrt(N (N_inf - N)): fed at the rim")
    ax2.set_xlabel("N / sites in the box")
    ax2.set_ylabel("dN/dt, scaled to its own peak")
    ax2.set_title("normalised, so the two mechanisms have fixed shapes", fontsize=10)
    ax2.legend(fontsize=7)
    fig.suptitle("Growth law.  A straight fall to zero means Luc's truncated exponential; "
                 "an arch means the island is fed at its rim.", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(path, dpi=130)
    plt.close(fig)


def write_fits(rows, path):
    out = []
    for r in rows:
        t = np.array(r["sweeps"]) * r["t_sweep_s"]
        fit = fit_accumulation(t, _n(r))
        sp = r["spec"]
        row = dict(run_id=r["run_id"], V_GG=sp["V_GG"], Delta=sp["Delta"], p_flip=sp["p_flip"],
                   E_a=round(bs.Ea_from_p_flip(sp["p_flip"]), 3),
                   n_rows=sp["n_rows"], n_cols=sp["n_cols"], n_seed=sp["n_seed"],
                   seconds_physical=r["seconds_physical"], final_n_G=r["final_n_G"],
                   final_largest=r["final_largest"], final_islands=r["final_islands"],
                   rate_per_s=r["rate_per_s"], rate_late_per_s=r["rate_late_per_s"],
                   stop_reason=r["stop_reason"])
        row.update({k: "" for k in ("fit_N0", "fit_Ninf", "fit_k", "fit_t90_s", "fit_rms")})
        if fit:
            row.update(fit_N0=fit["N0"], fit_Ninf=fit["Ninf"], fit_k=fit["k"],
                       fit_t90_s=fit["t90"], fit_rms=fit["rms"])
        out.append(row)
    if out:
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(out[0]))
            w.writeheader()
            w.writerows(out)
    return out


def pick_points(rows, path, seconds=500.0, n_rows=64, n_cols=56, n_seed=400, window=3.0,
                per_V=1, extra_V=(), replicas=1, engine="kmc"):
    """Write a JSON spec list for the long virion-box runs: the points whose measured rate is
    closest to the target, one per |V_GG| so the shape prediction (bare adsorption vs rim
    attachment) is tested right across the range."""
    target = bs.K_ACCUM_S * bs.N_SHELL
    ok = [r for r in rows
          if r["rate_per_s"] and np.isfinite(r["rate_per_s"])
          and target / window < r["rate_per_s"] < target * window]
    chosen = []
    for V in sorted({r["spec"]["V_GG"] for r in ok} | set(extra_V)):
        same = [r for r in ok if r["spec"]["V_GG"] == V]
        same.sort(key=lambda r: (r["final_islands"] != 1,
                                 abs(np.log(r["rate_per_s"] / target))))
        for r in same[:per_V]:
            sp = r["spec"]
            for rep_seed in range(1, replicas + 1):
                chosen.append(dict(V_GG=sp["V_GG"], Delta=sp["Delta"], p_flip=sp["p_flip"],
                                   n_rows=n_rows, n_cols=n_cols, n_seed=n_seed,
                                   seconds=seconds, chunk=2000, stop_frac=None, seed=rep_seed,
                                   engine=engine,
                                   measured_rate_per_s=r["rate_per_s"],
                                   measured_islands=r["final_islands"]))
    Path(path).write_text(json.dumps(chosen, indent=1))
    return chosen


# ---------------------------------------------------------------- the shape test (long runs)
K_TARGET = bs.K_ACCUM_S                   # 0.005/s: t_90 = ln(10)/k = 7.7 min (measured 8-9 min)


def replica_shape(r, levels=25, smooth_s=2.0, x_max=0.92):
    """One long run: plateau, truncated-exponential fit, direct t_90, and the growth law."""
    t = np.array(r["sweeps"], float) * r["t_sweep_s"]
    n = _n(r).astype(float)
    ns = uniform_filter1d(n, size=max(1, int(round(smooth_s / (t[1] - t[0])))), mode="nearest")
    N0 = n[0]
    late = t >= 0.8 * t[-1]
    plateau = float(ns[late].mean())
    slope = float(np.polyfit(t[late], n[late], 1)[0])
    plateaued = abs(slope) * 0.2 * t[-1] < 0.02 * max(plateau - N0, 1.0)
    fit = fit_accumulation(t, n)
    Ninf = plateau if (plateaued or fit is None) else fit["Ninf"]
    hit = np.flatnonzero(ns >= N0 + 0.9 * (Ninf - N0))
    t90 = float(t[hit[0]]) if hit.size else float("nan")
    lv = np.linspace(N0 / Ninf + 0.02, x_max, levels) * Ninf
    tc = np.array([t[j[0]] if (j := np.flatnonzero(ns >= L)).size else np.nan for L in lv])
    ok = np.isfinite(tc[:-1]) & np.isfinite(tc[1:]) & (np.diff(tc) > 0)
    x = 0.5 * (lv[:-1] + lv[1:])[ok] / Ninf
    rate = (np.diff(lv)[ok] / np.diff(tc)[ok])
    beta = gamma = float("nan")
    if ok.sum() >= 6:
        X = np.column_stack([np.ones(x.size), np.log(1 - x), np.log(x)])
        (_, beta, gamma), *_ = np.linalg.lstsq(X, np.log(rate), rcond=None)
    return dict(t=t, n=n, ns=ns, N0=N0, Ninf=Ninf, plateau=plateau, plateaued=bool(plateaued),
                fit=fit, t90=t90, x=x, rate=rate, beta=float(beta), gamma=float(gamma))


def _mse(v):
    v = np.asarray([u for u in v if np.isfinite(u)], float)
    if v.size == 0:
        return float("nan"), float("nan")
    return float(v.mean()), float(v.std(ddof=1) / np.sqrt(v.size)) if v.size > 1 else float("nan")


def shape_test(rows, an):
    """Group the long runs by point, analyse every replica, write the figures and the table."""
    groups = {}
    for r in rows:
        sp = r["spec"]
        groups.setdefault((sp["V_GG"], sp["Delta"], sp["p_flip"], sp.get("tau", 0.0)),
                          []).append(r)
    res = {k: [replica_shape(r) for r in sorted(v, key=lambda r: r["spec"]["seed"])]
           for k, v in sorted(groups.items())}

    table = []
    for (V, D, pf, tau), reps in res.items():
        ks = [q["fit"]["k"] for q in reps if q["fit"]]
        rr = [q["fit"]["rms"] / max(q["Ninf"] - q["N0"], 1) for q in reps if q["fit"]]
        row = dict(V_GG=V, Delta=D, p_flip=pf, E_a=round(bs.Ea_from_p_flip(pf), 3), tau=tau,
                   sigma_mN_per_m=tau * bs.KT_J / (bs.AREA_SITE_NM2 * 1e-18) * 1e3,
                   f_inf_pred=(D / (2 * tau) if tau else float("inf")),
                   f_inf_meas=_mse([q["plateau"] / bs.N_SHELL for q in reps])[0],
                   replicas=len(reps),
                   plateaued=sum(q["plateaued"] for q in reps),
                   N_inf=_mse([q["Ninf"] for q in reps])[0])
        row["k"], row["k_se"] = _mse(ks)
        row["t90_fit_s"] = float(np.log(10) / row["k"]) if row["k"] > 0 else float("nan")
        row["t90_direct_s"], row["t90_direct_se"] = _mse([q["t90"] for q in reps])
        row["beta"], row["beta_se"] = _mse([q["beta"] for q in reps])
        row["gamma"], row["gamma_se"] = _mse([q["gamma"] for q in reps])
        row["exp_fit_rms_rel"] = _mse(rr)[0]
        table.append(row)
    with open(an / "long_shape.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)

    Vs = sorted({k[0] for k in res})
    cols = plt.cm.tab10.colors
    # --- N(t) per |V|, against the measured law
    fig, axes = plt.subplots(1, len(Vs), figsize=(3.9 * len(Vs), 3.9), squeeze=False)
    for ax, V in zip(axes[0], Vs):
        pts = [k for k in res if k[0] == V]
        for c, k in enumerate(pts):
            for i, q in enumerate(res[k]):
                ax.plot(q["t"], q["n"], color=cols[c % 10], lw=0.8, alpha=0.8,
                        label=(f"Delta {k[1]:g}, E_a {bs.Ea_from_p_flip(k[2]):.1f}"
                               + (f", tau {k[3]:g}" if k[3] else "")) if i == 0 else None)
        q = res[pts[0]][0]
        tt = np.linspace(0, q["t"][-1], 300)
        ax.plot(tt, trunc_exp(tt, q["N0"], q["Ninf"], K_TARGET), "k--", lw=1.4,
                label="measured law, k = 0.005/s")
        ax.set_title(f"|V_GG| = {V:g}")
        ax.set_xlabel("physical time (s)")
        ax.set_ylabel("Gag in the virion patch")
        ax.legend(fontsize=6.5, loc="lower right")
    fig.suptitle("Accumulation in a virion-sized patch: every replica, against the measured "
                 "truncated exponential (dashed)", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(an / "long_accumulation.png", dpi=130)
    plt.close(fig)

    # --- ln(1 - f) against t, one panel per point: straight = exponential
    keys = list(res)
    nc = min(4, len(keys))
    nr = int(np.ceil(len(keys) / nc))
    fig, axes = plt.subplots(nr, nc, figsize=(3.6 * nc, 3.0 * nr), squeeze=False)
    for ax, k in zip(axes.flat, keys):
        for i, q in enumerate(res[k]):
            f = (q["ns"] - q["N0"]) / (q["Ninf"] - q["N0"])
            m = f < 0.995
            ax.plot(q["t"][m], np.log(1 - np.clip(f[m], 0, None)), color=cols[i], lw=0.9)
            if q["fit"]:
                tt = q["t"][m]
                ax.plot(tt, -q["fit"]["k"] * tt, color=cols[i], ls=":", lw=1)
        tt = np.linspace(0, res[k][0]["t"][-1], 50)
        ax.plot(tt, -K_TARGET * tt, "k--", lw=1.2)
        row = next(r for r in table if (r["V_GG"], r["Delta"], r["p_flip"], r["tau"]) == k)
        ax.set_ylim(-5.5, 0.2)
        ax.set_title(f"V {k[0]:g}  D {k[1]:g}  pf {k[2]:.0e}" + (f"  tau {k[3]:g}" if k[3] else "")
                     + f"\nbeta {row['beta']:.2f}  "
                     f"gamma {row['gamma']:.2f}  t90 {row['t90_direct_s']:.0f} s", fontsize=8)
        ax.set_xlabel("t (s)", fontsize=8)
        ax.set_ylabel("ln(1 - f)", fontsize=8)
    for ax in axes.flat[len(keys):]:
        ax.axis("off")
    fig.suptitle("STRAIGHT LINE = truncated exponential.  Dotted: each replica's exponential fit; "
                 "dashed: the measured k = 0.005/s", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(an / "long_shape.png", dpi=130)
    plt.close(fig)

    # --- summary against |V|
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.9))
    for name, ax, refs in (("k", axes[0], ()), ("beta", axes[1], ((1.0, "exponential"),
                                                                     (0.5, "rim, late"))),
                           ("gamma", axes[2], ((0.0, "exponential"), (0.5, "rim, early")))):
        for i, r in enumerate(table):
            ax.errorbar(r["V_GG"] + 0.08 * (r["Delta"] - 1), r[name], yerr=r[name + "_se"],
                        fmt="o", color=cols[i % 10], ms=5,
                        label=f"V {r['V_GG']:g} D {r['Delta']:g} E_a {r['E_a']:.1f}")
        for y, lab in refs:
            ax.axhline(y, color="k", ls="--", lw=1)
            ax.text(ax.get_xlim()[0], y, " " + lab, va="bottom", fontsize=7)
        ax.set_xlabel("|V_GG|  (kT)")
        ax.set_title(name)
    if any(r["tau"] for r in table):
        for ax in axes:
            ax.legend_ = None
    axes[0].axhspan(np.log(10) / 540, np.log(10) / 480, color="g", alpha=0.25,
                    label="measured t_90 = 8-9 min")
    axes[0].set_yscale("log")
    axes[0].set_ylabel("fitted k (1/s)")
    axes[0].legend(fontsize=5.5, ncol=2)
    fig.tight_layout()
    fig.savefig(an / "long_summary.png", dpi=130)
    plt.close(fig)
    return table


def tension_figures(table, rows, an):
    """PASS T: N(t) per (|V|, Delta) coloured by tau; measured against predicted stop; shape."""
    tab = [r for r in table if r["tau"]]
    if not tab:
        return
    Vs = sorted({r["V_GG"] for r in tab})
    Ds = sorted({r["Delta"] for r in tab})
    taus = {}
    for r in rows:
        sp = r["spec"]
        taus.setdefault((sp["V_GG"], sp["Delta"]), []).append(r)
    cmap = plt.cm.viridis
    fig, axes = plt.subplots(len(Vs), len(Ds), figsize=(4.2 * len(Ds), 3.0 * len(Vs)),
                             squeeze=False)
    for a, V in enumerate(Vs):
        for b, D in enumerate(Ds):
            ax = axes[a, b]
            runs = sorted(taus.get((V, D), []), key=lambda r: r["spec"].get("tau", 0.0))
            for r in runs:
                tau = r["spec"].get("tau", 0.0)
                f_pred = D / (2 * tau) if tau else 9
                t = np.array(r["sweeps"]) * r["t_sweep_s"]
                ax.plot(t, _n(r) / bs.N_SHELL, lw=1.0,
                        color=cmap(min(1.0, (2.0 - min(f_pred, 2.0)) / 1.5)),
                        label=f"tau {tau:.3g}  (stop {f_pred:.2g})")
                if f_pred < 1.2:
                    ax.axhline(f_pred, color=cmap(min(1.0, (2.0 - f_pred) / 1.5)), lw=0.6,
                               ls=":")
            n0 = 400 / bs.N_SHELL
            tt = np.linspace(0, 1200, 300)
            ax.plot(tt, trunc_exp(tt, n0, 3578 / bs.N_SHELL, K_TARGET), "k--", lw=1.2,
                    label="measured law")
            ax.set_title(f"|V_GG| {V:g}, Delta {D:g}", fontsize=9)
            ax.set_ylim(0, 1.02)
            ax.set_xlabel("t (s)", fontsize=8)
            ax.set_ylabel("f = N / N_shell", fontsize=8)
            if a == 0 and b == 0:
                ax.legend(fontsize=6)
    fig.suptitle("Membrane tension only: accumulation for each tension (dotted: the predicted "
                 "stop Delta / 2 tau)", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(an / "tension_accumulation.png", dpi=120)
    plt.close(fig)

    fig, axes = plt.subplots(1, 4, figsize=(17, 4))
    mk = {0.5: "o", 1.0: "s", 2.0: "^"}
    for r in tab:
        c = plt.cm.tab10(Vs.index(r["V_GG"]))
        m = mk.get(r["Delta"], "x")
        x = min(r["f_inf_pred"], 2.0)
        axes[0].plot(x, r["f_inf_meas"], m, color=c, ms=6)
        axes[1].plot(x, r["beta"], m, color=c, ms=6)
        axes[2].plot(x, r["gamma"], m, color=c, ms=6)
        axes[3].plot(x, r["t90_direct_s"], m, color=c, ms=6)
    axes[0].plot([0.4, 1.0], [0.4, 1.0], "k--", lw=1)
    axes[0].axhline(3584 / bs.N_SHELL, color="grey", lw=0.8)
    axes[0].set_ylabel("measured plateau / N_shell")
    axes[1].axhline(1.0, color="k", ls="--", lw=1)
    axes[1].axhline(0.5, color="grey", ls=":", lw=1)
    axes[2].axhline(0.0, color="k", ls="--", lw=1)
    axes[2].axhline(0.5, color="grey", ls=":", lw=1)
    axes[3].axhspan(480, 540, color="g", alpha=0.25)
    axes[3].set_yscale("log")
    for ax, name in zip(axes, ("plateau: measured vs predicted",
                               "beta (exponential = 1, dashed)", "gamma (exponential = 0, dashed)",
                               "t_90 read off (green: measured 8-9 min)")):
        ax.set_xlabel("predicted stop Delta / (2 tau)   (2 = beyond the box)")
        ax.set_title(name, fontsize=9)
    for V in Vs:
        axes[0].plot([], [], "o", color=plt.cm.tab10(Vs.index(V)), label=f"|V_GG| {V:g}")
    for D, m in mk.items():
        axes[0].plot([], [], m, color="k", label=f"Delta {D:g}")
    axes[0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(an / "tension_summary.png", dpi=130)
    plt.close(fig)


# ---------------------------------------------------------------- Gag-Pol (F13, D-B07)
GP_WHERE_COLOUR = {"interior": "#b8520f", "rim": "#f3a35c", "free": "#9e9e9e"}


def _gp_group(sp):
    """Group label of a Gag-Pol run in Luc's labels (V_PE = 0 before D-B07)."""
    vpp, vgp, vpe = sp["V_PP"], sp["V_GP"], sp.get("V_PE", 0.0) or 0.0
    if vpe:
        lab = f"V_PE = V_PP = {vpe:g}" if vpp == vpe else f"V_PE {vpe:g}, V_PP {vpp:g}"
    elif vpp == 0:
        lab = "V_PE 0, V_PP 0"
    elif vpp == vgp:
        lab = "V_PE 0, V_PP = V_GP"
    else:
        lab = f"V_PE 0, V_PP {vpp:g}"
    return lab + ("" if sp.get("arrival") == "concentration" else ", PLAIN rule")


def _occupied_clusters(s, lat):
    """Cluster label of every site (occupied sites joined by occupied-occupied bonds) and the
    label of the largest occupied cluster."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    occ = s != fs.E
    b = lat.bonds
    m = occ[b[:, 0]] & occ[b[:, 1]]
    A = coo_matrix((np.ones(int(m.sum())), (b[m, 0], b[m, 1])), shape=(s.size, s.size))
    _, lab = connected_components(A, directed=False)
    big = int(np.bincount(lab[occ]).argmax()) if occ.any() else -1
    return lab, big


def pol_placement(s, lat, sub):
    """Where the Gag-Pol of one configuration sits.  interior = in the largest island with no
    empty neighbour; rim = in it with >= 1 empty neighbour; free = any other occupied site.
    phi_int / phi_rim = Gag-Pol fraction among interior / rim sites.  pp_ratio = P-P contacts in
    the island over random mixing (> 1 clusters, < 1 avoids itself).  sublattice = |n_A - n_B| /
    n of the island's Gag-Pol on the honeycomb's two sublattices (~1: Gag and Gag-Pol alternate;
    ~1/sqrt(n) for no order)."""
    occ = s != fs.E
    lab, big = _occupied_clusters(s, lat)
    isl = occ & (lab == big)
    n_emp = (s[lat.nbr] == fs.E).sum(axis=1)
    P = s == fs.P
    interior, rim, free = isl & (n_emp == 0), isl & (n_emp > 0), occ & ~isl
    b = lat.bonds
    bi = isl[b[:, 0]] & isl[b[:, 1]]
    n_pp = int((P[b[bi, 0]] & P[b[bi, 1]]).sum())
    phi = float(P[isl].sum() / max(isl.sum(), 1))
    pa, pb = int((P & isl & (sub == 0)).sum()), int((P & isl & (sub == 1)).sum())
    return dict(nP=float(P.sum()), nP_int=float((P & interior).sum()),
                nP_rim=float((P & rim).sum()), nP_free=float((P & free).sum()),
                n_isl=float(isl.sum()), phi_isl=phi,
                phi_int=float((P & interior).sum() / max(interior.sum(), 1)),
                phi_rim=float((P & rim).sum() / max(rim.sum(), 1)),
                pp_ratio=(n_pp / max(int(bi.sum()), 1)) / phi ** 2 if phi > 0 else float("nan"),
                sublattice=abs(pa - pb) / max(pa + pb, 1))


def _lat_sub(p, cache):
    key = (p["n_rows"], p["n_cols"])
    if key not in cache:
        rr, cc = np.divmod(np.arange(key[0] * key[1]), key[1])
        cache[key] = (fs.build_lattice(*key), (rr + cc) % 2)    # bonds join opposite parity
    return cache[key]


def gagpol_table(rows, out_dir):
    """One row per Gag-Pol run: composition, placement (averaged over the snapshots in the last
    20% of the run), growth (plateau, t90, k, beta, gamma), and the DILUTE equilibrium prediction
    for the island interior in Luc's labels: P:G = (1/r) e^{3(|V_GP| - |V_GG|)} (V_PE drops out
    there; V_PP matters once Gag-Pol is not dilute)."""
    cache, table = {}, []
    for r in rows:
        sp, p = r["spec"], r["params"]
        lat, sub = _lat_sub(p, cache)
        with np.load(Path(out_dir) / "runs" / f"{r['run_id']}.npz") as d:
            snaps = d["snapshots"]
        ts = np.array(r["snapshot_sweeps"]) * r["t_sweep_s"]
        pl = [pol_placement(snaps[i], lat, sub) for i in np.flatnonzero(ts >= 0.8 * ts[-1])]
        avg = {k: float(np.nanmean([q[k] for q in pl])) for k in pl[0]}
        t = np.array(r["sweeps"]) * r["t_sweep_s"]
        nocc, nP = np.array(r["n_occ"], float), np.array(r["n_P"], float)
        lt = t >= 0.8 * t[-1]
        sh = replica_shape(r)
        ratio = float(sp["pol_ratio"])
        R3 = np.exp(3 * (abs(sp["V_GP"]) - abs(sp["V_GG"]))) / ratio
        tot = max(avg["nP"], 1e-12)
        table.append(dict(
            run_id=r["run_id"], group=_gp_group(sp), V_GG=sp["V_GG"], V_GP=sp["V_GP"],
            V_PP=sp["V_PP"], V_PE=sp.get("V_PE", 0.0) or 0.0,
            arrival=sp.get("arrival") or "plain", pol_ratio=ratio, tau=sp.get("tau", 0.0),
            E_a=round(bs.Ea_from_p_flip(sp["p_flip"]), 3), n_snaps_late=len(pl),
            f_plateau=sh["plateau"] / bs.N_SHELL, t90_s=sh["t90"],
            k=(sh["fit"]["k"] if sh["fit"] else float("nan")), beta=sh["beta"],
            gamma=sh["gamma"], phi_cytosol=1.0 / (1.0 + ratio),
            phi_late=float(nP[lt].sum() / max(nocc[lt].sum(), 1)),
            phi_int_pred_dilute=float(R3 / (1 + R3)), phi_int=avg["phi_int"],
            phi_rim=avg["phi_rim"], share_int=avg["nP_int"] / tot,
            share_rim=avg["nP_rim"] / tot, share_free=avg["nP_free"] / tot, nP=avg["nP"],
            pp_ratio=avg["pp_ratio"], sublattice=avg["sublattice"],
            wall_min=r.get("wall_s", float("nan")) / 60))
    table.sort(key=lambda q: (q["group"], abs(q["V_GP"])))
    return table


def _gp_colours(vals):
    vals = sorted(set(vals))
    cm = plt.cm.Oranges(np.linspace(0.45, 0.95, max(len(vals), 2)))
    return {v: cm[i] for i, v in enumerate(vals)}


def _draw_pol(ax, lat, s, size=3.0):
    """Like _draw_lattice, but Gag-Pol on top and larger: it is the minority to be seen."""
    xy = _recentre(lat.xy, s != fs.E, lat.box_size)
    for st, sz in ((fs.E, size), (fs.G, size), (fs.P, 3.2 * size)):
        m = s == st
        if m.any():
            ax.scatter(xy[m, 0], xy[m, 1], s=sz, marker="o", linewidths=0,
                       color=SPECIES_COLOUR[st], zorder=3 if st == fs.P else 2)
    ax.set_xlim(0, lat.box_size[0])
    ax.set_ylim(0, lat.box_size[1])
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for spn in ax.spines.values():
        spn.set_color("#bbbbbb")


def gagpol_report(rows, out_dir, an, ref_rows=()):
    """Gag-Pol runs: gagpol_summary.csv, gagpol_traces.png (coverage and Gag-Pol fraction over
    time, one panel per group), gagpol_composition.png (fractions and placement against
    |V_GP|), gagpol_finals.png (every final lattice).  ref_rows: Gag-only runs at the same
    point (grey references)."""
    rows = [r for r in rows if r["spec"].get("pol_ratio")]
    if not rows:
        print("no Gag-Pol runs")
        return []
    table = gagpol_table(rows, out_dir)
    with open(an / "gagpol_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)
    byid = {r["run_id"]: r for r in rows}
    groups = sorted({q["group"] for q in table})
    col = _gp_colours(abs(q["V_GP"]) for q in table)
    refs = [r for r in ref_rows if not r["spec"].get("pol_ratio")          # Gag only, same
            and r["spec"].get("n_seed") == 0 and r["spec"].get("init", "disc") == "disc"
            and abs(r["spec"].get("tau", 0.0) - table[0]["tau"]) < 1e-6]   # start and tension
    ref_f = [replica_shape(r)["plateau"] / bs.N_SHELL for r in refs]

    # 1. traces: coverage and Gag-Pol fraction over time, one column per group
    fig, axes = plt.subplots(2, len(groups), figsize=(max(9.0, 3.6 * len(groups)), 6.6),
                             squeeze=False, sharex=True, sharey="row")
    for j, g in enumerate(groups):
        a1, a2 = axes[0, j], axes[1, j]
        for r in refs:
            t = np.array(r["sweeps"]) * r["t_sweep_s"]
            a1.plot(t, _n(r) / bs.N_SHELL, color="#bdbdbd", lw=0.9,
                    label="Gag only" if r is refs[0] else None)
        for q in [q for q in table if q["group"] == g]:
            r = byid[q["run_id"]]
            t = np.array(r["sweeps"]) * r["t_sweep_s"]
            nocc, nP = np.array(r["n_occ"], float), np.array(r["n_P"], float)
            c = col[abs(q["V_GP"])]
            a1.plot(t, nocc / bs.N_SHELL, color=c, lw=1.1, label=f"|V_GP| {abs(q['V_GP']):g}")
            fr = uniform_filter1d(nP / np.maximum(nocc, 1), 25)      # empty start: 0/1, not NaN
            a2.plot(t, np.where(fr > 0, fr, np.nan), color=c, lw=1.1)
        a2.axhline(table[0]["phi_cytosol"], color="k", ls="--", lw=0.9,
                   label=f"cytosol 1/{1 + table[0]['pol_ratio']:g}")
        a1.set_title(g, fontsize=9)
        a2.set_xlabel("physical time (s)")
        for a in (a1, a2):
            a.grid(alpha=0.25, lw=0.6)
            for s_ in ("top", "right"):
                a.spines[s_].set_visible(False)
        if j == 0:
            a1.set_ylabel("coverage f = (G + P) / N_shell")
            a2.set_ylabel("Gag-Pol fraction n_P / (n_G + n_P)")
            a1.legend(fontsize=7.5, frameon=False, loc="lower right")
            a2.legend(fontsize=7.5, frameon=False, loc="upper right")
    axes[1, 0].set_yscale("log")
    axes[1, 0].set_ylim(1e-4, 1)
    fig.suptitle("Gag-Pol runs: coverage (top) and Gag-Pol fraction of the occupied sites\n"
                 "(bottom, smoothed, log scale); colour = |V_GP|", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(an / "gagpol_traces.png", dpi=130)
    plt.close(fig)

    # 2. composition and placement against |V_GP|
    marks = "osD^v<>p"
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    xs = np.linspace(min(abs(q["V_GP"]) for q in table) - 0.2,
                     max(abs(q["V_GP"]) for q in table) + 0.2, 100)
    R3 = np.exp(3 * (xs - abs(table[0]["V_GG"]))) / table[0]["pol_ratio"]
    ax[0].plot(xs, R3 / (1 + R3), "k-", lw=1, label="interior, dilute equilibrium")
    ax[0].axhline(table[0]["phi_cytosol"], color="k", ls="--", lw=0.9, label="cytosol")
    for i, g in enumerate(groups):
        qs = [q for q in table if q["group"] == g]
        x = np.array([abs(q["V_GP"]) for q in qs]) + 0.04 * (i - len(groups) / 2)
        ax[0].plot(x, [q["phi_int"] for q in qs], marks[i % 8], color="#b8520f", mfc="#b8520f",
                   ms=6, label=f"{g}: interior")
        ax[0].plot(x, [q["phi_rim"] for q in qs], marks[i % 8], color="#b8520f", mfc="white",
                   ms=6, label=f"{g}: rim")
        ax[2].plot(x, [q["f_plateau"] for q in qs], marks[i % 8], color="#555555", ms=6, label=g)
    ax[0].set_yscale("log")
    ax[0].set_xlabel("|V_GP| (kT)")
    ax[0].set_ylabel("Gag-Pol fraction among the sites")
    ax[0].set_title("Composition at the plateau (filled interior, open rim)", fontsize=9.5)
    ax[0].legend(fontsize=6.5, frameon=False)
    lab = [f"{abs(q['V_GP']):g} | {q['group']}" for q in table]
    yy = np.arange(len(table))
    left = np.zeros(len(table))
    for w in ("interior", "rim", "free"):
        v = np.array([q[f"share_{'int' if w == 'interior' else w}"] for q in table])
        ax[1].barh(yy, v, left=left, color=GP_WHERE_COLOUR[w], label=w, height=0.75,
                   edgecolor="white", linewidth=1)
        left += v
    ax[1].set_yticks(yy)
    ax[1].set_yticklabels(lab, fontsize=6.5)
    ax[1].invert_yaxis()
    ax[1].set_xlim(0, 1)
    ax[1].set_xlabel("share of the Gag-Pol on the membrane")
    ax[1].set_title("Where the Gag-Pol sits (rows: |V_GP| | group)", fontsize=9.5)
    ax[1].legend(fontsize=7.5, frameon=False, ncol=3, loc="lower center",
                 bbox_to_anchor=(0.5, 1.06))
    if ref_f:
        ax[2].axhspan(min(ref_f), max(ref_f), color="#bdbdbd", alpha=0.5, lw=0,
                      label="Gag only (range)")
    ax[2].set_xlabel("|V_GP| (kT)")
    ax[2].set_ylabel("plateau coverage f")
    ax[2].set_title("Plateau coverage (Gag + Gag-Pol)", fontsize=9.5)
    ax[2].legend(fontsize=7, frameon=False)
    for a in ax:
        a.grid(alpha=0.25, lw=0.6)
        for s_ in ("top", "right"):
            a.spines[s_].set_visible(False)
    fig.tight_layout()
    fig.savefig(an / "gagpol_composition.png", dpi=130)
    plt.close(fig)

    # 3. every final lattice
    nc = min(5, len(table))
    nr = int(np.ceil(len(table) / nc))
    fig, axes = plt.subplots(nr, nc, figsize=(3.3 * nc, 3.6 * nr), squeeze=False)
    cache = {}
    for a, q in zip(axes.ravel(), table):
        r = byid[q["run_id"]]
        lat, _ = _lat_sub(r["params"], cache)
        with np.load(Path(out_dir) / "runs" / f"{q['run_id']}.npz") as d:
            s = d["snapshots"][-1]
        _draw_pol(a, lat, s)
        a.set_title(f"|V_GP| {abs(q['V_GP']):g} | {q['group']}\nf {q['f_plateau']:.2f}, "
                    f"Gag-Pol {q['phi_late']:.3f} (int {q['phi_int']:.3f}, rim "
                    f"{q['phi_rim']:.3f})", fontsize=7.5)
    for a in axes.ravel()[len(table):]:
        a.axis("off")
    fig.suptitle(f"Final lattices at t = {rows[0]['seconds_physical']:.0f} s.  Blue = Gag, "
                 "orange (enlarged) = Gag-Pol, grey = bare membrane.", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(an / "gagpol_finals.png", dpi=130)
    plt.close(fig)

    print(f"{'|V_GP|':>6} {'group':<26} {'f':>5} {'t90':>5} {'beta':>5} {'gam':>5} "
          f"{'phi':>6} {'int':>6} {'pred':>6} {'rim':>6} {'%int':>5} {'%rim':>5} "
          f"{'%free':>5} {'PP':>5} {'sub':>5} {'min':>5}")
    for q in table:
        print(f"{abs(q['V_GP']):6.1f} {q['group']:<26} {q['f_plateau']:5.3f} {q['t90_s']:5.0f} "
              f"{q['beta']:5.2f} {q['gamma']:5.2f} {q['phi_late']:6.4f} {q['phi_int']:6.4f} "
              f"{q['phi_int_pred_dilute']:6.4f} {q['phi_rim']:6.4f} {100 * q['share_int']:5.1f} "
              f"{100 * q['share_rim']:5.1f} {100 * q['share_free']:5.1f} {q['pp_ratio']:5.2f} "
              f"{q['sublattice']:5.2f} {q['wall_min']:5.0f}")
    if ref_f:
        print(f"Gag-only reference plateau f: {np.mean(ref_f):.3f} (range {min(ref_f):.3f}-"
              f"{max(ref_f):.3f}, {len(ref_f)} runs)")
    return table


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--tag", default="")
    ap.add_argument("--pick", help="write a long-run spec list to this JSON path")
    ap.add_argument("--pick-seconds", type=float, default=500.0)
    ap.add_argument("--pick-per-V", type=int, default=1, help="points per |V_GG|")
    ap.add_argument("--pick-replicas", type=int, default=1, help="seeds per point")
    ap.add_argument("--gagpol", action="store_true",
                    help="Gag-Pol runs only: gagpol_summary.csv and gagpol_*.png")
    ap.add_argument("--ref", help="with --gagpol: a run dir holding Gag-only references")
    ap.add_argument("--shape", action="store_true",
                    help="long runs: the shape test (long_*.png, long_shape.csv)")
    args = ap.parse_args()
    out = Path(args.out_dir)
    an = out / "analysis"
    an.mkdir(parents=True, exist_ok=True)
    rows = load(out)
    print(f"{len(rows)} successful runs in {out}")
    if not rows:
        return
    if args.gagpol:
        gagpol_report(rows, out, an, load(args.ref) if args.ref else [])
        print(f"figures -> {an}")
        return
    rate_map(rows, an / "rate_map.png")
    traces(rows, an / "traces.png")
    growth_law(rows, an / "growth_law.png")
    snapshots(rows, out, an / "snapshots.png")
    fits = write_fits(rows, an / "fits.csv")
    if args.shape:
        table = shape_test(rows, an)
        tension_figures(table, rows, an)
        print(" |V|  Delta  p_flip   E_a    tau  f_pred f_meas reps plat   k (1/s)          t90 fit  "
              "t90 read   beta        gamma       rms/rise")
        for r in table:
            print(f"{r['V_GG']:4.1f} {r['Delta']:5.2f} {r['p_flip']:7.0e} {r['E_a']:5.2f} {r['tau']:6.3f} "
                  f"{min(r['f_inf_pred'], 9):6.2f} {r['f_inf_meas']:6.2f} {r['replicas']:4d} "
                  f"{r['plateaued']:4d}  {r['k']:.5f}+-{r['k_se']:.5f} {r['t90_fit_s']:7.0f} "
                  f"{r['t90_direct_s']:7.0f}   {r['beta']:5.2f}+-{r['beta_se']:.2f} "
                  f"{r['gamma']:5.2f}+-{r['gamma_se']:.2f}  {r['exp_fit_rms_rel']:.3f}")
    target = bs.K_ACCUM_S * bs.N_SHELL
    good = [f for f in fits if f["rate_per_s"] and target / 3 < f["rate_per_s"] < target * 3]
    print(f"target k*N_shell = {target:.1f} molecules/s; {len(good)} runs within 3x of it")
    for f in sorted(good, key=lambda r: abs(np.log(r["rate_per_s"] / target)))[:12]:
        print(f"  V {f['V_GG']:5.1f}  Delta {f['Delta']:4.2f}  p_flip {f['p_flip']:.0e}  "
              f"rate {f['rate_per_s']:8.2f}/s  N_G {f['final_n_G']:5d}  "
              f"islands {f['final_islands']}")
    if args.pick:
        chosen = pick_points(rows, args.pick, seconds=args.pick_seconds,
                             per_V=args.pick_per_V, replicas=args.pick_replicas)
        cost = sum(bs.sweeps_for_seconds(c["seconds"], c["p_flip"]) * c["n_rows"] * c["n_cols"]
                   for c in chosen) * 124e-9 / 3600
        print(f"picked {len(chosen)} long-run points -> {args.pick} "
              f"({cost:.1f} core-h with the Metropolis engine; the kmc engine is 7-33x faster)")
        for c in chosen:
            print(f"  V {c['V_GG']:5.1f}  Delta {c['Delta']:4.2f}  p_flip {c['p_flip']:.0e}  "
                  f"measured {c['measured_rate_per_s']:7.2f}/s  "
                  f"islands {c['measured_islands']}")
    print(f"figures -> {an}")


if __name__ == "__main__":
    main()
