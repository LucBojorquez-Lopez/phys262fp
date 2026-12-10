"""Slide figures for Luc's talk (Budding Agent, Dec 10 2026): slide-sized, 300-400 dpi, one idea each,
the deck's typeface (Lato), Gag blue / Gag-Pol orange as in every other figure of the project.

    python budding_slide_figures.py lattices|problem|freeenergy|scenario|gagpol|all [--draft]

Writes PNGs to output/slides_2026-12-10/figures/.  --draft uses older runs where tonight's
(budding_slides_2026-12-10) are not finished yet; every figure states its parameters on it."""
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                   # noqa: E402

import full_simulator as fs                                       # noqa: E402
import budding_scan as bs                                         # noqa: E402
import budding_analysis as ba                                     # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
FIG = OUT / "slides_2026-12-10" / "figures"
SLIDES = OUT / "budding_slides_2026-12-10"
INK, MUTED, GRID = "#14213D", "#5b6472", "#e3e6ea"
GAG, POL, EMPTY = ba.SPECIES_COLOUR[fs.G], ba.SPECIES_COLOUR[fs.P], ba.SPECIES_COLOUR[fs.E]
K_MEAS, F_MEAS = 0.005, 0.40          # measured law: k = 5e-3 /s, ~40% coverage (Luc's inputs)
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Lato", "DejaVu Sans"], "font.size": 8.5,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK, "axes.titlecolor": INK, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "lines.linewidth": 1.5, "legend.frameon": False, "savefig.dpi": 400, "axes.titlesize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.linewidth": 0.7, "grid.linewidth": 0.5,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.titleweight": "bold", "mathtext.fontset": "dejavusans"})


def _runs(out_dir, **want):
    """Finished runs of out_dir whose spec matches every key in want (None = key absent)."""
    rows = []
    for f in sorted(Path(out_dir, "runs").glob("*.json")):
        r = json.loads(f.read_text())
        if r.get("status") != "ok":
            continue
        sp = r["spec"]
        if all(sp.get(k) == v for k, v in want.items()):
            rows.append(r)
    return sorted(rows, key=lambda r: r["spec"]["seed"])


def _t_f(r):
    t = np.array(r["sweeps"]) * r["t_sweep_s"]
    return t, ba._n(r) / bs.N_SHELL


def _save(fig, name):
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / name, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    print("wrote", FIG / name)


# ------------------------------------------------------------------ catalogue lattices (p. 2, 19)
LATTICES = {   # Luc's page-2 grid (row, col) and page 19, matched to the dashboard by image (Dec 10)
    "3e75b05c99dc": "refine_2026-12-08/canonical", "468f821fd805": "refine_2026-12-08/canonical_long",
    "0dae6f4d3e10": "refine_2026-12-08/canonical_long", "33e9d156cab2": "refine_2026-12-08/canonical_long",
    "7a51d36c35a5": "refine_2026-12-08/canonical_long", "2258689e4830": "refine_2026-12-08/canonical_long",
    "7e967e97222e": "outcomes_2026-12-07/canonical", "e46ed7d9d753": "islands_2026-12-09",
    "0c83bf6c66ee": "islands_2026-12-09", "72d7af3e0ebb": "islands_2026-12-09",
    "231bda3626d7": "islands_2026-12-09"}


def lattices():
    import analyze_overnight as an            # the dashboard's own drawing (true honeycomb cells)
    for rid, d in LATTICES.items():
        res = fs.load(OUT / d / "runs" / f"{rid}.npz")
        n_rows, n_cols = res["params"]["n_rows"], res["params"]["n_cols"]
        w = 2.0
        fig = plt.figure(figsize=(w, w * (1.5 * n_cols) / (n_rows * np.sqrt(3) / 2)))
        ax = fig.add_axes([0, 0, 1, 1])
        an._state_image(ax, res["final_state"], n_rows, n_cols, style="triangles")
        ax.set_aspect("auto")
        ax.set_axis_off()
        FIG.mkdir(parents=True, exist_ok=True)
        fig.savefig(FIG / f"outcome_{rid}.png", dpi=400)
        plt.close(fig)
    print("wrote", len(LATTICES), "lattices")


# ------------------------------------------------------------------ p. 4: the problem
def problem(draft=False):
    """Measured law vs the lattice gas WITHOUT tension (same |V_GG|, Delta, E_a as the final model)."""
    runs = _runs(SLIDES, tau=0.0)
    label = "lattice gas, no tension"
    if not runs:
        if not draft:
            raise SystemExit("no tau = 0 runs yet; use --draft")
        runs = [r for r in _runs(OUT / "budding_virion_2026-12-09")
                if r["spec"]["V_GG"] == 4.0 and r["spec"]["Delta"] == 1.0]
        label = "lattice gas, no tension (DRAFT: older runs)"
    fig, ax = plt.subplots(figsize=(3.25, 2.45))
    tt = np.linspace(0, 20, 400)
    for i, r in enumerate(runs):
        t, f = _t_f(r)
        ax.plot(t / 60, f, color=GAG, lw=1.5, alpha=0.9 if i == 0 else 0.45)
    ax.plot(tt, F_MEAS * (1 - np.exp(-K_MEAS * 60 * tt)), "--", color=INK, lw=1.5)
    t0, f0 = _t_f(runs[0])
    j = int(np.argmax(f0 > 0.6))
    ax.annotate(label, xy=(t0[j] / 60, f0[j]), xytext=(t0[j] / 60 + 2.0, 0.66), color=GAG,
                fontsize=8.5, arrowprops=dict(arrowstyle="-", color=GAG, lw=0.7))
    ax.text(19.6, F_MEAS - 0.05, "measured\n" r"$k = 5\times10^{-3}\,$s$^{-1}$, ~40%", color=INK,
            fontsize=8.5, va="top", ha="right")
    ax.set_xlim(0, 20)
    ax.set_xticks([0, 5, 10, 15, 20])
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("time (min)")
    ax.set_ylabel("coverage  $f = N/N_s$")
    _save(fig, "problem.png")


# ------------------------------------------------------------------ p. 5: free energy per Gag
def rate_ratio(runs, f_bins, f_min=0.04):
    """ln(w+/w-) per coverage bin from the n_occ increments of the traces (F11): mean of a step
    = (w+ - w-) dt, variance = (w+ + w-) dt.  Errors by bootstrap over the increments."""
    rng = np.random.default_rng(0)
    nb = len(f_bins) - 1
    dn_by = [[] for _ in range(nb)]
    for r in runs:
        n = ba._n(r).astype(float)
        f, dn = n[:-1] / bs.N_SHELL, np.diff(n)
        k = np.digitize(f, f_bins) - 1
        for b in range(nb):
            if f_bins[b] >= f_min:
                dn_by[b].extend(dn[k == b])
    out = []
    for b in range(nb):
        d = np.asarray(dn_by[b])
        if d.size < 300:
            continue
        def est(x):
            m, v = x.mean(), x.var()
            return np.log((v + m) / (v - m)) if v > abs(m) else np.nan
        boot = [est(rng.choice(d, d.size)) for _ in range(200)]
        out.append((0.5 * (f_bins[b] + f_bins[b + 1]), est(d), np.nanstd(boot), d.size))
    return np.array(out)


def freeenergy(draft=False):
    sel = dict(tau=1.25, V_GP=None)                       # tonight's Gag-only runs at the 40% point
    runs = _runs(SLIDES, **sel)
    Delta, tau, tag = 1.0, 1.25, ""
    if not runs:
        if not draft:
            raise SystemExit("no Gag-only 40% runs yet; use --draft")
        runs = [r for r in _runs(OUT / "budding_tension_band_2026-12-09")
                if r["spec"]["V_GG"] == 4.0 and r["spec"]["Delta"] == 1.0
                and abs(r["spec"]["tau"] - 0.769231) < 1e-4]
        tau, tag = 0.769231, "  (DRAFT: 65% point)"
    res = rate_ratio(runs, np.linspace(0, 0.8, 41))
    fig, ax = plt.subplots(figsize=(3.45, 2.35))
    ff = np.linspace(0, 0.8, 50)
    ax.axhline(0, color=MUTED, lw=1)
    ax.plot(ff, Delta - 2 * tau * ff, color=INK, lw=1.8, ls="--")
    ax.errorbar(res[:, 0], res[:, 1], yerr=res[:, 2], fmt="o", ms=3.5, color=GAG, ecolor=GAG,
                elinewidth=0.9, capsize=0, zorder=3)
    ax.text(0.5 * Delta / tau * 0.62, Delta - 0.02, r"prediction $\Delta - 2\tau f$ (nothing fitted)",
            color=INK, fontsize=8.5, va="top")
    ax.annotate(r"growth stops at $f_\infty = \Delta/2\tau$", xy=(Delta / (2 * tau), 0),
                xytext=(Delta / (2 * tau) + 0.04, 0.45), fontsize=8.5, color=INK,
                arrowprops=dict(arrowstyle="->", color=INK, lw=1))
    ax.set_xlim(0, min(0.8, 1.25 * Delta / (2 * tau)))
    ax.set_ylim(-0.25, 1.05)
    ax.set_xlabel("coverage  $f$")
    ax.set_ylabel(r"$\ln(w_+/w_-)$  (kT)")
    ax.set_title(f"measured from {len(runs)} runs during growth{tag}", fontsize=8.5,
                 fontweight="normal", color=MUTED, loc="left")
    _save(fig, "free_energy.png")


# ------------------------------------------------------------------ p. 5: tension sets the plateau
def tension():
    """(a) f(t) at |V_GG| 4, Delta 1 for three tensions; (b) measured plateau vs Delta/(2 tau) over
    every tension run of Dec 9 that reached its plateau (passes T and stage 3)."""
    band = _runs(OUT / "budding_tension_band_2026-12-09")
    passT = _runs(OUT / "budding_tension_2026-12-09")
    fig, (a, b) = plt.subplots(1, 2, figsize=(3.75, 2.0), gridspec_kw=dict(width_ratios=[1.55, 1],
                                                                             wspace=0.42))
    sel = [r for r in band if r["spec"]["V_GG"] == 4.0 and r["spec"]["Delta"] == 1.0
           and r["spec"]["seed"] == 1]
    shades = {0: "#9db8e8", 1: "#5f8fdc", 2: GAG}
    for i, r in enumerate(sorted(sel, key=lambda r: -r["spec"]["tau"])):
        t, f = _t_f(r)
        tau = r["spec"]["tau"]
        a.plot(t / 60, f, color=shades[i], lw=1.4)
        a.axhline(1.0 / (2 * tau), color=shades[i], lw=0.8, ls=":")
        a.text(19.7, 1.0 / (2 * tau) + 0.015, f"$\\tau$ = {tau:.2f}", color=INK, fontsize=7.5,
               va="bottom", ha="right")
    a.set_xlim(0, 20)
    a.set_xticks([0, 5, 10, 15, 20])
    a.set_ylim(0, 0.78)
    a.set_xlabel("time (min)")
    a.set_ylabel("coverage  $f$")
    a.set_title("stronger tension, smaller bud", loc="left", fontsize=8.5)
    xs, ys = [], []
    for r in band + passT:
        sp = r["spec"]
        if not sp.get("tau"):
            continue
        pred = sp["Delta"] / (2 * sp["tau"])
        t, f = _t_f(r)
        late = t > 0.7 * t[-1]
        if pred > 0.8 or np.ptp(np.polyval(np.polyfit(t[late], f[late], 1), t[late])) > 0.03:
            continue                                   # box-limited, or not on its plateau yet
        xs.append(pred)
        ys.append(f[late].mean())
    b.plot([0.35, 0.85], [0.35, 0.85], color=MUTED, lw=0.9, ls="--")
    b.plot(xs, ys, "o", ms=3.2, color=GAG, alpha=0.75)
    b.set_xlim(0.35, 0.85)
    b.set_ylim(0.35, 0.85)
    b.set_xticks([0.4, 0.6, 0.8])
    b.set_yticks([0.4, 0.6, 0.8])
    b.set_aspect("equal")
    b.set_xlabel(r"predicted  $\Delta/2\tau$")
    b.set_ylabel("measured plateau")
    b.set_title(f"{len(xs)} runs", loc="left", fontsize=8.5)
    _save(fig, "tension.png")


# ------------------------------------------------------------------ frames of one bud
def _frame(ax, lat, s, landscape=True, big_pol=3.2):
    """One configuration, recentred on the bud, Gag-Pol enlarged; landscape = x and y swapped."""
    xy = ba._recentre(lat.xy, s != fs.E, lat.box_size)
    bx, by = lat.box_size
    if landscape:
        xy, bx, by = xy[:, ::-1], by, bx
    fig_w_pt = ax.get_position().width * ax.figure.get_figwidth() * 72
    size = 0.9 * (fig_w_pt / bx * 1.0) ** 2          # marker area ~ one site spacing squared
    for st, sz, z in ((fs.E, size, 1), (fs.G, size, 2), (fs.P, big_pol * size, 3)):
        m = s == st
        if m.any():
            ax.scatter(xy[m, 0], xy[m, 1], s=sz, marker="o", linewidths=0, color=ba.SPECIES_COLOUR[st],
                       zorder=z)
    ax.set_xlim(0, bx)
    ax.set_ylim(0, by)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_color("#c9ced6")
        sp.set_linewidth(0.5)


def _snaps(out_dir, r):
    with np.load(Path(out_dir) / "runs" / f"{r['run_id']}.npz") as d:
        return d["snapshots"], np.array(r["snapshot_sweeps"]) * r["t_sweep_s"]


def _lat(r):
    p = r["params"]
    return fs.build_lattice(p["n_rows"], p["n_cols"], p.get("lattice", "honeycomb"))


def _numbers(r):
    q = ba.replica_shape(r)
    t, f = _t_f(r)
    late = t > 0.7 * t[-1]
    nP, nocc = np.array(r["n_P"], float), np.array(r["n_occ"], float)
    return dict(plateau=float(f[late].mean()), t90=q.get("t90"),
                k=(q["fit"]["k"] if q.get("fit") else float("nan")),
                pol_share=float((nP[late] / np.maximum(nocc[late], 1)).mean()))


HEADLINE = dict(tau=1.25, V_GP=-4.0, V_PE=2.0, init="disc", n_seed=0)


# ------------------------------------------------------------------ p. 7: the scenario that works
def scenario(draft=False):
    runs = _runs(SLIDES, **HEADLINE)
    if not runs:
        raise SystemExit("no headline runs yet")
    fig, ax = plt.subplots(figsize=(3.3, 2.0))
    tt = np.linspace(0, 20, 400)
    for i, r in enumerate(runs):
        t, f = _t_f(r)
        ax.plot(t / 60, f, color=GAG if i == 0 else "#9db8e8", lw=1.5 if i == 0 else 1.1,
                zorder=3 if i == 0 else 2)
    ax.plot(tt, F_MEAS * (1 - np.exp(-K_MEAS * 60 * tt)), "--", color=INK, lw=1.4, zorder=4)
    ax.text(19.6, 0.08, f"{len(runs)} run{'s' if len(runs) > 1 else ''} (blue)\nmeasured law (dashed)", ha="right", va="bottom",
            fontsize=8, color=INK)
    ax.set_xlim(0, 20)
    ax.set_xticks([0, 5, 10, 15, 20])
    ax.set_ylim(0, 0.5)
    ax.set_xlabel("time (min)")
    ax.set_ylabel("coverage  $f = N/N_s$")
    _save(fig, "scenario_curve.png")
    # six frames of the first replica, landscape, 3 x 2
    r = runs[0]
    snaps, ts = _snaps(SLIDES, r)
    lat = _lat(r)
    want = (20, 60, 120, 240, 480, 1200)
    fig, axes = plt.subplots(2, 3, figsize=(3.6, 1.95), gridspec_kw=dict(wspace=0.06, hspace=0.32))
    for ax, tw in zip(axes.flat, want):
        i = int(np.argmin(np.abs(ts - tw)))
        s_ = snaps[i]
        _frame(ax, lat, s_)
        n = int((s_ != fs.E).sum())
        lab = f"{ts[i]:.0f} s" if ts[i] < 90 else f"{ts[i] / 60:.0f} min"
        ax.set_title(f"{lab}   f = {n / bs.N_SHELL:.2f}", fontsize=7.5, fontweight="normal", pad=2)
    _save(fig, "scenario_frames.png")
    for r in runs:
        print("headline seed", r["spec"]["seed"], {k: round(v, 4) if v == v else v
                                                  for k, v in _numbers(r).items()})


# ------------------------------------------------------------------ p. 9: Gag-Pol outcomes
def gagpol(draft=False):
    grid = {}
    for vpe in (0.0, 2.0, 4.0):
        for vgp in (-3.0, -4.0, -5.0):
            rr = _runs(SLIDES, tau=1.25, V_GP=vgp, V_PE=vpe, init="disc", n_seed=0, seed=1)
            if rr:
                grid[(vpe, vgp)] = rr[0]
    ref = _runs(SLIDES, tau=1.25, V_GP=None, init="disc", n_seed=0)
    if not grid:
        raise SystemExit("no scan runs yet")
    fig, ax = plt.subplots(figsize=(2.55, 1.75))
    for r in ref:
        t, f = _t_f(r)
        ax.plot(t / 60, f, color="#9aa3ae", lw=2.6, alpha=0.6, zorder=1)
    for (vpe, vgp), r in grid.items():
        t, f = _t_f(r)
        ax.plot(t / 60, f, color=GAG, lw=0.8, alpha=0.8, zorder=2)
    ax.text(19.5, 0.06, f"{len(grid)} Gag-Pol variants (blue)\nGag only (grey)", ha="right",
            va="bottom", fontsize=7.5)
    ax.set_xlim(0, 20)
    ax.set_xticks([0, 5, 10, 15, 20])
    ax.set_ylim(0, 0.5)
    ax.set_xlabel("time (min)")
    ax.set_ylabel("coverage  $f$")
    _save(fig, "gagpol_curves.png")
    fig, axes = plt.subplots(3, 3, figsize=(3.75, 2.45), gridspec_kw=dict(wspace=0.05, hspace=0.36))
    for i, vpe in enumerate((0.0, 2.0, 4.0)):
        for j, vgp in enumerate((-3.0, -4.0, -5.0)):
            ax = axes[i, j]
            r = grid.get((vpe, vgp))
            if r is None:
                ax.set_axis_off()
                ax.text(0.5, 0.5, "running", ha="center", va="center", transform=ax.transAxes,
                        fontsize=7, color=MUTED)
                continue
            snaps, ts = _snaps(SLIDES, r)
            _frame(ax, _lat(r), snaps[-1], big_pol=3.6)
            sh = _numbers(r)["pol_share"]
            ax.set_title(f"Gag-Pol {100 * sh:.1f}%", fontsize=7, fontweight="normal", pad=1.5)
            if j == 0:
                ax.set_ylabel(f"$V_{{PE}} = V_{{PP}}$ = {vpe:g}", fontsize=6.8, labelpad=2)
            if i == 2:
                ax.set_xlabel(f"$|V_{{GP}}|$ = {abs(vgp):g}", fontsize=7.5, labelpad=2)
    _save(fig, "gagpol_grid.png")
    for (vpe, vgp), r in sorted(grid.items()):
        print(f"V_PE {vpe:g} |V_GP| {abs(vgp):g}:", {k: round(v, 4) if v == v else v
                                                     for k, v in _numbers(r).items()})
    for r in ref:
        print("Gag-only seed", r["spec"]["seed"], {k: round(v, 4) if v == v else v
                                                   for k, v in _numbers(r).items()})


# ------------------------------------------------------------------ backup: the start does not matter
EXTRA = OUT / "budding_slides_extra_2026-12-10"
START_COLOUR = {"empty": GAG, "scattered": "#1b9e77", "quench": "#7b4fb5"}   # validated (dataviz)


def starts(draft=False):
    groups = {"empty": _runs(SLIDES, **HEADLINE),
              "scattered": _runs(EXTRA, tau=1.25, V_GP=-4.0, V_PE=2.0, init="random", n_seed=400),
              "quench": _runs(EXTRA, tau=1.25, V_GP=-4.0, V_PE=2.0, init="random", n_seed=1792)}
    if not all(groups.values()):
        raise SystemExit("extra runs not finished: " + str({k: len(v) for k, v in groups.items()}))
    label = {"empty": "empty membrane", "scattered": "400 Gag scattered", "quench": "50% random quench"}
    fig, ax = plt.subplots(figsize=(3.3, 2.0))
    tt = np.linspace(0, 20, 400)
    ax.plot(tt, F_MEAS * (1 - np.exp(-K_MEAS * 60 * tt)), "--", color=INK, lw=1.3, zorder=4)
    ypos = {"empty": 0.07, "scattered": 0.16, "quench": 0.62}
    for g, rr in groups.items():
        for r in rr:
            t, f = _t_f(r)
            ax.plot(t / 60, f, color=START_COLOUR[g], lw=1.1, alpha=0.85)
        ax.text(19.6, ypos[g], f"{label[g]} ({len(rr)})", color=START_COLOUR[g], fontsize=7.5,
                ha="right", va="center", fontweight="bold")
    ax.set_xlim(0, 20)
    ax.set_xticks([0, 5, 10, 15, 20])
    ax.set_ylim(0, 0.7)
    ax.set_xlabel("time (min)")
    ax.set_ylabel("coverage  $f$")
    _save(fig, "starts_curve.png")
    fig, axes = plt.subplots(1, 3, figsize=(3.6, 1.2), gridspec_kw=dict(wspace=0.06))
    for ax, (g, rr) in zip(axes, groups.items()):
        r = rr[0]
        d = SLIDES if g == "empty" else EXTRA
        snaps, ts = _snaps(d, r)
        _frame(ax, _lat(r), snaps[-1])
        short = {"empty": "empty start", "scattered": "400 scattered", "quench": "50% quench"}[g]
        ax.set_title(f"{short}\nf = {_numbers(r)['plateau']:.2f} at 20 min", fontsize=6.8,
                     fontweight="normal", pad=2, color=START_COLOUR[g])
    _save(fig, "starts_frames.png")
    for g, rr in groups.items():
        for r in rr:
            print(g, r["spec"]["seed"], {k: round(v, 4) if v == v else v for k, v in _numbers(r).items()})


# ------------------------------------------------------------------ cover: tonight's bud, portrait
def cover(draft=False):
    r = _runs(SLIDES, **HEADLINE)[0]
    snaps, ts = _snaps(SLIDES, r)
    lat = _lat(r)
    bx, by = lat.box_size
    fig = plt.figure(figsize=(2.2, 2.2 * by / bx))
    ax = fig.add_axes([0, 0, 1, 1])
    i = int(np.argmin(np.abs(ts - 480)))           # 8 min: still a compact, round bud
    _frame(ax, lat, snaps[i], landscape=False, big_pol=3.0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / "cover_bud.png", dpi=400)
    plt.close(fig)
    print("wrote", FIG / "cover_bud.png")


# ------------------------------------------------------------------ Luc, Dec 10: what if Gag-Pol clumps?
PPCLUMP = OUT / "budding_ppclump_2026-12-10"
VPP_CLUMP = (-5.0, -6.0, -8.0, -12.0)
CLUMP_RAMP = ("#f0a04b", "#e8761b", "#b85510", "#7a3608")     # Gag-Pol orange, light -> dark (sequential)


def _pol_clusters(s, lat):
    """Sizes of the Gag-Pol clusters (Gag-Pol sites joined by Gag-Pol--Gag-Pol bonds) and site labels."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    P = s == fs.P
    b = lat.bonds
    m = P[b[:, 0]] & P[b[:, 1]]
    A = coo_matrix((np.ones(int(m.sum())), (b[m, 0], b[m, 1])), shape=(s.size, s.size))
    _, lab = connected_components(A, directed=False)
    sizes = np.bincount(lab[P]) if P.any() else np.zeros(0, int)
    return sizes[sizes > 0], lab


def _smooth_f(r, window_s=10.0):
    from scipy.ndimage import uniform_filter1d
    t, f = _t_f(r)
    return t, uniform_filter1d(f, size=max(1, int(round(window_s / (t[1] - t[0])))), mode="nearest")


def _clump_numbers(out_dir, r):
    """Slide 7's numbers, speed at fixed times and levels, and Gag-Pol clustering at the end."""
    q = _numbers(r)
    t, f = _smooth_f(r)
    q.update({f"f_{m}min": float(np.interp(60 * m, t, f)) for m in (2, 5, 10, 20)})
    for L in (0.2, 0.3):
        hit = np.flatnonzero(f >= L)
        q[f"t_f{L:.1f}_s"] = float(t[hit[0]]) if hit.size else float("nan")
    snaps, ts = _snaps(out_dir, r)
    lat, sub = ba._lat_sub(r["params"], {})
    pl = [ba.pol_placement(snaps[i], lat, sub) for i in np.flatnonzero(ts >= 0.8 * ts[-1])]
    q["pp_ratio"] = float(np.nanmean([x["pp_ratio"] for x in pl]))
    q["pol_interior"] = float(np.mean([x["nP_int"] / max(x["nP"], 1) for x in pl]))
    sizes, _ = _pol_clusters(snaps[-1], lat)
    q["nP_end"] = int(sizes.sum())
    q["pol_largest"] = int(sizes.max()) if sizes.size else 0
    q["pol_with_pol_nbr"] = float(sizes[sizes >= 2].sum() / max(sizes.sum(), 1))
    return q


def _zoom(ax, lat, s, centre_mask, zoom=3.0):
    """Landscape view like _frame, cropped zoom-fold around centre_mask; true-size Gag-Pol."""
    xy = ba._recentre(lat.xy, centre_mask, lat.box_size)[:, ::-1]
    bx, by = lat.box_size[::-1]
    w, h = bx / zoom, by / zoom
    fig_w_pt = ax.get_position().width * ax.figure.get_figwidth() * 72
    size = 0.9 * (fig_w_pt / w) ** 2
    for st, z in ((fs.E, 1), (fs.G, 2), (fs.P, 3)):
        m = s == st
        if m.any():
            ax.scatter(xy[m, 0], xy[m, 1], s=size, marker="o", linewidths=0,
                       color=ba.SPECIES_COLOUR[st], zorder=z)
    ax.set_xlim(bx / 2 - w / 2, bx / 2 + w / 2)
    ax.set_ylim(by / 2 - h / 2, by / 2 + h / 2)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_color("#c9ced6")
        sp.set_linewidth(0.5)


def ppclump(draft=False):
    """Slide 7's scenario with Gag-Pol that clumps: only V_PP changes (Luc's label; slide 7 = +2)."""
    groups, dirs = {2.0: _runs(SLIDES, **HEADLINE)}, {2.0: SLIDES}
    for v in VPP_CLUMP:
        groups[v], dirs[v] = _runs(PPCLUMP, V_PP=v), PPCLUMP
    have = {v: rr for v, rr in groups.items() if rr}
    colour = {2.0: GAG, **dict(zip(VPP_CLUMP, CLUMP_RAMP))}
    lab = {v: ("+2 (slide 7)" if v == 2.0 else f"−{abs(v):g}") for v in groups}
    nums = {v: [_clump_numbers(dirs[v], r) for r in rr] for v, rr in have.items()}
    # --- coverage, mean of the seeds per V_PP
    fig, ax = plt.subplots(figsize=(3.3, 2.0))
    tt = np.linspace(0, 20, 400)
    ax.plot(tt, F_MEAS * (1 - np.exp(-K_MEAS * 60 * tt)), "--", color=INK, lw=1.3, zorder=6,
            label="measured law")
    tg = np.linspace(0, 1200, 1201)
    top = 0.5
    for v, rr in have.items():
        F = np.array([np.interp(tg, *_smooth_f(r, 4.0)) for r in rr])
        top = max(top, float(F.max()) + 0.05)
        ax.plot(tg / 60, F.mean(0), color=colour[v], lw=1.6 if v == 2.0 else 1.25,
                zorder=3 if v == 2.0 else 4, label=f"{lab[v]}  ({len(rr)})")
    h, l = ax.get_legend_handles_labels()
    h, l = h[1:] + h[:1], l[1:] + l[:1]                       # measured law last
    ax.legend(h, l, title="$V_{PP}$ (kT)  (runs)", loc="lower right", fontsize=6.6, title_fontsize=6.8,
              handlelength=1.4, labelspacing=0.25, borderaxespad=0.2)
    ax.set_xlim(0, 20)
    ax.set_xticks([0, 5, 10, 15, 20])
    ax.set_ylim(0, top)
    ax.set_xlabel("time (min)")
    ax.set_ylabel("coverage  $f = N/N_s$")
    _save(fig, "ppclump_curve.png")
    # --- final configurations (seed 1), plus a zoom on the strongest clumping
    fig, axes = plt.subplots(2, 3, figsize=(3.6, 2.15), gridspec_kw=dict(wspace=0.06, hspace=0.5))
    order = [2.0, *VPP_CLUMP]
    for ax, v in zip(axes.flat, order):
        rr = groups[v]
        if not rr:
            ax.set_axis_off()
            ax.text(0.5, 0.5, "running", ha="center", va="center", transform=ax.transAxes,
                    fontsize=7, color=MUTED)
            continue
        snaps, ts = _snaps(dirs[v], rr[0])
        _frame(ax, _lat(rr[0]), snaps[-1], big_pol=3.0)
        q = nums[v][0]
        ax.set_title(f"$V_{{PP}}$ = {lab[v].split()[0]}", fontsize=7.2, fontweight="normal", pad=2)
        ax.set_xlabel(f"f {q['plateau']:.2f} · Gag-Pol {100 * q['pol_share']:.1f}%", fontsize=6.4,
                      labelpad=1.5, color=MUTED)
    ax = axes.flat[5]
    vz = next((v for v in VPP_CLUMP[::-1] if groups[v]), None)
    if vz is None:
        ax.set_axis_off()
    else:
        r = groups[vz][0]
        snaps, _ = _snaps(dirs[vz], r)
        lat = _lat(r)
        sizes, plab = _pol_clusters(snaps[-1], lat)
        P = snaps[-1] == fs.P
        if sizes.size:
            big = np.bincount(plab[P]).argmax()
            mask = P & (plab == big)
        else:
            mask = snaps[-1] != fs.E
        _zoom(ax, lat, snaps[-1], mask)
        ax.set_title(f"{lab[vz]}, zoomed ×3", fontsize=7.2, fontweight="normal", pad=2)
        ax.set_xlabel(f"largest cluster {nums[vz][0]['pol_largest']}", fontsize=6.4,
                      labelpad=1.5, color=MUTED)
    _save(fig, "ppclump_frames.png")
    # --- numbers
    keys = ("plateau", "t90", "k", "pol_share", "f_2min", "f_5min", "f_10min", "f_20min", "t_f0.2_s",
            "t_f0.3_s", "pp_ratio", "pol_interior", "nP_end", "pol_largest", "pol_with_pol_nbr")
    an = PPCLUMP / "analysis"
    an.mkdir(parents=True, exist_ok=True)
    with open(an / "ppclump_numbers.csv", "w") as fh:
        fh.write("V_PP,seed," + ",".join(keys) + "\n")
        for v, rr in have.items():
            for r, q in zip(rr, nums[v]):
                fh.write(f"{v:g},{r['spec']['seed']}," + ",".join(f"{q[k]:.6g}" for k in keys) + "\n")
    print("wrote", an / "ppclump_numbers.csv")
    for v in have:
        Q = nums[v]
        def ms(k, scale=1.0, fmt="{:.3f}"):
            a = np.array([q[k] for q in Q], float) * scale
            return (fmt + " [" + fmt + "-" + fmt + "]").format(np.nanmean(a), np.nanmin(a), np.nanmax(a))
        print(f"V_PP {lab[v]:>13} n={len(Q)}: plateau {ms('plateau')}  t90 {ms('t90', fmt='{:.0f}')} s  "
              f"k {ms('k', 1e3, '{:.2f}')}e-3  f5 {ms('f_5min')}  f10 {ms('f_10min')}  "
              f"t(0.2) {ms('t_f0.2_s', fmt='{:.0f}')} s  Gag-Pol {ms('pol_share', 100, '{:.1f}')}%  "
              f"PP/random {ms('pp_ratio', fmt='{:.2f}')}  largest {ms('pol_largest', fmt='{:.0f}')}  "
              f"with-P-nbr {ms('pol_with_pol_nbr', 100, '{:.0f}')}%  interior {ms('pol_interior', 100, '{:.0f}')}%")


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    draft = "--draft" in sys.argv
    for name in (["lattices", "problem", "freeenergy", "tension"] if what == "all" else [what]):
        fn = globals()[name]
        fn() if name in ("lattices", "tension") else fn(draft)
