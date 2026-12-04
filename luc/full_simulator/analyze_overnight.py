"""
Analysis of the overnight sweep (overnight.py).

    python analyze_overnight.py OUT_DIR [--stage canonical|grand_canonical|all] [--no-figures]

Reads the per-run files directly, so it also works while the sweep is still running.
Observables (observables.py) are cached in OUT_DIR/analysis/observables_<stage>.csv; a re-run
only processes new runs. Writes tables and figures to OUT_DIR/analysis/.

Order criteria (per run, averaged over the measurement snapshots; threshold THRESHOLD = 0.5):
  segregation   normalized agreement A* >= 0.5   (Luc's score, corrected for composition)
  seg_species   max over species (x_X >= 0.05) of the per-species normalized agreement
                A*_X >= 0.5: some species segregates. A* is the weighted mean of the A*_X, so
                it misses separation into phases that are themselves mixtures (dense G+P vs
                empty); this catches it.
  alternation   max over species (x_X >= 0.05) of the box-local sublattice order, as excess
                over a shuffled baseline: (stag_box - rand) / (min(1, 2 x_X) - rand) >= 0.5.
                Box-local because frozen low-T states form antiphase domains, which cancel in
                the global sublattice order (kept as alternation_global for reference); A*
                alone misses alternation when many sites are empty.
Onset temperature: the highest T at which a criterion holds, interpolated linearly to the
point where the measure crosses 0.5 between neighbouring grid temperatures.
"""
import argparse
import glob
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from scipy.optimize import brentq

import full_simulator as fs
import observables as ob
import plotting as pl

TC_PER_EPS = 1 / (2 * np.log(2 + np.sqrt(3)))       # honeycomb binary edge at 50:50: 0.3797
K_C = 0.5 * np.log(2 + np.sqrt(3))                   # critical Ising coupling J/T_c = 0.6585
U_C = 4 / (3 * np.sqrt(3))                           # exact nn correlation at T_c = 0.7698
# Order threshold for both criteria (--threshold overrides it). With 0.5, the A* criterion
# marks strong short-range order: on the binary edges it holds up to 1.33 T_c (exact, see
# honeycomb_nn_corr). THRESHOLD = U_C would make the A* onset coincide with T_c there.
THRESHOLD = 0.5
DIVERGING = LinearSegmentedColormap.from_list("agreement", ["#1757ac", "#e6e6e6", "#c22b2b"])
SEQUENTIAL = LinearSegmentedColormap.from_list("onset", ["#d9d9d9", "#191919"])
TOL = 1e-9
# Couplings drawn as snapshot mosaics by default: (V_GP, V_PP). Chosen to span the behaviours:
# strong G/P alternation, identical G and P, G-P segregation, repulsive P-P, repulsive G-P.
MOSAIC_COUPLINGS = [(-1.5, -1.0), (-1.0, -1.0), (0.0, -1.0), (-0.5, 1.0), (1.0, 0.0)]


# =============================================================================
# Collecting observables
# =============================================================================

def collect(stage_dir, cache_csv, verbose=True):
    """Parameters + summary numbers + observables for every finished run (status ok)."""
    meta = {}
    for f in glob.glob(str(Path(stage_dir) / "runs" / "*.json")):
        try:
            d = json.loads(Path(f).read_text())
        except (json.JSONDecodeError, OSError):
            continue                                   # still being written
        if d.get("status") == "ok" and Path(f[:-5] + ".npz").exists():
            meta[d["run_id"]] = d
    if not meta:
        return pd.DataFrame()
    cached = pd.read_csv(cache_csv) if Path(cache_csv).exists() else pd.DataFrame({"run_id": []})
    done = set(cached["run_id"])
    new = [rid for rid in meta if rid not in done]
    rows, observer, t0 = [], None, time.time()
    for k, rid in enumerate(new):
        res = fs.load(Path(stage_dir) / "runs" / f"{rid}.npz")
        p = res["params"]
        if observer is None or (observer.lat.n_rows, observer.lat.n_cols) != (p["n_rows"], p["n_cols"]):
            observer = ob.Observer(fs.build_lattice(p["n_rows"], p["n_cols"]))
        rows.append({"run_id": rid, **ob.run_observables(res, observer)})
        if verbose and (k + 1) % 500 == 0:
            print(f"  observables: {k + 1}/{len(new)} new runs ({time.time() - t0:.0f} s)", flush=True)
    table = pd.concat([cached, pd.DataFrame(rows)], ignore_index=True) if rows else cached
    Path(cache_csv).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(cache_csv, index=False)
    if verbose:
        print(f"{Path(stage_dir).name}: {len(meta)} finished runs, {len(rows)} newly analysed "
              f"({time.time() - t0:.0f} s)")
    df = pd.DataFrame(meta.values()).merge(table, on="run_id")
    df["alternation"] = [alternation(r, local=True) for _, r in df.iterrows()]
    df["alternation_global"] = [alternation(r, local=False) for _, r in df.iterrows()]
    df["seg_species"] = [species_segregation(r) for _, r in df.iterrows()]
    return df


MIN_FRACTION = 0.05      # species rarer than this are ignored in alternation / seg_species


def species_segregation(r):
    """Segregation of at least one species: the largest per-species normalized agreement
    A*_X = (A_X/3 - x_X)/(1 - x_X) over species with x_X >= MIN_FRACTION (1: that species has
    only like neighbours; 0: random). A* itself is the weighted mean of the A*_X (weights
    x_X (1 - x_X)), so it misses phase separation when a coexisting phase is itself a mixture,
    e.g. a dense G+P phase next to an empty one, where G-P contacts count as disagreement.
    This measure catches it; on a binary edge at 50:50 it equals A*."""
    vals = [r[f"agreement_norm_{s}"] for s in ob.SPECIES
            if r[f"frac_{s}"] >= MIN_FRACTION and np.isfinite(r[f"agreement_norm_{s}"])]
    return max(vals) if vals else np.nan


def alternation(r, local=True):
    """Sublattice order relative to its maximum possible value min(1, 2x), largest over
    species. local: box-local measure minus its shuffled baseline (robust to antiphase
    domains); otherwise the global measure."""
    vals = []
    for s in ob.SPECIES:
        x = r[f"frac_{s}"]
        if not x >= MIN_FRACTION:
            continue
        top = min(1.0, 2 * x)
        if local:
            m, base = r[f"stag_box_{s}"], r[f"stag_box_rand_{s}"]
            if np.isfinite(m) and np.isfinite(base) and top - base > 0.05:
                vals.append((m - base) / (top - base))
        elif np.isfinite(r[f"stag_{s}"]):
            vals.append(r[f"stag_{s}"] / top)
    return max(vals) if vals else np.nan


# =============================================================================
# Onset temperatures
# =============================================================================

def onset(Ts, values, threshold=None):
    """Highest temperature at which `values` >= threshold (default THRESHOLD), interpolated
    to the crossing. Returns (T_onset, flag): flag 'below' = never ordered on the grid
    (onset < min T), 'above' = ordered even at the highest T (onset > max T), '' otherwise."""
    threshold = THRESHOLD if threshold is None else threshold
    order = np.argsort(Ts)
    Ts, v = np.asarray(Ts, float)[order], np.asarray(values, float)[order]
    ok = np.isfinite(v)
    Ts, v = Ts[ok], v[ok]
    if len(Ts) == 0:
        return np.nan, "no data"
    above = v >= threshold
    if not above.any():
        return Ts[0], "below"
    k = np.nonzero(above)[0].max()
    if k == len(Ts) - 1:
        return Ts[-1], "above"
    t0, t1, v0, v1 = Ts[k], Ts[k + 1], v[k], v[k + 1]
    return t0 + (v0 - threshold) / (v0 - v1) * (t1 - t0), ""


def onset_table(df):
    rows = []
    keys = ["V_GP", "V_PP", "x_G", "x_P"]
    for key, grp in df.groupby(keys):
        Ts = grp["T"].to_numpy()
        t_seg, f_seg = onset(Ts, grp["agreement_norm"])
        t_alt, f_alt = onset(Ts, grp["alternation"])
        t_sp, f_sp = onset(Ts, grp["seg_species"])
        rows.append(dict(zip(keys, key), T_seg=t_seg, flag_seg=f_seg, T_alt=t_alt, flag_alt=f_alt,
                         T_segsp=t_sp, flag_segsp=f_sp, n_T=len(Ts)))
    return pd.DataFrame(rows)


# =============================================================================
# Validation against the exact solution on the binary edges
# =============================================================================

def honeycomb_nn_corr(K, n=400):
    """Exact nearest-neighbour correlation u = <s_i s_j> of the zero-field Ising model on the
    infinite honeycomb lattice at coupling K = J/T >= 0. From the exact free energy per site
        ln Z/N = ln 2 + 1/(16 pi^2) \\int\\int dw1 dw2 ln[(c^3 + 1 - s^2 S) / 2],
        c = cosh 2K, s = sinh 2K, S = cos w1 + cos w2 + cos(w1 + w2),
    u = (2/3) d(ln Z/N)/dK (3/2 bonds per site), by the midpoint rule on an n x n grid.
    Checked against u(K_c) = 4/(3 sqrt 3), the high-T series tanh K + 2 tanh^5 K and the
    low-T series 1 - 4 exp(-6K); converged to 6 digits at n = 400 even at 0.95 K_c."""
    if K <= 0:
        return 0.0
    if K > 20:
        return 1 - 4 * np.exp(-6 * K)                 # low-T series; avoids overflow
    w = (np.arange(n) + 0.5) * 2 * np.pi / n
    S = np.cos(w)[:, None] + np.cos(w)[None, :] + np.cos(w[:, None] + w[None, :])
    c, s = np.cosh(2 * K), np.sinh(2 * K)
    return float(np.mean(2 * s * c * (3 * c - 2 * S) / (c ** 3 + 1 - s ** 2 * S)) / 6)


def exact_edge_A(eps, T):
    """Exact A* on a binary edge at 50:50 (infinite lattice): the edge is a zero-field Ising
    model with J = eps/4 (eps > 0 demixing, eps < 0 alternation), and A* is its
    nearest-neighbour correlation, sign(eps) u(|eps| / 4T)."""
    return float(np.sign(eps) * honeycomb_nn_corr(abs(eps) / (4 * T))) if eps != 0 else 0.0


def binary_edge_cases(df):
    """(edge, label, eps, runs) for the binary edges at 50:50, eps in units of |V_GG|."""
    cases = []
    ge = df[(abs(df.x_G - 0.5) < TOL) & (abs(df.x_P) < TOL)]
    if len(ge):
        cases.append(("G-E", "all couplings", 1.0, ge))
    pe = df[(abs(df.x_G) < TOL) & (abs(df.x_P - 0.5) < TOL)]
    for vpp, grp in pe.groupby("V_PP"):
        cases.append(("P-E", f"V_PP={vpp:g}", -vpp, grp))
    gp = df[(abs(df.x_G - 0.5) < TOL) & (abs(df.x_P - 0.5) < TOL)]
    for (vgp, vpp), grp in gp.groupby(["V_GP", "V_PP"]):
        cases.append(("G-P", f"V_GP={vgp:g}, V_PP={vpp:g}", 1 - vpp + 2 * vgp, grp))
    return cases


def validation(df):
    """Binary edges at 50:50 map exactly onto the zero-field honeycomb Ising model (J = eps/4,
    T_c = 0.3797 |eps|), where A* is the nearest-neighbour correlation, known exactly.
    Returns (runs, summary).
      runs     every run on an edge, with the exact A* and T/T_c (data for the figure).
      summary  one row per case:
               T_cross_exact  where |A*| crosses THRESHOLD on the infinite lattice;
               T_cross_grid   the same, seen through linear interpolation on the run grid;
               T_cross_obs    the observed crossing: compare it with T_cross_grid;
               T_alt_obs      where the alternation measure crosses THRESHOLD (eps < 0);
               max_dev_hot, mean_dev_hot   A* minus exact over runs at T >= 1.2 T_c, where
                              finite-size effects are negligible;
               mean_abs_A     for eps = 0 (ideal mixing; should be ~0)."""
    k_cross = brentq(lambda K: honeycomb_nn_corr(K) - THRESHOLD, 1e-6, 20.0)
    runs, rows = [], []
    for edge, label, eps, grp in binary_edge_cases(df):
        g = grp.copy()
        g["edge"], g["case"], g["eps"] = edge, label, eps
        g["A_exact"] = [exact_edge_A(eps, T) for T in g["T"]]
        T_c = TC_PER_EPS * abs(eps)
        g["T_over_Tc"] = g["T"] / T_c if eps != 0 else np.nan
        runs.append(g)
        by_T = g.groupby("T")[["agreement_norm", "A_exact", "alternation"]].mean()
        Ts = by_T.index.to_numpy()
        row = dict(edge=edge, case=label, eps=eps,
                   kind="segregation" if eps > 0 else ("alternation" if eps < 0 else "none"),
                   n_runs=len(g), n_T=len(Ts))
        if eps == 0:
            row["mean_abs_A"] = float(g.agreement_norm.abs().mean())
        else:
            sgn = np.sign(eps)
            t_grid, f_grid = onset(Ts, sgn * by_T.A_exact.to_numpy())
            t_obs, f_obs = onset(Ts, sgn * by_T.agreement_norm.to_numpy())
            hot = g[g["T"] >= 1.2 * T_c]
            dev = hot.agreement_norm - hot.A_exact
            row.update(T_c=T_c, T_cross_exact=abs(eps) / (4 * k_cross), T_cross_grid=t_grid,
                       T_cross_obs=t_obs, flag=f_obs if f_obs == f_grid else f"{f_obs}/{f_grid}",
                       max_dev_hot=float(dev.abs().max()) if len(dev) else np.nan,
                       mean_dev_hot=float(dev.mean()) if len(dev) else np.nan)
            if eps < 0:
                t_alt, f_alt = onset(Ts, by_T.alternation.to_numpy())
                row.update(T_alt_obs=t_alt, T_alt_over_Tc=t_alt / T_c, flag_alt=f_alt)
        rows.append(row)
    return (pd.concat(runs, ignore_index=True) if runs else pd.DataFrame()), pd.DataFrame(rows)


def validation_figure(runs, path):
    """(a) sign(eps) A* of every binary-edge run against T/T_c, with the exact curve;
    (b) the alternation measure used in the maps, on the alternating edges.
    Edges with the same eps sit at the same T/T_c, so the markers are nested (large to small)
    and every edge stays visible where they coincide."""
    marks = {"G-E": ("o", pl.COLOR[fs.G], 70), "P-E": ("s", pl.COLOR[fs.P], 30),
             "G-P": ("^", "#4d4d4d", 12)}
    r = runs[runs.eps != 0]
    t = np.geomspace(0.08, 12, 300)
    u = [honeycomb_nn_corr(K_C / x) for x in t]
    k_cross = brentq(lambda K: honeycomb_nn_corr(K) - THRESHOLD, 1e-6, 20.0)
    with plt.rc_context(pl.STYLE):
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), layout="constrained")
        for ax, col, sel, ylabel, title in (
                (axes[0], "A_signed", r, "sign(ε) · A*   (= Ising nearest-neighbour correlation)",
                 "(a) Agreement score on the binary edges vs the exact solution"),
                (axes[1], "alternation", r[r.eps < 0], "alternation measure (box-local)",
                 "(b) Alternation measure on the alternating edges (ε < 0)")):
            data = sel.assign(A_signed=np.sign(sel.eps) * sel.agreement_norm)
            if col == "A_signed":
                ax.plot(t, u, color=pl.INK, lw=1.2, zorder=2, label="exact (infinite lattice)")
            for edge, (m, c, size) in marks.items():
                e = data[data.edge == edge]
                if len(e):
                    ax.scatter(e.T_over_Tc, e[col], marker=m, s=size, color=c, edgecolors="white",
                               linewidths=0.4, zorder=3, label=f"{edge} edge ({len(e)} runs)")
            ax.axvline(1, color=pl.AXIS, lw=0.8, ls="--", zorder=1)
            ax.axhline(THRESHOLD, color=pl.AXIS, lw=0.8, ls=":", zorder=1)
            ax.text(1.03, 1.02, "T_c", color=pl.INK_2, fontsize=8, va="bottom")
            ax.set_xscale("log")
            ax.set_xlim(0.08, 12)
            ax.set_ylim(-0.08, 1.08)
            ax.set_xlabel("T / T_c   (T_c = 0.3797 |ε|, exact)")
            ax.set_ylabel(ylabel)
            ax.set_title(title, fontsize=10)
            ax.grid(color=pl.GRID, lw=0.6)
            ax.legend(loc="lower left", fontsize=8)
        axes[0].annotate(f"exact crossing of {THRESHOLD:g}:\nT = {K_C / k_cross:.3f} T_c",
                         (K_C / k_cross, THRESHOLD), xytext=(25, 25), textcoords="offset points",
                         fontsize=8, color=pl.INK_2, arrowprops=dict(arrowstyle="-", color=pl.AXIS))
        axes[0].text(1.3, 0.97, "below T_c the runs sit a little\nlower: fixed composition "
                     "forces\ninterfaces, and the coldest\nruns freeze into domains",
                     fontsize=8, color=pl.INK_2, va="top")
        fig.savefig(path, dpi=150)
        plt.close(fig)


# =============================================================================
# Figures
# =============================================================================

def _triangle(ax):
    ax.plot([0, 1, 0.5, 0], [0, 0, np.sqrt(3) / 2, 0], color=pl.AXIS, lw=0.6, zorder=0)
    ax.set_xlim(-0.08, 1.08)
    ax.set_ylim(-0.1, np.sqrt(3) / 2 + 0.08)
    ax.set_aspect("equal")
    ax.axis("off")


def small_multiples(df, value_col, title, cbar_label, cmap, norm, path, marker_col=None,
                    vgps=None, vpps=None):
    """One ternary triangle per (V_GP, V_PP): columns V_GP, rows V_PP (top = most attractive).
    vgps/vpps fix the panel grid (so panels with no points still appear)."""
    vgps = sorted(df.V_GP.unique()) if vgps is None else vgps
    vpps = sorted(df.V_PP.unique()) if vpps is None else vpps
    with plt.rc_context(pl.STYLE):
        fig, axes = plt.subplots(len(vpps), len(vgps), figsize=(1.55 * len(vgps) + 1.2,
                                 1.45 * len(vpps) + 1.0), squeeze=False, layout="constrained")
        sc = None
        for i, vpp in enumerate(vpps):
            for j, vgp in enumerate(vgps):
                ax = axes[i, j]
                _triangle(ax)
                sub = df[(df.V_GP == vgp) & (df.V_PP == vpp)]
                if len(sub):
                    X, Y = pl.ternary_xy(sub.x_G, sub.x_P, 1 - sub.x_G - sub.x_P)
                    sc = ax.scatter(X, Y, c=sub[value_col], cmap=cmap, norm=norm, s=26,
                                    edgecolors="white", linewidths=0.4, zorder=2)
                    if marker_col is not None:
                        m = sub[marker_col].to_numpy(bool)
                        ax.scatter(np.asarray(X)[m], np.asarray(Y)[m], s=26, facecolors="none",
                                   edgecolors=pl.INK, linewidths=0.8, zorder=3)
                if i == 0:
                    ax.set_title(f"V_GP = {pl._fmt(vgp)}", fontsize=8, loc="center")
                if j == 0:
                    ax.text(-0.25, 0.4, f"V_PP = {pl._fmt(vpp)}", rotation=90, va="center",
                            ha="center", fontsize=8, color=pl.INK_2, transform=ax.transData)
        if sc is not None:
            cb = fig.colorbar(sc, ax=axes, shrink=0.6, pad=0.01)
            cb.set_label(cbar_label, color=pl.INK_2)
            cb.outline.set_visible(False)
        else:
            fig.text(0.5, 0.5, "no points meet the criterion on this grid", ha="center",
                     va="center", fontsize=11, color=pl.INK_2)
        fig.suptitle(title + "\n(each triangle: G bottom-left, P bottom-right, E top; "
                     "V_GG = −1)", fontsize=10)
        fig.savefig(path, dpi=150)
        plt.close(fig)


def canonical_figures(df, onsets, val_runs, out):
    norm_a = Normalize(-1, 1)
    grid = dict(vgps=sorted(df.V_GP.unique()), vpps=sorted(df.V_PP.unique()))
    for T in sorted(df["T"].unique()):
        small_multiples(df[abs(df["T"] - T) < TOL], "agreement_norm",
                        f"Canonical: normalized agreement score A* at T = {T:g}",
                        "A*  (−1 alternating … 0 random … +1 segregated)",
                        DIVERGING, norm_a, out / f"canonical_agreement_T{T:g}.png",
                        marker_col=None, **grid)
    t_max = df["T"].max()
    for col, name in (("T_seg", f"segregation (A* ≥ {THRESHOLD:g})"),
                      ("T_segsp", f"segregation of at least one species (max_X A*_X ≥ "
                                  f"{THRESHOLD:g})"),
                      ("T_alt", f"alternation (sublattice order ≥ {THRESHOLD:g})")):
        flag = col.replace("T_", "flag_")
        o = onsets.copy()
        o["ordered_at_top"] = o[flag] == "above"
        o.loc[o[flag] == "below", col] = np.nan                        # never ordered: no dot
        small_multiples(o.dropna(subset=[col]), col,
                        f"Canonical: temperature below which {name} sets in\n"
                        f"(ringed: still ordered at the highest T = {t_max:g}; no dot: no "
                        f"order on the grid)", "onset temperature T", SEQUENTIAL,
                        Normalize(0, t_max), out / f"canonical_onset_{col[2:]}.png",
                        marker_col="ordered_at_top", **grid)
    if len(val_runs):
        validation_figure(val_runs, out / "validation_binary_edges.png")


def _state_image(ax, state, n_rows, n_cols):
    """Draw a configuration as an image, one pixel per site (brick-wall index layout: rows
    of the array run along x, as in the honeycomb coordinates). At mosaic size this reads far
    better than one dot per site; the half-site offsets of the honeycomb are not visible."""
    from matplotlib.colors import ListedColormap
    cmap = ListedColormap([pl.COLOR[fs.G], pl.COLOR[fs.P], pl.COLOR[fs.E]])
    ax.imshow(np.asarray(state).reshape(n_rows, n_cols).T, origin="lower", cmap=cmap,
              vmin=0, vmax=2, interpolation="nearest", aspect="auto")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color(pl.AXIS)
        spine.set_linewidth(0.5)


def snapshot_mosaic(stage_dir, df, vgp, vpp, T, path):
    """Final configuration of each composition, drawn at its place on the ternary diagram."""
    sub = df[(abs(df.V_GP - vgp) < TOL) & (abs(df.V_PP - vpp) < TOL) & (abs(df["T"] - T) < TOL)]
    if sub.empty:
        return False
    with plt.rc_context(pl.STYLE):
        fig = plt.figure(figsize=(8.5, 7.6))
        ax = fig.add_axes([0.04, 0.05, 0.92, 0.85])
        _triangle(ax)
        for (x, y), name, ha, va in (((0, 0), "G", "right", "top"), ((1, 0), "P", "left", "top"),
                                     ((0.5, np.sqrt(3) / 2), "E", "center", "bottom")):
            ax.annotate(name, (x, y), xytext=({"right": -6, "left": 6, "center": 0}[ha],
                        {"top": -4, "bottom": 6}[va]), textcoords="offset points", ha=ha,
                        va=va, fontsize=12, color=pl.INK)
        w = 0.085
        for _, r in sub.iterrows():
            res = fs.load(Path(stage_dir) / "runs" / f"{r.run_id}.npz")
            p = res["params"]
            h = w * (1.5 * p["n_cols"]) / (0.866 * p["n_rows"])
            X, Y = pl.ternary_xy(r.x_G, r.x_P, 1 - r.x_G - r.x_P)
            # place the inset (data -> figure coordinates)
            x0, y0 = ax.transData.transform((X - w / 2, Y - h / 2))
            x1, y1 = ax.transData.transform((X + w / 2, Y + h / 2))
            inv = fig.transFigure.inverted()
            (fx0, fy0), (fx1, fy1) = inv.transform((x0, y0)), inv.transform((x1, y1))
            iax = fig.add_axes([fx0, fy0, fx1 - fx0, fy1 - fy0])
            _state_image(iax, res["final_state"], p["n_rows"], p["n_cols"])
            iax.set_title(f"A*={r.agreement_norm:+.2f}", fontsize=6, pad=1, loc="center")
        handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=7,
                              markerfacecolor=pl.COLOR[st], markeredgecolor="none",
                              label=pl.LABEL[st]) for st in (fs.G, fs.P, fs.E)]
        fig.legend(handles=handles, loc="upper left", frameon=False)
        fig.suptitle(f"Final configurations (canonical), V_GP = {pl._fmt(vgp)}, "
                     f"V_PP = {pl._fmt(vpp)}, V_GG = −1, T = {T:g}\n"
                     "each square sits at its composition; label = normalized agreement A*",
                     fontsize=10)
        fig.savefig(path, dpi=130)
        plt.close(fig)
    return True


PURE_FRACTION = 0.95     # grand canonical: a run is "pure X" when species X fills more than this
HYSTERESIS_SPREAD = 0.1  # starts ending further apart than this in x_E or x_G: hysteresis
PHASE_ORDER = ["G", "P", "E", "alt", "seg", "mix"]
PHASE_SHORT = {"G": "G", "P": "P", "E": "E", "alt": "a", "seg": "s", "mix": "m"}


def gc_phase(r):
    """Phase label of one grand canonical run (snapshot averages): 'G', 'P' or 'E' when that
    species fills more than PURE_FRACTION of the sites (A* is undefined or noise there);
    otherwise 'alt' (alternation >= THRESHOLD), 'seg' (some species segregates,
    seg_species >= THRESHOLD: two phases share the box, so coexistence is near) or 'mix'."""
    fr = {s: r[f"frac_{s}"] for s in ob.SPECIES}
    top = max(fr, key=fr.get)
    if fr[top] > PURE_FRACTION:
        return top
    if r["alternation"] >= THRESHOLD:
        return "alt"
    if r["seg_species"] >= THRESHOLD:
        return "seg"
    return "mix"


def gc_points(df):
    """One row per grand canonical point (V_GP, V_PP, h_G, h_P, T), over the starts: mean A*,
    the distinct phase labels, and a hysteresis flag (the starts end at compositions more than
    HYSTERESIS_SPREAD apart: a first-order boundary is nearby)."""
    keys = ["V_GP", "V_PP", "h_G", "h_P", "T"]
    df = df.assign(phase=[gc_phase(r) for _, r in df.iterrows()])
    agg = df.groupby(keys).agg(
        agreement_norm=("agreement_norm", "mean"),
        spread=("mean_x_E", lambda s: s.max() - s.min()),
        spread_G=("mean_x_G", lambda s: s.max() - s.min()),
        x_G=("mean_x_G", "mean"), x_P=("mean_x_P", "mean"), x_E=("mean_x_E", "mean"),
        phases=("phase", lambda s: "/".join(sorted(set(s), key=PHASE_ORDER.index))),
        n=("run_id", "size")).reset_index()
    agg["hysteresis"] = np.maximum(agg.spread, agg.spread_G) > HYSTERESIS_SPREAD
    return agg


def gc_figures(df, out):
    """Grand canonical maps, one figure per T: panels (V_GP, V_PP), cells (h_G, h_P).
    Each cell: letters for the phase(s) the three starts end in; colour = mean A* where the
    state is a mixture; dark frame = hysteresis."""
    agg = gc_points(df)
    agg.to_csv(out / "grand_canonical_points.csv", index=False)
    hs = sorted(df.h_G.unique())
    vgps, vpps = sorted(df.V_GP.unique()), sorted(df.V_PP.unique())
    norm = Normalize(-1, 1)
    from matplotlib.patches import Rectangle
    for T in sorted(agg["T"].unique()):
        a = agg[abs(agg["T"] - T) < TOL]
        with plt.rc_context(pl.STYLE):
            fig, axes = plt.subplots(len(vpps), len(vgps), figsize=(1.6 * len(vgps) + 1.3,
                                     1.6 * len(vpps) + 1.5), squeeze=False, layout="constrained")
            im = None
            for i, vpp in enumerate(vpps):
                for j, vgp in enumerate(vgps):
                    ax = axes[i, j]               # as in the canonical maps: top row V_PP = -1
                    sub = a[(a.V_GP == vgp) & (a.V_PP == vpp)]
                    grid = np.full((len(hs), len(hs)), np.nan)
                    for _, r in sub.iterrows():
                        gi, pi = hs.index(r.h_G), hs.index(r.h_P)
                        # colour only where all starts end in the same mixed state (a mean over
                        # different states would mislead); pure and disagreeing cells stay white
                        if r.phases in ("alt", "seg", "mix"):
                            grid[pi, gi] = r.agreement_norm
                        rgba = DIVERGING(norm(grid[pi, gi])) if np.isfinite(grid[pi, gi]) else None
                        dark = rgba is not None and (0.2126 * rgba[0] + 0.7152 * rgba[1]
                                                     + 0.0722 * rgba[2]) < 0.45
                        label = "/".join(PHASE_SHORT[p] for p in r.phases.split("/"))
                        if label != "m":
                            ax.text(gi, pi, label, ha="center", va="center",
                                    fontsize=6.5 if len(label) == 1 else 5,
                                    color="white" if dark else pl.INK)
                        if r.hysteresis:
                            ax.add_patch(Rectangle((gi - 0.46, pi - 0.46), 0.92, 0.92, fill=False,
                                                   edgecolor=pl.INK, linewidth=1.0))
                    im = ax.imshow(grid, origin="lower", cmap=DIVERGING, norm=norm,
                                   extent=(-0.5, len(hs) - 0.5, -0.5, len(hs) - 0.5))
                    ax.set_xticks([])
                    ax.set_yticks([])
                    for spine in ax.spines.values():
                        spine.set_visible(True)
                        spine.set_color(pl.AXIS)
                        spine.set_linewidth(0.5)
                    if i == 0:
                        ax.set_title(f"V_GP = {pl._fmt(vgp)}", fontsize=8, loc="center")
                    if j == 0:
                        ax.set_ylabel(f"V_PP = {pl._fmt(vpp)}", fontsize=8)
            cb = fig.colorbar(im, ax=axes, shrink=0.5, pad=0.01)
            cb.set_label("A* of mixtures (mean of the 3 starts, where they agree)", color=pl.INK_2)
            cb.outline.set_visible(False)
            fig.suptitle(
                f"Grand canonical, T = {T:g}: final state over the fields h_G (→) and h_P (↑), "
                f"each from {pl._fmt(hs[0])} to {pl._fmt(hs[-1])} (h > 0 penalizes a species; "
                f"V_GG = −1)\n"
                f"G, P, E: that species fills > {PURE_FRACTION:.0%} of the sites   "
                f"a: alternating   s: two phases share the box   unlabelled: disordered mixture\n"
                f"X/Y: the three starts end in different states   framed: their compositions "
                f"differ by > {HYSTERESIS_SPREAD:g} (hysteresis, a first-order boundary is near)",
                fontsize=9)
            fig.savefig(out / f"grand_canonical_phases_T{T:g}.png", dpi=150)
            plt.close(fig)
    return agg


# =============================================================================
# Main
# =============================================================================

def main():
    global THRESHOLD
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--stage", default="all", choices=["canonical", "grand_canonical", "all"])
    ap.add_argument("--no-figures", action="store_true")
    ap.add_argument("--mosaic", nargs="*", default=None, metavar="V_GP,V_PP",
                    help="couplings to draw as snapshot mosaics (default: MOSAIC_COUPLINGS)")
    ap.add_argument("--threshold", type=float, default=None,
                    help=f"order threshold (default {THRESHOLD}); a non-default value writes "
                         "its tables and figures to analysis/threshold_<value>/")
    args = ap.parse_args()
    out_dir = Path(args.out_dir)
    an = out_dir / "analysis"                  # observables cache (threshold-independent)
    res_dir = an
    if args.threshold is not None and args.threshold != THRESHOLD:
        THRESHOLD = args.threshold
        res_dir = an / f"threshold_{THRESHOLD:g}"
    res_dir.mkdir(parents=True, exist_ok=True)
    stages = ["canonical", "grand_canonical"] if args.stage == "all" else [args.stage]
    for stage in stages:
        if not (out_dir / stage / "runs").exists():
            continue
        df = collect(out_dir / stage, an / f"observables_{stage}.csv")
        if df.empty:
            continue
        flagged = df[df.drift_z_energy.abs() > 3]
        print(f"  {stage}: {len(flagged)} of {len(df)} runs drifted (|z| > 3 between the halves "
              f"of the measurement window)")
        flagged[["run_id", "V_GP", "V_PP", "x_G", "x_P", "h_G", "h_P", "T", "drift_z_energy"]] \
            .to_csv(an / f"drifting_runs_{stage}.csv", index=False)
        if stage == "canonical":
            onsets = onset_table(df)
            onsets.to_csv(res_dir / "canonical_onsets.csv", index=False)
            val_runs, val = validation(df)
            val.to_csv(res_dir / "validation_binary_edges.csv", index=False)
            print(f"Validation on the binary edges at 50:50 (threshold {THRESHOLD:g}):")
            print(val.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
            if not args.no_figures:
                canonical_figures(df, onsets, val_runs, res_dir)
                mos = an / "mosaics"
                mos.mkdir(exist_ok=True)
                couplings = MOSAIC_COUPLINGS if not args.mosaic else \
                    [tuple(map(float, c.split(","))) for c in args.mosaic]
                for vgp, vpp in couplings:
                    for T in sorted(df["T"].unique()):
                        snapshot_mosaic(out_dir / stage, df, vgp, vpp, T,
                                        mos / f"mosaic_VGP{vgp:g}_VPP{vpp:g}_T{T:g}.png")
        elif not args.no_figures:
            gc_figures(df, an)
    print(f"analysis written to {an}")


if __name__ == "__main__":
    main()
