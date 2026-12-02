"""
Plots for full_simulator results (static matplotlib images).

    import full_simulator as fs
    import plotting
    result = fs.run(fs.Params(...))
    plotting.plot_summary(result, "summary.png")      # snapshot + histogram + traces

Colours: Gag blue, Gag-Pol orange (checked as a colour-blind-safe pair), empty sites a
neutral gray. Local-composition counts use a gray ramp so that blue keeps meaning "Gag",
on a square-root scale so that peaks (coexisting phases) stand out.
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.collections import EllipseCollection
from matplotlib.colors import LinearSegmentedColormap, PowerNorm
from matplotlib.lines import Line2D

import full_simulator as fs

COLOR = {fs.G: "#257de0", fs.P: "#f47230", fs.E: "#d9d9d9"}        # lattice sites
LINE_COLOR = {fs.G: "#257de0", fs.P: "#f47230", fs.E: "#8c8c8c"}   # E darker, so its line shows
LABEL = {fs.G: "Gag (G)", fs.P: "Gag-Pol (P)", fs.E: "empty (E)"}
STATE_SHORT = {fs.G: "G", fs.P: "P", fs.E: "E"}
INK, INK_2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
DENSITY_CMAP = LinearSegmentedColormap.from_list("density", ["#d0d0d0", "#191919"])
SQRT3 = np.sqrt(3.0)

STYLE = {
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "axes.titlelocation": "left",
    "axes.edgecolor": AXIS, "axes.linewidth": 0.8, "axes.labelcolor": INK_2,
    "axes.titlecolor": INK, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.color": INK_2, "ytick.color": INK_2, "text.color": INK,
    "legend.frameon": False, "savefig.dpi": 200, "savefig.bbox": "tight",
}


def _fmt(x):
    """Number with a real minus sign: -0.5 -> '−0.5'."""
    return f"{x:g}".replace("-", "−")


def describe(params):
    """One-line description of a run's parameters."""
    p = params
    common = f"{p['n_rows']}×{p['n_cols']}   V_GP = {_fmt(p['V_GP'])}, V_PP = {_fmt(p['V_PP'])}"
    if p["ensemble"] == "canonical":
        rest = f"x_G = {p['x_G']:.2f}, x_P = {p['x_P']:.2f}"
    else:
        rest = f"h_G = {_fmt(p['h_G'])}, h_P = {_fmt(p['h_P'])}"
    text = f"{p['ensemble'].replace('_', ' ')}   {common}   {rest}   T = {_fmt(p['T'])}"
    d_min, d_max = p.get("swap_d_min", 1), p.get("swap_d_max", 1)
    if p["p_local_swap"] > 0 and (d_min, d_max) != (1, 1):
        text += f"   swaps at distance {d_min}" + (f"–{d_max}" if d_max != d_min else "")
    return text


# =============================================================================
# Snapshot
# =============================================================================

def plot_snapshot(state, n_rows, n_cols, ax=None, title=None, legend=True):
    """Draw one configuration on the honeycomb (each site a dot at its true position)."""
    lat = fs.build_lattice(n_rows, n_cols)
    with plt.rc_context(STYLE):
        if ax is None:
            _, ax = plt.subplots(figsize=(5, 5 * 1.5 * n_cols / (0.866 * n_rows)),
                                 layout="constrained")
        for st, diameter in ((fs.E, 0.45), (fs.G, 0.9), (fs.P, 0.9)):
            m = state == st
            if m.any():
                d = np.full(m.sum(), diameter)
                ax.add_collection(EllipseCollection(
                    d, d, np.zeros(m.sum()), units="xy", offsets=lat.xy[m],
                    offset_transform=ax.transData, facecolors=COLOR[st], edgecolors="none"))
        Lx, Ly = lat.box_size
        ax.set_xlim(-0.5, Lx - 0.5)
        ax.set_ylim(-0.5, Ly - 0.5)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color(AXIS)
        if title:
            ax.set_title(title)
        if legend:
            handles = [Line2D([], [], marker="o", linestyle="", markersize=7,
                              markerfacecolor=COLOR[st], markeredgecolor="none",
                              label=LABEL[st]) for st in (fs.G, fs.P, fs.E)]
            ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0),
                      ncol=3, handletextpad=0.3, columnspacing=1.2)
    return ax


# =============================================================================
# Traces
# =============================================================================

def plot_traces(result, ax_energy, ax_frac):
    """Energy per site and species fractions vs sweep, on two separate axes."""
    sw = result["sample_sweeps"]
    eq = result["params"]["equil_sweeps"]
    with plt.rc_context(STYLE):
        ax_energy.plot(sw, result["energy"], color="#4d4d4d", lw=1.2)
        ax_energy.set_ylabel("energy per site  E/N")
        ax_energy.set_title("Energy per site")
        ends = []
        for st in (fs.G, fs.P, fs.E):
            y = result["fractions"][:, st]
            ax_frac.plot(sw, y, color=LINE_COLOR[st], lw=1.5, label=LABEL[st])
            ends.append((y[-1], st))
        ax_frac.set_ylabel("fraction of sites")
        ax_frac.set_xlabel("Monte Carlo sweep")
        ax_frac.set_title("Composition")
        ax_frac.set_ylim(-0.02, 1.02)
        ax_frac.legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=3, handlelength=1.5,
                       borderaxespad=0.2)
        # Direct end labels only when they don't collide; otherwise the legend carries identity.
        ys = sorted(e[0] for e in ends)
        if min(np.diff(ys)) > 0.07:
            for y, st in ends:
                ax_frac.annotate(STATE_SHORT[st], (sw[-1], y), xytext=(4, 0),
                                 textcoords="offset points", va="center", fontsize=8,
                                 color=INK)
        for ax in (ax_energy, ax_frac):
            ax.grid(axis="y", color=GRID, lw=0.6)
            ax.set_xlim(0, sw[-1])
            if eq > 0:
                ax.axvline(eq, color=AXIS, lw=0.8)
        if eq > 0:
            ax_energy.annotate("averaging starts", (eq, 1.0), xycoords=("data", "axes fraction"),
                               xytext=(3, -2), textcoords="offset points", va="top",
                               fontsize=7.5, color=INK_2)
        plt.setp(ax_energy.get_xticklabels(), visible=False)


# =============================================================================
# Local-composition histogram on a ternary triangle
# =============================================================================

def ternary_xy(x_G, x_P, x_E):
    """Corners: G bottom-left (0, 0), P bottom-right (1, 0), E top (1/2, sqrt3/2)."""
    return x_P + 0.5 * x_E, (SQRT3 / 2) * x_E


def plot_box_histogram(result, ax, fig=None):
    """Each dot is a possible box composition (n_G, n_P, n_E)/box^2; its shade is the
    fraction of boxes found with that composition after equilibration (square-root scale)."""
    hist = result["box_hist"]
    b2 = hist.shape[0] - 1
    b = int(round(np.sqrt(b2)))
    with plt.rc_context(STYLE):
        # reference lines at 1/4, 1/2, 3/4 of each composition, and the outline
        for f in (0.25, 0.5, 0.75):
            for a, c in (((f, 0, 1 - f), (f, 1 - f, 0)), ((0, f, 1 - f), (1 - f, f, 0)),
                         ((0, 1 - f, f), (1 - f, 0, f))):
                (x0, y0), (x1, y1) = ternary_xy(*a), ternary_xy(*c)
                ax.plot([x0, x1], [y0, y1], color=GRID, lw=0.6, zorder=0)
        ax.plot([0, 1, 0.5, 0], [0, 0, SQRT3 / 2, 0], color=AXIS, lw=0.8, zorder=1)
        for (x, y), name, ha, va in (((0, 0), "G", "right", "top"), ((1, 0), "P", "left", "top"),
                                     ((0.5, SQRT3 / 2), "E", "center", "bottom")):
            ax.annotate(name, (x, y), xytext=({"right": -4, "left": 4, "center": 0}[ha],
                                              {"top": -2, "bottom": 4}[va]),
                        textcoords="offset points", ha=ha, va=va, fontsize=10, color=INK)
        nG, nP = np.nonzero(hist)
        if len(nG):
            frac = hist[nG, nP] / hist.sum()
            X, Y = ternary_xy(nG / b2, nP / b2, 1 - (nG + nP) / b2)
            d = np.full(len(X), 1.15 / b2)
            coll = EllipseCollection(d, d, np.zeros(len(X)), units="xy",
                                     offsets=np.column_stack([X, Y]),
                                     offset_transform=ax.transData, edgecolors="none",
                                     cmap=DENSITY_CMAP,
                                     norm=PowerNorm(0.5, vmin=0.0, vmax=frac.max()))
            coll.set_array(frac)
            coll.set_zorder(2)
            ax.add_collection(coll)
            cb = (fig or ax.figure).colorbar(coll, ax=ax, shrink=0.7, pad=0.02)
            cb.set_label("fraction of boxes (square-root scale)", color=INK_2)
            cb.outline.set_visible(False)
        mean = result["mean_fractions"]
        mx, my = ternary_xy(*mean)
        halo = [pe.withStroke(linewidth=3, foreground="white")]
        ax.plot(mx, my, marker="+", color=INK, ms=10, mew=1.6, zorder=3, linestyle="",
                path_effects=halo)
        ax.annotate("overall composition", (mx, my), xytext=(8, 6), textcoords="offset points",
                    fontsize=7.5, color=INK, zorder=4, path_effects=halo)
        ax.set_xlim(-0.06, 1.06)
        ax.set_ylim(-0.08, SQRT3 / 2 + 0.08)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"Local composition of {b}×{b}-site boxes", loc="left")


# =============================================================================
# Summary figure
# =============================================================================

def plot_summary(result, path=None):
    """Final snapshot (left); box histogram, energy and composition traces (right)."""
    p = result["params"]
    with plt.rc_context(STYLE):
        fig = plt.figure(figsize=(12, 8.5), layout="constrained")
        gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.25])
        ax_snap = fig.add_subplot(gs[:, 0])
        ax_hist = fig.add_subplot(gs[0, 1])
        sub = gs[1, 1].subgridspec(2, 1)
        ax_e = fig.add_subplot(sub[0])
        ax_f = fig.add_subplot(sub[1], sharex=ax_e)
        plot_snapshot(result["final_state"], p["n_rows"], p["n_cols"], ax=ax_snap,
                      title=f"Final configuration (sweep {int(result['sample_sweeps'][-1])})")
        plot_box_histogram(result, ax_hist, fig)
        plot_traces(result, ax_e, ax_f)
        fig.suptitle(describe(p), fontsize=11, color=INK)
        if path is not None:
            fig.savefig(path)
            plt.close(fig)
    return fig
