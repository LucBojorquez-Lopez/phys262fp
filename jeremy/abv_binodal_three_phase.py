"""
Three-phase coexistence (binodal points) of the A/B/vacancy lattice gas, mean field.

Free energy per site:
    f = -2 (eAA pA^2 + 2 eAB pA pB + eBB pB^2) + T (pA ln pA + pB ln pB + pv ln(pv/2)),
    pv = 1 - pA - pB

For each phase (pA, pB):
    muA    = df/dpA = -4 (eAA pA + eAB pB) + T ln(2 pA / pv)
    muB    = df/dpB = -4 (eAB pA + eBB pB) + T ln(2 pB / pv)
    lambda = f - muA pA - muB pB   ( = -P )

The 9 x 9 system solved here (unknowns: three compositions + muA0, muB0, lam0):
    muA(phase k) = muA0,   muB(phase k) = muB0,   lambda(phase k) = lam0,    k = 1, 2, 3

Numerical notes
  * Each phase is solved in log variables a = ln(pA/pv), b = ln(pB/pv). This keeps every
    density in (0, 1) and keeps tiny low-T densities (1e-18) exact.
  * Starting guess: the three corners (0,0), (1,0), (0,1), polished onto the wells of f
    (see corner_guess). If that fails at some T, the solution from the previous temperature
    in the list is tried instead.
  * Each solution is checked: small residual, three unique (non-degenerate) points, and the
    common plane stays below f everywhere (CHECK_BELOW_F).

Plots (ternary style: A bottom-left, B bottom-right, vacancy on top):
  * one panel per temperature showing that temperature's three-phase triangle,
  * a final panel (also saved on its own) with every triangle overlaid, coloured by T,
    and lines tracing how each phase moves as T rises.

Usage: python three_phase_binodal.py      (edit the PARAMETERS block)
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from scipy.optimize import root
from scipy.special import xlogy


# =============================================================================
# PARAMETERS  --  edit these
# =============================================================================

eAA, eAB, eBB = 4.0, 2.5, 2.0
TEMPERATURES = [round(T, 2) for T in np.arange(0.1, 2 + 1e-9, 0.1)]  # temperatures to solve at
RHO0 = (0.35, 0.35)                   # optional overall composition, for the lever rule (or None)

CHECK_BELOW_F = True                  # also require the plane to stay below f (equilibrium, not metastable)
CHECK_GRID_N = 200                    # grid used to check the plane stays below f
TOL = 1e-10                           # accepted residual
OUTPUT_GRID_PNG = "three_phase_ternary_by_T.png"      # one ternary panel per temperature + overlay
OUTPUT_OVERLAY_PNG = "three_phase_ternary_overlay.png" # the overlay on its own, larger


# =============================================================================
# FREE ENERGY, mu, lambda
# =============================================================================

def free_energy(pA, pB, T):
    pv = 1.0 - pA - pB
    return -2 * (eAA * pA**2 + 2 * eAB * pA * pB + eBB * pB**2) \
           + T * (xlogy(pA, pA) + xlogy(pB, pB) + xlogy(pv, pv / 2))


def densities(a, b):
    """(pA, pB, pv, ln pv) from the log variables a = ln(pA/pv), b = ln(pB/pv)."""
    ln_pv = -np.logaddexp(0.0, np.logaddexp(a, b))
    return np.exp(a + ln_pv), np.exp(b + ln_pv), np.exp(ln_pv), ln_pv


def mu_A(a, b, T):
    pA, pB, _, _ = densities(a, b)
    return -4 * (eAA * pA + eAB * pB) + T * (np.log(2) + a)          # T ln(2 pA/pv) = T (ln 2 + a)


def mu_B(a, b, T):
    pA, pB, _, _ = densities(a, b)
    return -4 * (eAB * pA + eBB * pB) + T * (np.log(2) + b)


def lam(a, b, T):
    """lambda = f - muA pA - muB pB, simplified: 2 (eAA pA^2 + 2 eAB pA pB + eBB pB^2) + T ln(pv/2)."""
    pA, pB, _, ln_pv = densities(a, b)
    return 2 * (eAA * pA**2 + 2 * eAB * pA * pB + eBB * pB**2) + T * (ln_pv - np.log(2))


# =============================================================================
# THE 9 x 9 SYSTEM
# =============================================================================

def residuals(x, T):
    """x = (a1, b1, a2, b2, a3, b3, muA0, muB0, lam0)  ->  9 residuals."""
    a, b = x[0:6:2], x[1:6:2]
    muA0, muB0, lam0 = x[6], x[7], x[8]
    res = []
    for k in range(3):
        res += [mu_A(a[k], b[k], T) - muA0,
                mu_B(a[k], b[k], T) - muB0,
                lam(a[k], b[k], T) - lam0]
    return np.array(res)


def well_bottom(muA0, muB0, a, b, T, steps=200):
    """Move one phase (a, b) to the bottom of its well of f - plane, for fixed slopes
    (muA0, muB0): Newton on muA(a, b) = muA0, muB(a, b) = muB0."""
    for _ in range(steps):
        pA, pB, _, _ = densities(a, b)
        FA, FB = mu_A(a, b, T) - muA0, mu_B(a, b, T) - muB0
        if abs(FA) + abs(FB) < 1e-13:
            break
        dAa, dAb, dBb = pA * (1 - pA), -pA * pB, pB * (1 - pB)     # d(pA, pB)/d(a, b)
        J = np.array([[-4 * (eAA * dAa + eAB * dAb) + T, -4 * (eAA * dAb + eAB * dBb)],
                      [-4 * (eAB * dAa + eBB * dAb), -4 * (eAB * dAb + eBB * dBb) + T]])
        step = -np.linalg.solve(J, [FA, FB])
        if np.abs(step).max() > 5:                                  # damp big jumps
            step *= 5 / np.abs(step).max()
        a, b = a + step[0], b + step[1]
    return a, b


def corner_guess(T, d=1e-6):
    """Starting guess from the three corners: vapour (0, 0), A-liquid (1, 0), B-liquid (0, 1).
    Corners are nudged inward by d (ln 0 is undefined). Then:
      1. muA0, muB0, lam0 = the plane through f at the three corner points,
      2. each phase is slid to the bottom of its own well for that plane,
    so the 9 unknowns start mutually consistent (a raw corner guess makes Newton collapse
    the phases onto each other)."""
    corners = np.array([(d, d), (1 - 2 * d, d), (d, 1 - 2 * d)])
    F = free_energy(corners[:, 0], corners[:, 1], T)
    muA0, muB0, lam0 = np.linalg.solve(np.column_stack([corners, np.ones(3)]), F)
    x = []
    for pA, pB in corners:
        pv = 1 - pA - pB
        x += list(well_bottom(muA0, muB0, np.log(pA / pv), np.log(pB / pv), T))
    return np.array(x + [muA0, muB0, lam0])


# =============================================================================
# CHECKS
# =============================================================================

def phases_from(x):
    return np.array([densities(x[2 * k], x[2 * k + 1])[:3] for k in range(3)])   # rows: pA, pB, pv


def plane_below_f(x, T):
    """True if f - (lam0 + muA0 pA + muB0 pB) >= 0 everywhere (the plane never cuts f)."""
    g = np.linspace(1e-6, 1 - 1e-6, CHECK_GRID_N)
    A, B = np.meshgrid(g, g)
    inside = A + B < 1 - 1e-6
    D = free_energy(A[inside], B[inside], T) - (x[8] + x[6] * A[inside] + x[7] * B[inside])
    return D.min() > -1e-8


def three_unique_points(x, min_separation=1e-4):
    """True if the three solved phases are three different points (not degenerate).
    The equations are also satisfied when two or all three phases sit on the same point;
    those solutions are rejected here."""
    p = phases_from(x)[:, :2]
    return min(np.linalg.norm(p[i] - p[j]) for i in range(3) for j in range(i)) > min_separation


def is_valid(x, T):
    converged = np.all(np.isfinite(x)) and np.max(np.abs(residuals(x, T))) < TOL
    return converged and three_unique_points(x) and (plane_below_f(x, T) if CHECK_BELOW_F else True)


# =============================================================================
# SOLVER
# =============================================================================

def solve_at(T, guess):
    sol = root(residuals, guess, args=(T,), method="hybr", options={"xtol": 1e-14})
    return sol.x


def three_phase_binodal(T, previous=None):
    """Solve the 9 x 9 system at T. Return the solution vector, or None if no valid
    three-phase solution was found.
      1. Start from the corner guess (vapour, A-liquid, B-liquid near their corners).
      2. If that gives no valid solution and a solution from the previous temperature is
         available, try again starting from it.
    A solution counts only if it passes is_valid: converged, three distinct points,
    and the plane stays below f."""
    x = solve_at(T, corner_guess(T))
    if is_valid(x, T):
        return x
    if previous is not None:
        x = solve_at(T, previous)
        if is_valid(x, T):
            return x
    return None


def lever_rule(rho0, p):
    """Fractions w_k with sum w_k rho_k = rho0, sum w_k = 1 (areas of sub-triangles)."""
    M = np.vstack([p[:, 0], p[:, 1], np.ones(3)])
    return np.linalg.solve(M, [rho0[0], rho0[1], 1.0])


# =============================================================================
# PLOT  (ternary style: A bottom-left, B bottom-right, vacancy on top)
# =============================================================================

PHASE_NAMES = ["vapour", "A-liquid", "B-liquid"]
PHASE_COLOURS = ["#8a8a8a", "#c44e52", "#3b7bb5"]      # vacancy grey, A red, B blue
SQ3 = np.sqrt(3) / 2


def to_xy(pA, pB):
    """Composition -> position in the equilateral triangle (A at (0,0), B at (1,0), v on top)."""
    pv = 1 - np.asarray(pA) - np.asarray(pB)
    return np.asarray(pB) + 0.5 * pv, SQ3 * pv


def ordered_phases(x):
    """Rows (pA, pB, pv) in the order vapour, A-liquid, B-liquid."""
    p = phases_from(x)
    order = [int(np.argmax(p[:, 2])), int(np.argmax(p[:, 0])), int(np.argmax(p[:, 1]))]
    return p[order]


def draw_frame(ax, ticks=False, corner_size=12):
    """Outer triangle, light grid every 0.2, corner labels; optional edge tick labels."""
    ax.plot([0, 1, 0.5, 0], [0, 0, SQ3, 0], color="#191919", lw=1.0, zorder=1)
    for g in np.arange(0.2, 1.0, 0.2):
        for p1, p2 in [((1 - g, g), (0, g)),          # constant pB
                       ((1 - g, 0), (0, 1 - g)),      # constant pv (horizontal)
                       ((g, 1 - g), (g, 0))]:         # constant pA
            ax.plot(*zip(to_xy(*p1), to_xy(*p2)), color="#e3e3e3", lw=0.6, zorder=0)
        if ticks:
            ax.text(*to_xy(1 - g, g), f"{g:.1f}", ha="center", va="top", fontsize=8,
                    color="#555", transform=ax.transData, position=(g, -0.03))
            ax.text(*to_xy(1 - g, 0), "", fontsize=8)
            x, y = to_xy(1 - g, 0)
            ax.text(x - 0.03, y, f"{g:.1f}", ha="right", va="center", fontsize=8, color="#555")
            x, y = to_xy(0, 1 - g)
            ax.text(x + 0.03, y, f"{g:.1f}", ha="left", va="center", fontsize=8, color="#555")
    ax.text(-0.04, -0.04, "A", ha="right", va="top", fontsize=corner_size, color=PHASE_COLOURS[1], weight="bold")
    ax.text(1.04, -0.04, "B", ha="left", va="top", fontsize=corner_size, color=PHASE_COLOURS[2], weight="bold")
    ax.text(0.5, SQ3 + 0.04, "v", ha="center", va="bottom", fontsize=corner_size, color=PHASE_COLOURS[0], weight="bold")
    ax.set_xlim(-0.14, 1.14); ax.set_ylim(-0.16, SQ3 + 0.12)
    ax.set_aspect("equal"); ax.set_axis_off()


def draw_three_phase(ax, x, edge_colour="#191919", fill=True, dots=True, lw=1.6):
    p = ordered_phases(x)
    X, Y = to_xy(p[:, 0], p[:, 1])
    if fill:
        ax.fill(X, Y, color="#f6d7c8", alpha=0.6, zorder=2)
    ax.plot(np.r_[X, X[0]], np.r_[Y, Y[0]], color=edge_colour, lw=lw, zorder=3)
    if dots:
        for k in range(3):
            ax.plot(X[k], Y[k], "o", ms=6, mfc=PHASE_COLOURS[k], mec="#191919", mew=0.8, zorder=4)
    return X, Y


def draw_rho0(ax):
    if RHO0 is not None:
        ax.plot(*to_xy(*RHO0), "*", ms=11, color="#f2a600", mec="#191919", zorder=5)


def plot_ternary(results, grid_path, overlay_path):
    """One panel per temperature, plus a final panel with every triangle overlaid.
    The overlay is also saved on its own, larger."""
    temps = list(results)
    found = [T for T in temps if results[T] is not None]
    n = len(temps) + 1
    ncols = 5
    nrows = int(np.ceil(n / ncols))
    fig, axs = plt.subplots(nrows, ncols, figsize=(3.3 * ncols, 3.0 * nrows))
    axs = np.atleast_1d(axs).ravel()
    for ax, T in zip(axs, temps):
        draw_frame(ax, corner_size=10)
        if results[T] is not None:
            draw_three_phase(ax, results[T])
        else:
            ax.text(0.5, 0.52, "no three-phase\nregion", ha="center", va="center", fontsize=9, color="#666")
        draw_rho0(ax)
        ax.set_title(f"T = {T:g}", fontsize=11)
    draw_overlay(axs[len(temps)], results, found, small=True)
    for ax in axs[n:]:
        ax.set_axis_off()
    handles = [plt.Line2D([], [], marker="o", ls="", mfc=c, mec="#191919", label=nm)
               for nm, c in zip(PHASE_NAMES, PHASE_COLOURS)]
    handles.append(plt.Line2D([], [], marker="*", ls="", ms=10, color="#f2a600", mec="#191919", label=r"$\rho_0$"))
    fig.legend(handles=handles, loc="upper right", frameon=False, fontsize=10)
    fig.suptitle(rf"Mean-field three-phase triangles: $\epsilon_{{AA}}={eAA:g},\ \epsilon_{{BB}}={eBB:g},\ \epsilon_{{AB}}={eAB:g}$",
                 x=0.01, ha="left", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(grid_path, dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8.5, 7.5))
    draw_overlay(ax, results, found, small=False)
    fig.legend(handles=handles, loc="upper left", frameon=False, fontsize=10, title="phases")
    fig.suptitle(rf"All temperatures overlaid: $\epsilon_{{AA}}={eAA:g},\ \epsilon_{{BB}}={eBB:g},\ \epsilon_{{AB}}={eAB:g}$",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig(overlay_path, dpi=160)
    plt.close(fig)


def draw_overlay(ax, results, found, small):
    draw_frame(ax, ticks=not small, corner_size=10 if small else 14)
    if found:
        cmap = plt.get_cmap("viridis")
        norm = plt.Normalize(min(found), max(found))
        corners = []
        for T in found:
            X, Y = draw_three_phase(ax, results[T], edge_colour=cmap(norm(T)), fill=False, dots=False,
                                    lw=1.2 if small else 1.8)
            corners.append(np.column_stack([X, Y]))
        corners = np.array(corners)
        for k in range(3):    # path of each phase as T rises
            ax.plot(corners[:, k, 0], corners[:, k, 1], "o-", ms=2.5 if small else 4, lw=0.8,
                    color=PHASE_COLOURS[k], zorder=4)
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        plt.colorbar(sm, ax=ax, shrink=0.7, label="T")
    draw_rho0(ax)
    missing = [T for T in results if results[T] is None]
    note = f"no triangle for T > {max(found):g}" if found and missing else ""
    if small:
        ax.set_title("all T overlaid" + (f"\n({note})" if note else ""), fontsize=11)
    else:
        if note:
            ax.text(0.98, 0.98, note, ha="right", va="top", transform=ax.transAxes, fontsize=10, color="#555")
        ax.text(0.5, -0.1, r"$x_B$  (A–B edge)", ha="center", va="top", fontsize=11)
        ax.text(0.08, 0.5, r"$x_v$  (A–v edge)", ha="center", va="center", rotation=60, fontsize=11)
        ax.text(0.94, 0.5, r"$x_v$  (B–v edge)", ha="center", va="center", rotation=-60, fontsize=11)


# =============================================================================
# MAIN
# =============================================================================

def report(T, x):
    p = phases_from(x)
    names = PHASE_NAMES
    order = [int(np.argmax(p[:, 2])), int(np.argmax(p[:, 0])), int(np.argmax(p[:, 1]))]
    print(f"  max residual = {np.max(np.abs(residuals(x, T))):.1e}")
    print(f"  muA0 = {x[6]:.6f}   muB0 = {x[7]:.6f}   lambda0 = {x[8]:.6f}   (P = {-x[8]:.6f})")
    print(f"  {'phase':<10}{'pA':>14}{'pB':>14}{'pv':>14}")
    for name, k in zip(names, order):
        print(f"  {name:<10}{p[k, 0]:>14.6g}{p[k, 1]:>14.6g}{p[k, 2]:>14.6g}")
    if RHO0 is not None:
        w = lever_rule(RHO0, p[:, :2])
        if np.all(w >= 0):
            print(f"  rho0 = {RHO0} is inside the triangle; fractions: "
                  + ", ".join(f"{n} {w[k]:.3f}" for n, k in zip(names, order)))
        else:
            print(f"  rho0 = {RHO0} is outside this three-phase triangle")


def main():
    print(f"eAA = {eAA}, eAB = {eAB}, eBB = {eBB}")
    results, previous = {}, None
    for T in sorted(TEMPERATURES):
        print(f"\nT = {T}")
        x = three_phase_binodal(T, previous)
        results[T] = x
        if x is not None:
            previous = x
        if x is None:
            print("  no three-phase coexistence at this T")
        else:
            report(T, x)
    plot_ternary(results, OUTPUT_GRID_PNG, OUTPUT_OVERLAY_PNG)
    print(f"\nSaved {OUTPUT_GRID_PNG} and {OUTPUT_OVERLAY_PNG}")


if __name__ == "__main__":
    main()