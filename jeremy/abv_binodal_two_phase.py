"""
Two-phase coexistence (binodal points and tie lines) of the A/B/vacancy lattice gas, mean field.

Free energy per site:
    f = -2 (eAA pA^2 + 2 eAB pA pB + eBB pB^2) + T (pA ln pA + pB ln pB + pv ln(pv/2)),
    pv = 1 - pA - pB

For each phase (pA, pB):
    muA    = df/dpA = -4 (eAA pA + eAB pB) + T ln(2 pA / pv)
    muB    = df/dpB = -4 (eAB pA + eBB pB) + T ln(2 pB / pv)
    lambda = f - muA pA - muB pB   ( = -P )

The system (7 unknowns, 6 equations):
    unknowns  PA1, PB1, PA2, PB2, muA0, muB0, lam0
    muA(phase k) = muA0,  muB(phase k) = muB0,  lambda(phase k) = lam0,   k = 1, 2
PA1 is the free parameter: it is swept from 0 to 1, and for each value the remaining
6 unknowns are solved. One PA1 can give several tie lines (different families), or none.

Numerical notes
  * Phase 2 is solved in log variables a = ln(pA/pv), b = ln(pB/pv); phase 1 (pA fixed) in
    b1 = ln(pB1/pv1). This keeps every density in (0, 1) and keeps tiny densities exact.
  * Starting guesses: for each PA1, a tie line from phase 1 to each corner of the triangle
    (phase 2 at all A, all B, or all vacancy), for a few starting values of PB1. The tie
    lines found at the previous PA1 are also used as guesses (USE_PREVIOUS).
  * Each solution is checked: small residual; two distinct phases (the trivial solution,
    phase 2 = phase 1, satisfies the equations too and is thrown away); and the common
    plane stays below f everywhere (otherwise it is not equilibrium).

Output: a CSV of all solutions, one ternary panel per temperature showing the pairs of
points (PA1, PB1) and (PA2, PB2), and a final panel with every temperature overlaid.

Usage: python two_phase_binodal.py      (edit the PARAMETERS block)
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from scipy.optimize import root
from scipy.special import xlogy


# =============================================================================
# PARAMETERS  --  edit these
# =============================================================================

eAA, eAB, eBB = 4.0, 2.5, 2.0
TEMPERATURES = [round(T, 2) for T in np.arange(0.1, 4 + 1e-9, 0.1)]
PA1_VALUES = np.linspace(0.002, 0.998, 250)       # the sweep of the free parameter PA1

PB1_GUESSES = (1e-4, 0.5, 1 - 1e-4)   # starting PB1, as a fraction of (1 - PA1): near the A-v edge,
                                      # in the middle, near the A-B edge
CORNER_NUDGE = 1e-6           # corners are nudged inward by this much (ln 0 is undefined)
USE_PREVIOUS = True           # also start from the tie lines found at the previous PA1
CHECK_GRID_N = 150            # grid used to check the plane stays below f
TOL = 1e-10                   # accepted residual
OUTPUT_CSV = "two_phase_tie_lines.csv"
OUTPUT_GRID_PNG = "two_phase_binodal_by_T.png"
OUTPUT_OVERLAY_PNG = "two_phase_binodal_overlay.png"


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
    return -4 * (eAA * pA + eAB * pB) + T * (np.log(2) + a)


def mu_B(a, b, T):
    pA, pB, _, _ = densities(a, b)
    return -4 * (eAB * pA + eBB * pB) + T * (np.log(2) + b)


def lam(a, b, T):
    """lambda = f - muA pA - muB pB, simplified: 2 (eAA pA^2 + 2 eAB pA pB + eBB pB^2) + T ln(pv/2)."""
    pA, pB, _, ln_pv = densities(a, b)
    return 2 * (eAA * pA**2 + 2 * eAB * pA * pB + eBB * pB**2) + T * (ln_pv - np.log(2))


def phase1_ab(PA1, b1):
    """Phase 1 has pA fixed at PA1; its other variable is b1 = ln(pB1/pv1).
    Returns its (a1, b1) with a1 = ln(PA1/pv1) and pv1 = (1 - PA1)/(1 + e^b1)."""
    a1 = np.log(PA1) - np.log1p(-PA1) + np.logaddexp(0.0, b1)
    return a1, b1


def ab_from(pA, pB):
    pv = 1.0 - pA - pB
    return np.log(pA / pv), np.log(pB / pv)


# =============================================================================
# THE SYSTEM AT FIXED PA1  (6 unknowns, 6 equations)
# =============================================================================

def residuals(y, PA1, T):
    """y = (b1, a2, b2, muA0, muB0, lam0)."""
    b1, a2, b2, muA0, muB0, lam0 = y
    a1, b1 = phase1_ab(PA1, b1)
    return np.array([mu_A(a1, b1, T) - muA0, mu_B(a1, b1, T) - muB0, lam(a1, b1, T) - lam0,
                     mu_A(a2, b2, T) - muA0, mu_B(a2, b2, T) - muB0, lam(a2, b2, T) - lam0])


def unpack(y, PA1):
    """Solution vector -> (PA1, PB1, PA2, PB2, muA0, muB0, lam0)."""
    a1, b1 = phase1_ab(PA1, y[0])
    pA1, pB1, _, _ = densities(a1, b1)
    pA2, pB2, _, _ = densities(y[1], y[2])
    return np.array([pA1, pB1, pA2, pB2, y[3], y[4], y[5]])


# =============================================================================
# STARTING GUESSES: A TIE LINE FROM PHASE 1 TO EACH CORNER
# =============================================================================

def corner_guesses(PA1, T):
    """For this PA1, guess a tie line from phase 1 to each corner of the composition triangle:
    phase 2 starts at all A (1, 0), all B (0, 1), or all vacancy (0, 0).
    Phase 1 starts at (PA1, PB1) for each PB1 in PB1_GUESSES; muA0, muB0, lam0 start at
    phase 1's own values. That is 3 corners x len(PB1_GUESSES) guesses."""
    d = CORNER_NUDGE
    corners = [(1 - 2 * d, d), (d, 1 - 2 * d), (d, d)]          # all A, all B, all vacancy
    out = []
    for frac in PB1_GUESSES:
        pB1 = frac * (1 - PA1)
        b1 = np.log(pB1 / (1 - PA1 - pB1))
        a1, _ = phase1_ab(PA1, b1)
        for pA2, pB2 in corners:
            a2, b2 = ab_from(pA2, pB2)
            out.append(np.array([b1, a2, b2, mu_A(a1, b1, T), mu_B(a1, b1, T), lam(a1, b1, T)]))
    return out


# =============================================================================
# CHECKS
# =============================================================================

def well_bottom(muA0, muB0, a, b, T, steps=100):
    """Bottom of the well of f - plane near (a, b): Newton on muA(a, b) = muA0, muB(a, b) = muB0."""
    for _ in range(steps):
        pA, pB, _, _ = densities(a, b)
        FA, FB = mu_A(a, b, T) - muA0, mu_B(a, b, T) - muB0
        if abs(FA) + abs(FB) < 1e-12:
            break
        dAa, dAb, dBb = pA * (1 - pA), -pA * pB, pB * (1 - pB)
        J = np.array([[-4 * (eAA * dAa + eAB * dAb) + T, -4 * (eAA * dAb + eAB * dBb)],
                      [-4 * (eAB * dAa + eBB * dAb), -4 * (eAB * dAb + eBB * dBb) + T]])
        try:
            step = -np.linalg.solve(J, [FA, FB])
        except np.linalg.LinAlgError:
            break
        if np.abs(step).max() > 5:
            step *= 5 / np.abs(step).max()
        a, b = a + step[0], b + step[1]
    return a, b


def plane_below_f(sol, T):
    """True if the plane lam0 + muA0 pA + muB0 pB never cuts f.
    Every well of f - plane is located (grid minima, then refined exactly with Newton);
    at a well bottom f - plane = lambda(well) - lam0, which must not be negative.
    (A plain grid check misses shallow wells, e.g. a third liquid only 1e-4 below the plane.)"""
    muA0, muB0, lam0 = sol[4], sol[5], sol[6]
    g = (np.arange(CHECK_GRID_N) + 0.5) / CHECK_GRID_N
    A, B = np.meshgrid(g, g, indexing="ij")
    inside = A + B < 1 - 0.5 / CHECK_GRID_N
    D = np.where(inside, free_energy(A, B, T) - (lam0 + muA0 * A + muB0 * B), np.inf)
    if D[inside].min() < -1e-6:
        return False
    P = np.pad(D, 1, constant_values=np.inf)
    is_min = np.ones_like(D, dtype=bool)
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            if di or dj:
                is_min &= D <= P[1 + di:1 + di + D.shape[0], 1 + dj:1 + dj + D.shape[1]]
    is_min &= inside
    for i, j in zip(*np.nonzero(is_min)):
        a, b = well_bottom(muA0, muB0, *ab_from(A[i, j], B[i, j]), T)
        if abs(mu_A(a, b, T) - muA0) + abs(mu_B(a, b, T) - muB0) < 1e-9 and lam(a, b, T) < lam0 - 1e-9:
            return False
    return True


def is_valid(y, PA1, T):
    if not np.all(np.isfinite(y)) or np.max(np.abs(residuals(y, PA1, T))) > TOL:
        return False
    sol = unpack(y, PA1)
    if np.hypot(sol[0] - sol[2], sol[1] - sol[3]) < 1e-4:         # phase 2 collapsed onto phase 1
        return False
    return plane_below_f(sol, T)


# =============================================================================
# SWEEP OVER PA1
# =============================================================================

def two_phase_binodal(T):
    """All tie lines found at temperature T: array of rows (PA1, PB1, PA2, PB2, muA0, muB0, lam0)."""
    found, previous = [], []
    for PA1 in PA1_VALUES:
        guesses = corner_guesses(PA1, T) + (previous if USE_PREVIOUS else [])
        kept, kept_y = [], []
        for guess in guesses:
            y = root(residuals, guess, args=(PA1, T), method="hybr", options={"xtol": 1e-13}).x
            if not is_valid(y, PA1, T):          # rejects: no convergence, phase 2 = phase 1, plane cuts f
                continue
            s = unpack(y, PA1)
            if any(np.allclose(s[:4], t[:4], atol=1e-6) for t in kept):
                continue                         # same tie line found from another guess
            kept.append(s)
            kept_y.append(y)
        found += kept
        previous = kept_y
    return np.array(found).reshape(-1, 7)


# =============================================================================
# PLOT  (ternary style: A bottom-left, B bottom-right, vacancy on top)
# =============================================================================

SQ3 = np.sqrt(3) / 2


def to_xy(pA, pB):
    pv = 1 - np.asarray(pA) - np.asarray(pB)
    return np.asarray(pB) + 0.5 * pv, SQ3 * pv


def draw_frame(ax, ticks=False, corner_size=12):
    ax.plot([0, 1, 0.5, 0], [0, 0, SQ3, 0], color="#191919", lw=1.0, zorder=1)
    for g in np.arange(0.2, 1.0, 0.2):
        for p1, p2 in [((1 - g, g), (0, g)), ((1 - g, 0), (0, 1 - g)), ((g, 1 - g), (g, 0))]:
            ax.plot(*zip(to_xy(*p1), to_xy(*p2)), color="#e3e3e3", lw=0.6, zorder=0)
        if ticks:
            ax.text(g, -0.03, f"{g:.1f}", ha="center", va="top", fontsize=8, color="#555")
            x, y = to_xy(1 - g, 0)
            ax.text(x - 0.03, y, f"{g:.1f}", ha="right", va="center", fontsize=8, color="#555")
            x, y = to_xy(0, 1 - g)
            ax.text(x + 0.03, y, f"{g:.1f}", ha="left", va="center", fontsize=8, color="#555")
    ax.text(-0.04, -0.04, "A", ha="right", va="top", fontsize=corner_size, color="#c44e52", weight="bold")
    ax.text(1.04, -0.04, "B", ha="left", va="top", fontsize=corner_size, color="#3b7bb5", weight="bold")
    ax.text(0.5, SQ3 + 0.04, "v", ha="center", va="bottom", fontsize=corner_size, color="#8a8a8a", weight="bold")
    ax.set_xlim(-0.14, 1.14); ax.set_ylim(-0.16, SQ3 + 0.12)
    ax.set_aspect("equal"); ax.set_axis_off()


def draw_binodal_points(ax, sols, colour="#d1495b", ms=3):
    """Plot both ends of every tie line found, (PA1, PB1) and (PA2, PB2), and the line joining them."""
    if len(sols) == 0:
        ax.text(0.5, 0.52, "no two-phase\npoints found", ha="center", va="center", fontsize=9, color="#666")
        return
    X1, Y1 = to_xy(sols[:, 0], sols[:, 1])
    X2, Y2 = to_xy(sols[:, 2], sols[:, 3])
    segments = np.stack([np.column_stack([X1, Y1]), np.column_stack([X2, Y2])], axis=1)
    ax.add_collection(LineCollection(segments, colors="#191919", linewidths=0.4, alpha=0.35, zorder=2))
    ax.plot(np.r_[X1, X2], np.r_[Y1, Y2], ".", ms=ms, color=colour, zorder=3)


def plot_ternary(results):
    temps = list(results)
    n = len(temps) + 1
    ncols = 5
    nrows = int(np.ceil(n / ncols))
    fig, axs = plt.subplots(nrows, ncols, figsize=(3.3 * ncols, 3.0 * nrows))
    axs = np.atleast_1d(axs).ravel()
    for ax, T in zip(axs, temps):
        draw_frame(ax, corner_size=10)
        draw_binodal_points(ax, results[T])
        ax.set_title(f"T = {T:g}", fontsize=11)
    draw_overlay(axs[len(temps)], results, small=True)
    for ax in axs[n:]:
        ax.set_axis_off()
    handles = [plt.Line2D([], [], marker=".", ls="", ms=10, color="#d1495b",
                          label="binodal: (PA1, PB1) and (PA2, PB2)"),
               plt.Line2D([], [], color="#191919", lw=0.8, alpha=0.5, label="line joining each pair (tie line)")]
    fig.legend(handles=handles, loc="upper right", frameon=False, fontsize=10)
    fig.suptitle(rf"Mean-field two-phase binodal: $\epsilon_{{AA}}={eAA:g},\ \epsilon_{{BB}}={eBB:g},\ \epsilon_{{AB}}={eAB:g}$",
                 x=0.01, ha="left", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(OUTPUT_GRID_PNG, dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8.5, 7.5))
    draw_overlay(ax, results, small=False)
    fig.suptitle(rf"Two-phase binodal, all temperatures: $\epsilon_{{AA}}={eAA:g},\ \epsilon_{{BB}}={eBB:g},\ \epsilon_{{AB}}={eAB:g}$",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig(OUTPUT_OVERLAY_PNG, dpi=160)
    plt.close(fig)


def draw_overlay(ax, results, small):
    draw_frame(ax, ticks=not small, corner_size=10 if small else 14)
    temps = [T for T in results if len(results[T])]
    if temps:
        cmap = plt.get_cmap("viridis")
        norm = plt.Normalize(min(temps), max(temps))
        for T in temps:
            s = results[T]
            X, Y = to_xy(np.r_[s[:, 0], s[:, 2]], np.r_[s[:, 1], s[:, 3]])
            ax.plot(X, Y, ".", ms=2 if small else 3, color=cmap(norm(T)), zorder=2)
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        plt.colorbar(sm, ax=ax, shrink=0.7, label="T")
    if small:
        ax.set_title("all T overlaid", fontsize=11)
    else:
        ax.text(0.5, -0.1, r"$x_B$  (A–B edge)", ha="center", va="top", fontsize=11)
        ax.text(0.08, 0.5, r"$x_v$  (A–v edge)", ha="center", va="center", rotation=60, fontsize=11)
        ax.text(0.94, 0.5, r"$x_v$  (B–v edge)", ha="center", va="center", rotation=-60, fontsize=11)


# =============================================================================
# MAIN
# =============================================================================

def main():
    print(f"eAA = {eAA}, eAB = {eAB}, eBB = {eBB}")
    results, rows = {}, []
    for T in TEMPERATURES:
        sols = two_phase_binodal(T)
        results[T] = sols
        print(f"T = {T:<5g} {len(sols):5d} tie lines found")
        rows += [(T, *s) for s in sols]
    np.savetxt(OUTPUT_CSV, np.array(rows).reshape(-1, 8), delimiter=",",
               header="T,PA1,PB1,PA2,PB2,muA0,muB0,lambda0", comments="", fmt="%.10g")
    plot_ternary(results)
    print(f"\nSaved {OUTPUT_CSV}, {OUTPUT_GRID_PNG}, {OUTPUT_OVERLAY_PNG}")


if __name__ == "__main__":
    main()