"""
ABv lattice-gas Monte Carlo: two species (A, B) plus vacancies on a 2D square lattice.

Encoding: each site stores two Ising variables (t, s), each +1 or -1.
    s = -1           -> vacancy  (the t label is irrelevant)
    s = +1, t = +1   -> A
    s = +1, t = -1   -> B
Occupations (projectors):
    nA = (1 + t)(1 + s) / 4
    nB = (1 - t)(1 + s) / 4

Hamiltonian (eps > 0 means attraction):
    H = - sum_<ij> [ eAA nA_i nA_j + eBB nB_i nB_j + eAB (nA_i nB_j + nB_i nA_j) ]
Bonds touching a vacancy cost zero energy.

Ensemble: canonical (N_A, N_B, N_vac fixed).
Moves:    swap the full (t, s) of two sites chosen anywhere on the lattice
          (nonlocal Kawasaki swaps). Correct for equilibrium; not physical dynamics.

Lattice storage: two L x L arrays, t[x, y] and s[x, y].
Neighbors: computed on the fly with periodic wrap-around.

Usage:
    python abv_mc.py
Runs a parameter sweep over TEMPERATURES x ENERGY_SETS x COMPOSITIONS (see
PARAMETERS below), in parallel over N_WORKERS processes. Outputs go to ./export/:
    export/<energy set>/<composition>/   per-set plots, final snapshots, data.npz
    export/compare_*.png                 comparisons across all sets
"""

import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from numba import njit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import animation
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch


# =============================================================================
# 1. PARAMETERS  --  edit these
# =============================================================================

@dataclass
class Params:
    # Lattice
    L: int = 128                 # lattice is L x L, N = L^2 sites

    # Interaction energies (units of J, k_B = 1). Positive = attractive.
    eAA: float = 2.0
    eAB: float = 1.0
    eBB: float = 1.0

    # Composition (vacancy fraction = 1 - frac_A - frac_B)
    frac_A: float = 0.4
    frac_B: float = 0.4

    # Monte Carlo
    T: float = 0.5               # temperature (units of J / k_B)
    n_sweeps: int = 20000        # 1 sweep = N attempted swaps
    save_interval: int = 20000   # save a snapshot every this many sweeps
    check_interval: int = 1000   # recompute full energy every this many sweeps
    seed: int = 0
    verbose: bool = True         # print a line per run

    # Output
    output_prefix: str = "abv"


# All outputs (PNGs, videos) go here.
SCRIPT_DIR = Path(__file__).resolve().parent
EXPORT_DIR = SCRIPT_DIR / "export"

# ---- Sweep ------------------------------------------------------------------
TEMPERATURES = [round(T, 2) for T in np.arange(0.1, 1.5 + 1e-9, 0.1)]

# Interaction energies in units of J, given as (eAA, eBB, eAB).
ENERGY_SETS = [
    (1, 1, 1),
    (2, 1, 1),
    (3, 1, 1),
    (1, 2, 1),
    (2, 2, 1),
    (3, 2, 1),
    (1, 1, 2),
]

# Starting composition as (A, B, vacancy) percentages. Each triple is normalized
# by its sum, so (33, 33, 33) means exactly 1/3 each.
COMPOSITIONS = [
    (40, 40, 20),
    (33, 33, 33),
    (20, 20, 60),
    (10, 10, 80),
]

SAVE_MOVIES = False                         # movies are slow and large; off for sweeps
SAVE_SNAPSHOTS = False                      # one PNG per run (final_vs_T.png has them all)
N_WORKERS = max(1, (os.cpu_count() or 2) - 3)  # parallel processes

# Colors for the plots and video: vacancy, A, B.
COLOR_VAC = "#e8e8e8"
COLOR_A = "#d1495b"
COLOR_B = "#2e86ab"

# Shared plot style.
plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#444444",
    "axes.linewidth": 0.8,
    "xtick.color": "#444444",
    "ytick.color": "#444444",
    "xtick.direction": "out",
    "ytick.direction": "out",
    "legend.frameon": False,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
})
TEMP_CMAP = plt.cm.viridis   # temperature -> color, shared by all line plots
# Fixed categorical order for comparing energy sets (colorblind-checked order).
SET_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600",
              "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
SET_MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]

# Physical type labels (used for the "same type?" check and for plotting).
VAC, TYPE_A, TYPE_B = 0, 1, 2


# =============================================================================
# 2. SITE AND BOND FUNCTIONS
# =============================================================================

@njit(cache=True)
def occupations(t, s):
    """Return (nA, nB) for one site from its (t, s) values. Each is 0 or 1."""
    nA = (1 + t) * (1 + s) // 4
    nB = (1 - t) * (1 + s) // 4
    return nA, nB


@njit(cache=True)
def phys_type(t, s):
    """Physical type of a site: VAC (0), TYPE_A (1) or TYPE_B (2).
    Vacancies count as the same type whatever their t label."""
    if s == -1:
        return VAC
    if t == 1:
        return TYPE_A
    return TYPE_B


@njit(cache=True)
def bond_energy(t1, s1, t2, s2, eAA, eAB, eBB):
    """Energy of one nearest-neighbor bond, from the projector formula."""
    nA1, nB1 = occupations(t1, s1)
    nA2, nB2 = occupations(t2, s2)
    return -(eAA * nA1 * nA2
             + eBB * nB1 * nB2
             + eAB * (nA1 * nB2 + nB1 * nA2))


@njit(cache=True)
def neighbors(x, y, L):
    """The four nearest neighbors of (x, y) with periodic boundaries:
    right, left, down, up."""
    return (((x + 1) % L, y),
            ((x - 1 + L) % L, y),
            (x, (y + 1) % L),
            (x, (y - 1 + L) % L))


# =============================================================================
# 3. ENERGY FUNCTIONS
# =============================================================================

@njit(cache=True)
def total_energy(t, s, eAA, eAB, eBB):
    """Total energy of the lattice. Each bond is counted once by taking only
    the right and down neighbor of every site."""
    L = t.shape[0]
    E = 0.0
    for x in range(L):
        for y in range(L):
            xr = (x + 1) % L
            yd = (y + 1) % L
            E += bond_energy(t[x, y], s[x, y], t[xr, y], s[xr, y], eAA, eAB, eBB)
            E += bond_energy(t[x, y], s[x, y], t[x, yd], s[x, yd], eAA, eAB, eBB)
    return E


@njit(cache=True)
def delta_U(xi, yi, xj, yj, t, s, eAA, eAB, eBB):
    """Energy change if sites i and j swap their (t, s), computed WITHOUT
    performing the swap.

    For each neighbor k of i: bond energy with i's new state minus old state.
    Same for j. The partner site is skipped: the i-j bond has the same two
    states at its ends before and after the swap, so its change is zero.
    This also handles i, j adjacent across the periodic boundary.
    """
    L = t.shape[0]
    ti, si = t[xi, yi], s[xi, yi]
    tj, sj = t[xj, yj], s[xj, yj]
    dU = 0.0

    # Site i: goes from (ti, si) to (tj, sj)
    for (kx, ky) in neighbors(xi, yi, L):
        if kx == xj and ky == yj:
            continue
        tk, sk = t[kx, ky], s[kx, ky]
        dU += (bond_energy(tj, sj, tk, sk, eAA, eAB, eBB)
               - bond_energy(ti, si, tk, sk, eAA, eAB, eBB))

    # Site j: goes from (tj, sj) to (ti, si)
    for (kx, ky) in neighbors(xj, yj, L):
        if kx == xi and ky == yi:
            continue
        tk, sk = t[kx, ky], s[kx, ky]
        dU += (bond_energy(ti, si, tk, sk, eAA, eAB, eBB)
               - bond_energy(tj, sj, tk, sk, eAA, eAB, eBB))

    return dU


# =============================================================================
# 4. MONTE CARLO FUNCTIONS
# =============================================================================

@njit(cache=True)
def seed_numba_rng(seed):
    """Numba has its own random generator; seed it from inside a jitted function."""
    np.random.seed(seed)


@njit(cache=True)
def swap_sites(xi, yi, xj, yj, t, s):
    """Swap the full (t, s) of two sites."""
    t[xi, yi], t[xj, yj] = t[xj, yj], t[xi, yi]
    s[xi, yi], s[xj, yj] = s[xj, yj], s[xi, yi]


@njit(cache=True)
def metropolis_accept(dU, T):
    """Metropolis rule: accept with probability min(1, exp(-dU/T))."""
    if dU <= 0.0:
        return True
    return np.random.random() < np.exp(-dU / T)


@njit(cache=True)
def mc_sweep(t, s, T, eAA, eAB, eBB):
    """One sweep = N attempted swaps (skipped same-type pairs still count).
    Returns (energy change over the sweep, accepted moves, proposed moves)."""
    L = t.shape[0]
    N = L * L
    dE_sweep = 0.0
    n_accepted = 0
    n_proposed = 0

    for _ in range(N):
        xi = np.random.randint(0, L)
        yi = np.random.randint(0, L)
        xj = np.random.randint(0, L)
        yj = np.random.randint(0, L)

        # Same physical type (includes i == j): nothing would change. Skip.
        if phys_type(t[xi, yi], s[xi, yi]) == phys_type(t[xj, yj], s[xj, yj]):
            continue

        n_proposed += 1
        dU = delta_U(xi, yi, xj, yj, t, s, eAA, eAB, eBB)

        if metropolis_accept(dU, T):
            swap_sites(xi, yi, xj, yj, t, s)
            dE_sweep += dU
            n_accepted += 1

    return dE_sweep, n_accepted, n_proposed


# =============================================================================
# 5. SETUP AND BOOKKEEPING
# =============================================================================

def species_counts_from_fractions(p):
    """Exact integer counts (N_A, N_B, N_vac_tplus, N_vac_tminus)."""
    N = p.L * p.L
    N_A = int(round(p.frac_A * N))
    N_B = int(round(p.frac_B * N))
    N_vac = N - N_A - N_B
    if N_vac < 0:
        raise ValueError("frac_A + frac_B must be <= 1")
    N_vac_tplus = N_vac // 2
    N_vac_tminus = N_vac - N_vac_tplus
    return N_A, N_B, N_vac_tplus, N_vac_tminus


def initialize_lattice(p, rng):
    """Random lattice with exactly the requested counts. Returns (t, s)."""
    N_A, N_B, N_vp, N_vm = species_counts_from_fractions(p)
    t_list = np.array([1] * N_A + [-1] * N_B + [1] * N_vp + [-1] * N_vm, dtype=np.int64)
    s_list = np.array([1] * N_A + [1] * N_B + [-1] * (N_vp + N_vm), dtype=np.int64)
    order = rng.permutation(p.L * p.L)
    t = t_list[order].reshape(p.L, p.L).copy()
    s = s_list[order].reshape(p.L, p.L).copy()
    return t, s


def count_species(t, s):
    """Return (N_A, N_B, N_vac) of the current lattice."""
    N_A = int(np.sum((s == 1) & (t == 1)))
    N_B = int(np.sum((s == 1) & (t == -1)))
    N_vac = int(np.sum(s == -1))
    return N_A, N_B, N_vac


def physical_config(t, s):
    """Lattice of physical types (0 = vacancy, 1 = A, 2 = B) for saving/plotting."""
    return np.where(s == -1, VAC, np.where(t == 1, TYPE_A, TYPE_B)).astype(np.int8)


def check_energy(t, s, E_running, p, sweep):
    """Recompute the total energy from scratch and compare with the running total."""
    E_full = total_energy(t, s, p.eAA, p.eAB, p.eBB)
    if abs(E_full - E_running) > 1e-6 * max(1.0, abs(E_full)):
        raise RuntimeError(f"Energy drift at sweep {sweep}: "
                           f"running {E_running}, recomputed {E_full}")


# =============================================================================
# 6. TEST
# =============================================================================

def test_delta_U(p=None, n_random=500, seed=123):
    """Check delta_U against full-lattice energy differences for:
       - adjacent pairs in the interior,
       - adjacent pairs across the periodic boundary (x and y),
       - random pairs anywhere."""
    p = p or Params()
    rng = np.random.default_rng(seed)
    t, s = initialize_lattice(p, rng)
    L = p.L

    pairs = [
        ((5, 5), (6, 5)), ((5, 5), (5, 6)),          # interior neighbors
        ((0, 7), (L - 1, 7)), ((L - 1, 7), (0, 7)),  # across boundary in x
        ((3, 0), (3, L - 1)), ((3, L - 1), (3, 0)),  # across boundary in y
    ]
    for _ in range(n_random):
        pairs.append((tuple(rng.integers(0, L, 2)), tuple(rng.integers(0, L, 2))))

    n_checked = 0
    for (xi, yi), (xj, yj) in pairs:
        # Make sure the forced boundary pairs actually involve different types,
        # so the test is not trivial.
        if phys_type(t[xi, yi], s[xi, yi]) == phys_type(t[xj, yj], s[xj, yj]):
            continue
        E_before = total_energy(t, s, p.eAA, p.eAB, p.eBB)
        dU = delta_U(xi, yi, xj, yj, t, s, p.eAA, p.eAB, p.eBB)
        swap_sites(xi, yi, xj, yj, t, s)
        E_after = total_energy(t, s, p.eAA, p.eAB, p.eBB)
        swap_sites(xi, yi, xj, yj, t, s)  # restore
        assert abs((E_after - E_before) - dU) < 1e-9, \
            f"delta_U mismatch for {(xi, yi)} <-> {(xj, yj)}: {dU} vs {E_after - E_before}"
        n_checked += 1

    # Also force adjacent pairs of different types, including across the boundary.
    n_adjacent = 0
    for _ in range(2000):
        xi, yi = rng.integers(0, L, 2)
        (xj, yj) = neighbors(xi, yi, L)[rng.integers(0, 4)]
        if phys_type(t[xi, yi], s[xi, yi]) == phys_type(t[xj, yj], s[xj, yj]):
            continue
        E_before = total_energy(t, s, p.eAA, p.eAB, p.eBB)
        dU = delta_U(xi, yi, xj, yj, t, s, p.eAA, p.eAB, p.eBB)
        swap_sites(xi, yi, xj, yj, t, s)
        E_after = total_energy(t, s, p.eAA, p.eAB, p.eBB)
        swap_sites(xi, yi, xj, yj, t, s)
        assert abs((E_after - E_before) - dU) < 1e-9, \
            f"delta_U mismatch for adjacent {(xi, yi)} <-> {(xj, yj)}"
        n_adjacent += 1

    print(f"test_delta_U passed: {n_checked} general pairs, {n_adjacent} adjacent pairs")


# =============================================================================
# 7. RUN
# =============================================================================

def run_simulation(p):
    """Run one simulation. Returns a dict with energies, acceptance rates,
    snapshots and the sweeps at which they were saved."""
    rng = np.random.default_rng(p.seed)
    seed_numba_rng(p.seed)

    t, s = initialize_lattice(p, rng)
    counts_start = count_species(t, s)
    N = p.L * p.L

    E = total_energy(t, s, p.eAA, p.eAB, p.eBB)
    energies = [E / N]
    acceptance = []
    snapshots = [physical_config(t, s)]
    snapshot_sweeps = [0]

    t0 = time.time()
    for sweep in range(1, p.n_sweeps + 1):
        dE, n_acc, n_prop = mc_sweep(t, s, p.T, p.eAA, p.eAB, p.eBB)
        E += dE
        energies.append(E / N)
        acceptance.append(n_acc / max(n_prop, 1))

        if sweep % p.check_interval == 0:
            check_energy(t, s, E, p, sweep)
        if sweep % p.save_interval == 0:
            snapshots.append(physical_config(t, s))
            snapshot_sweeps.append(sweep)

    elapsed = time.time() - t0
    assert count_species(t, s) == counts_start, "particle numbers changed!"

    if p.verbose:
        print(f"T = {p.T}: {p.n_sweeps} sweeps in {elapsed:.1f} s, "
              f"final E/N = {energies[-1]:.4f}, "
              f"mean acceptance = {np.mean(acceptance):.3f}, "
              f"counts (A, B, vac) = {counts_start}")

    return {
        "params": p,
        "energies": np.array(energies),
        "acceptance": np.array(acceptance),
        "snapshots": np.array(snapshots),
        "snapshot_sweeps": np.array(snapshot_sweeps),
        "t": t,
        "s": s,
        "elapsed": elapsed,
    }


def run_job(p):
    """Worker for the parallel sweep: run one simulation and return only what the
    plots need (keeps inter-process traffic small)."""
    res = run_simulation(p)
    return {
        "params": p,
        "energies": res["energies"],
        "acceptance_mean": float(np.mean(res["acceptance"])),
        "snapshots": res["snapshots"][[0, -1]],
        "snapshot_sweeps": res["snapshot_sweeps"][[0, -1]],
        "elapsed": res["elapsed"],
    }


def heat_capacity(res):
    """Heat capacity per site from energy fluctuations over the second half:
    C/N = N Var(E/N) / T^2   (k_B = 1)."""
    p = res["params"]
    E = res["energies"]
    tail = E[len(E) // 2:]
    return p.L * p.L * tail.var() / p.T ** 2


# =============================================================================
# 8. PLOTTING AND VIDEO
# =============================================================================

def type_colormap():
    return ListedColormap([COLOR_VAC, COLOR_A, COLOR_B])


def type_legend_handles():
    return [Patch(color=COLOR_A, label="A"),
            Patch(color=COLOR_B, label="B"),
            Patch(facecolor=COLOR_VAC, edgecolor="#999999", label="vacancy")]


def temperature_colors(results_list):
    """Color for each run from its temperature, plus the matching normalization."""
    Ts = np.array([res["params"].T for res in results_list])
    norm = matplotlib.colors.Normalize(vmin=Ts.min(), vmax=Ts.max())
    return [TEMP_CMAP(0.92 * norm(T)) for T in Ts], norm


def fmt_num(x):
    """1.0 -> '1', 0.5 -> '0.5'."""
    return f"{x:g}"


def energy_label(p):
    return (rf"$\epsilon_{{AA}}={fmt_num(p.eAA)},\ \epsilon_{{BB}}={fmt_num(p.eBB)},"
            rf"\ \epsilon_{{AB}}={fmt_num(p.eAB)}$")


def composition_label(p):
    xv = 1 - p.frac_A - p.frac_B
    return f"A:B:v = {100 * p.frac_A:.0f}:{100 * p.frac_B:.0f}:{100 * xv:.0f}"


def run_label(p):
    return f"{energy_label(p)}   {composition_label(p)}   L = {p.L}"


def plot_energy(results_list, filename, logx=False):
    """Energy per site vs sweeps for every run, colored by temperature."""
    fig, ax = plt.subplots(figsize=(7.5, 4.5), layout="constrained")
    colors, norm = temperature_colors(results_list)
    for res, c in zip(results_list, colors):
        sweeps = np.arange(len(res["energies"]))
        if logx:   # sweep 0 cannot be shown on a log axis
            ax.plot(sweeps[1:], res["energies"][1:], lw=1.0, color=c)
        else:
            ax.plot(sweeps, res["energies"], lw=1.0, color=c)

    p = results_list[0]["params"]
    if logx:
        ax.set_xscale("log")
        ax.set_xlim(1, p.n_sweeps)
    else:
        ax.set_xlim(0, p.n_sweeps)
    ax.set_xlabel("Monte Carlo sweep" + ("  (log scale)" if logx else ""))
    ax.set_ylabel(r"energy per site  $E/N$  [$J$]")
    ax.set_title(f"Energy relaxation\n{run_label(p)}", loc="left")
    ax.grid(axis="y", color="#e0e0e0", lw=0.6)

    sm = plt.cm.ScalarMappable(norm=matplotlib.colors.Normalize(norm.vmin, norm.vmin
                               + (norm.vmax - norm.vmin) / 0.92), cmap=TEMP_CMAP)
    cbar = fig.colorbar(sm, ax=ax, pad=0.02, aspect=30)
    cbar.set_label(r"temperature  $T$  [$J/k_B$]")
    cbar.ax.set_ylim(norm.vmin, norm.vmax)
    cbar.outline.set_visible(False)
    fig.savefig(filename)
    plt.close(fig)
    return filename


def plot_energy_vs_T(results_list, filename):
    """Mean energy per site over the second half of each run vs temperature.
    Bars show the standard deviation of E/N over that window (fluctuation size,
    not a statistical error)."""
    Ts, means, stds = [], [], []
    for res in results_list:
        E = res["energies"]
        tail = E[len(E) // 2:]
        Ts.append(res["params"].T)
        means.append(tail.mean())
        stds.append(tail.std())

    p = results_list[0]["params"]
    fig, ax = plt.subplots(figsize=(6, 4.2), layout="constrained")
    ax.errorbar(Ts, means, yerr=stds, color="#2e86ab", lw=2, marker="o", ms=6,
                mec="white", mew=1.2, capsize=3, elinewidth=1)
    ax.set_xlabel(r"temperature  $T$  [$J/k_B$]")
    ax.set_ylabel(r"$\langle E/N \rangle$  [$J$]")
    ax.set_title(f"Mean energy over last {p.n_sweeps // 2} sweeps\n{run_label(p)}",
                 loc="left")
    ax.grid(color="#e0e0e0", lw=0.6)
    fig.savefig(filename)
    plt.close(fig)
    return filename


def plot_heat_capacity(results_list, filename):
    """Heat capacity per site vs temperature, from energy fluctuations."""
    Ts = [res["params"].T for res in results_list]
    C = [heat_capacity(res) for res in results_list]
    p = results_list[0]["params"]
    fig, ax = plt.subplots(figsize=(6, 4.2), layout="constrained")
    ax.plot(Ts, C, color="#d1495b", lw=2, marker="o", ms=6, mec="white", mew=1.2)
    ax.set_xlabel(r"temperature  $T$  [$J/k_B$]")
    ax.set_ylabel(r"$C/N = N\,\mathrm{Var}(E/N)\,/\,T^2$  [$k_B$]")
    ax.set_title(f"Heat capacity (last {p.n_sweeps // 2} sweeps)\n{run_label(p)}",
                 loc="left")
    ax.set_ylim(bottom=0)
    ax.grid(color="#e0e0e0", lw=0.6)
    fig.savefig(filename)
    plt.close(fig)
    return filename


def plot_snapshot(config, title, filename):
    """Single configuration image."""
    fig, ax = plt.subplots(figsize=(5, 5.3))
    ax.imshow(config.T, origin="lower", cmap=type_colormap(), vmin=0, vmax=2,
              interpolation="nearest")
    ax.set_title(title)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("#999999")
    ax.legend(handles=type_legend_handles(), loc="upper center",
              bbox_to_anchor=(0.5, -0.02), ncol=3, frameon=False)
    fig.tight_layout()
    fig.savefig(filename, dpi=150)
    plt.close(fig)
    return filename


def make_movie(res, filename_base, fps=10):
    """Animate saved snapshots. MP4 if ffmpeg is available, otherwise GIF."""
    p = res["params"]
    snaps, sweeps = res["snapshots"], res["snapshot_sweeps"]

    fig, ax = plt.subplots(figsize=(5, 5.4))
    im = ax.imshow(snaps[0].T, origin="lower", cmap=type_colormap(), vmin=0, vmax=2,
                   interpolation="nearest")
    ax.set_xticks([])
    ax.set_yticks([])
    title = ax.set_title(f"T = {p.T},  sweep 0")
    ax.legend(handles=type_legend_handles(), loc="upper center",
              bbox_to_anchor=(0.5, -0.02), ncol=3, frameon=False)
    fig.tight_layout()

    def update(frame):
        im.set_data(snaps[frame].T)
        title.set_text(f"T = {p.T},  sweep {sweeps[frame]}")
        return im, title

    anim = animation.FuncAnimation(fig, update, frames=len(snaps), blit=False)

    if animation.writers.is_available("ffmpeg"):
        filename = filename_base + ".mp4"
        anim.save(filename, writer=animation.FFMpegWriter(fps=fps))
    else:
        filename = filename_base + ".gif"
        anim.save(filename, writer=animation.PillowWriter(fps=fps))
    plt.close(fig)
    return filename


def plot_final_series(results_list, filename):
    """Final configurations for all temperatures side by side, one shared legend."""
    n = len(results_list)
    ncols = min(n, 5)
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(2.6 * ncols, 2.8 * nrows + 0.9),
                             squeeze=False, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.04, h_pad=0.06, wspace=0.02, hspace=0.02)
    for ax in axes.flat[n:]:
        ax.axis("off")
    for ax, res in zip(axes.flat, results_list):
        ax.imshow(res["snapshots"][-1].T, origin="lower", cmap=type_colormap(),
                  vmin=0, vmax=2, interpolation="nearest")
        ax.set_title(f"$T = {res['params'].T:.1f}$", pad=4)
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color("#999999")
            spine.set_linewidth(0.6)
    p = results_list[0]["params"]
    fig.suptitle(f"Final configurations after {p.n_sweeps} sweeps\n{run_label(p)}",
                 fontsize=12)
    fig.legend(handles=type_legend_handles(), loc="outside lower center", ncol=3,
               frameon=False)
    fig.savefig(filename, dpi=150)
    plt.close(fig)
    return filename


def plot_compare_vs_T(groups, quantity, filename):
    """One panel per composition; one line per energy set.
    quantity: 'energy' (mean E/N over the second half) or 'heat_capacity'."""
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), layout="constrained",
                             sharex=True, squeeze=False)
    for ax, comp in zip(axes.flat, COMPOSITIONS):
        for k, eset in enumerate(ENERGY_SETS):
            results_list = groups[(eset, comp)]
            Ts = [res["params"].T for res in results_list]
            if quantity == "energy":
                y = [res["energies"][len(res["energies"]) // 2:].mean()
                     for res in results_list]
            else:
                y = [heat_capacity(res) for res in results_list]
            ax.plot(Ts, y, color=SET_COLORS[k], marker=SET_MARKERS[k], ms=5,
                    mec="white", mew=0.8, lw=1.6,
                    label=energy_label(results_list[0]["params"]))
        ax.set_title(composition_label(results_list[0]["params"]), loc="left")
        ax.grid(color="#e0e0e0", lw=0.6)
        if quantity == "heat_capacity":
            ax.set_ylim(bottom=0)
    for ax in axes[-1]:
        ax.set_xlabel(r"temperature  $T$  [$J/k_B$]")
    ylabel = (r"$\langle E/N \rangle$  [$J$]" if quantity == "energy"
              else r"$C/N$  [$k_B$]")
    for ax in axes[:, 0]:
        ax.set_ylabel(ylabel)
    title = ("Mean energy per site" if quantity == "energy"
             else "Heat capacity per site (from energy fluctuations)")
    p = results_list[0]["params"]
    fig.suptitle(f"{title} vs temperature  (L = {p.L}, last {p.n_sweeps // 2} of "
                 f"{p.n_sweeps} sweeps)", fontsize=13)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=4, fontsize=10)
    fig.savefig(filename)
    plt.close(fig)
    return filename


def plot_compare_snapshots(groups, comp, filename):
    """Final snapshots for one composition: rows = energy sets, columns = T."""
    nrows, ncols = len(ENERGY_SETS), len(TEMPERATURES)
    fig, axes = plt.subplots(nrows, ncols, figsize=(1.15 * ncols + 1.6, 1.2 * nrows + 1.0),
                             squeeze=False, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.01, h_pad=0.01, wspace=0.01, hspace=0.01)
    for i, eset in enumerate(ENERGY_SETS):
        for j, res in enumerate(groups[(eset, comp)]):
            ax = axes[i, j]
            ax.imshow(res["snapshots"][-1].T, origin="lower", cmap=type_colormap(),
                      vmin=0, vmax=2, interpolation="nearest")
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(True)
                spine.set_color("#999999")
                spine.set_linewidth(0.4)
            if i == 0:
                ax.set_title(f"$T={res['params'].T:.1f}$", fontsize=9, pad=3)
            if j == 0:
                q = res["params"]
                ax.set_ylabel(f"({fmt_num(q.eAA)}, {fmt_num(q.eBB)}, {fmt_num(q.eAB)})",
                              fontsize=9, rotation=0, ha="right", va="center", labelpad=4)
    p = groups[(ENERGY_SETS[0], comp)][0]["params"]
    fig.suptitle(f"Final configurations after {p.n_sweeps} sweeps   "
                 f"{composition_label(p)}   L = {p.L}\n"
                 r"rows: $(\epsilon_{AA}, \epsilon_{BB}, \epsilon_{AB})$ in units of $J$",
                 fontsize=12)
    fig.legend(handles=type_legend_handles(), loc="outside lower center", ncol=3)
    fig.savefig(filename, dpi=150)
    plt.close(fig)
    return filename


# =============================================================================
# 9. MAIN
# =============================================================================

def energy_dirname(eset):
    eAA, eBB, eAB = eset
    return f"eAA{fmt_num(eAA)}_eBB{fmt_num(eBB)}_eAB{fmt_num(eAB)}"


def composition_dirname(comp):
    a, b, v = comp
    return f"xA{a}_xB{b}_xv{v}"


def make_params(base, eset, comp, T, seed):
    eAA, eBB, eAB = eset
    total = sum(comp)
    return replace(base, eAA=float(eAA), eBB=float(eBB), eAB=float(eAB),
                   frac_A=comp[0] / total, frac_B=comp[1] / total,
                   T=T, seed=seed, verbose=False)


def save_group(results_list, eset, comp):
    """All per-set outputs for one (energy set, composition): plots, final
    snapshots and raw data."""
    out = EXPORT_DIR / energy_dirname(eset) / composition_dirname(comp)
    out.mkdir(parents=True, exist_ok=True)
    p0 = results_list[0]["params"]

    for res in results_list:
        p = res["params"]
        if SAVE_SNAPSHOTS:
            plot_snapshot(res["snapshots"][-1],
                          f"T = {p.T:.1f},  sweep {res['snapshot_sweeps'][-1]}\n"
                          f"{energy_label(p)}   {composition_label(p)}",
                          out / f"T{p.T:.2f}_final.png")
        if SAVE_MOVIES:
            make_movie(res, str(out / f"T{p.T:.2f}_movie"))

    plot_final_series(results_list, out / "final_vs_T.png")
    plot_energy(results_list, out / "energy.png")
    plot_energy(results_list, out / "energy_logx.png", logx=True)
    plot_energy_vs_T(results_list, out / "energy_vs_T.png")
    plot_heat_capacity(results_list, out / "heat_capacity.png")

    np.savez_compressed(
        out / "data.npz",
        T=np.array([r["params"].T for r in results_list]),
        energies=np.array([r["energies"] for r in results_list]),        # (n_T, n_sweeps+1), E/N
        final_configs=np.array([r["snapshots"][-1] for r in results_list]),  # 0=vac, 1=A, 2=B
        acceptance_mean=np.array([r["acceptance_mean"] for r in results_list]),
        heat_capacity=np.array([heat_capacity(r) for r in results_list]),
        eAA=p0.eAA, eBB=p0.eBB, eAB=p0.eAB,
        frac_A=p0.frac_A, frac_B=p0.frac_B, L=p0.L, n_sweeps=p0.n_sweeps,
        seeds=np.array([r["params"].seed for r in results_list]),
    )
    return out


def main(base=None):
    """Run the full sweep. `base` sets everything not swept (L, n_sweeps, ...)."""
    EXPORT_DIR.mkdir(exist_ok=True)

    base = base or Params()
    test_delta_U(base)
    test_delta_U(replace(base, eAA=1.0, eBB=2.0, eAB=3.0))   # asymmetric energies too

    # Build every job. Each run gets its own seed.
    jobs = []
    for i, eset in enumerate(ENERGY_SETS):
        for j, comp in enumerate(COMPOSITIONS):
            for k, T in enumerate(TEMPERATURES):
                seed = 10000 * i + 100 * j + k
                jobs.append(((eset, comp), make_params(base, eset, comp, T, seed)))

    n_per_group = len(TEMPERATURES)
    n_total = len(jobs)
    print(f"Sweep: {len(ENERGY_SETS)} energy sets x {len(COMPOSITIONS)} compositions x "
          f"{len(TEMPERATURES)} temperatures = {n_total} runs, "
          f"{base.n_sweeps} sweeps each, L = {base.L}, {N_WORKERS} workers")

    groups = {}
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=N_WORKERS) as pool:
        futures = {pool.submit(run_job, p): key for key, p in jobs}
        for n_done, fut in enumerate(as_completed(futures), start=1):
            key = futures[fut]
            res = fut.result()
            groups.setdefault(key, []).append(res)
            p = res["params"]
            print(f"[{n_done:3d}/{n_total}  {time.time() - t0:6.0f} s]  "
                  f"{energy_dirname(key[0])}  {composition_dirname(key[1])}  "
                  f"T = {p.T:.1f}  E/N = {res['energies'][-1]:.4f}  "
                  f"acc = {res['acceptance_mean']:.3f}", flush=True)

            # As soon as all temperatures for a set are in, write its outputs.
            if len(groups[key]) == n_per_group:
                groups[key].sort(key=lambda r: r["params"].T)
                out = save_group(groups[key], *key)
                print(f"      -> saved {out.relative_to(EXPORT_DIR.parent)}", flush=True)

    plot_compare_vs_T(groups, "energy", EXPORT_DIR / "compare_energy_vs_T.png")
    plot_compare_vs_T(groups, "heat_capacity", EXPORT_DIR / "compare_heat_capacity.png")
    for comp in COMPOSITIONS:
        plot_compare_snapshots(groups, comp,
                               EXPORT_DIR / f"compare_snapshots_{composition_dirname(comp)}.png")
    print(f"Done in {time.time() - t0:.0f} s. Comparison figures in {EXPORT_DIR}")


if __name__ == "__main__":
    main()
