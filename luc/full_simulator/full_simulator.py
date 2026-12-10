"""
Full simulator: three-state lattice gas on a periodic honeycomb lattice, sampled with
Metropolis-Hastings in the grand canonical or the canonical ensemble.

States, one per site:   0 = G (Gag),   1 = P (Gag-Pol),   2 = E (empty).

Energy, in the standard convention of luc/claude-mem/note_parameter_redundancy.md:
    H = sum over bonds V[s_i, s_j]  +  sum over sites h[s_i]
    V[G,G] = V_GG = -1 (the energy unit),  V[G,P] = V_GP,  V[P,P] = V_PP,
    every bond that touches an empty site costs 0,  h = (h_G, h_P, 0).
    Effective attractions: eps_GG = -V_GG, eps_GP = -V_GP, eps_PP = -V_PP.
    Effective chemical potentials: mu_G = -h_G, mu_P = -h_P.

The 5 parameters:
    grand canonical:  V_GP, V_PP, h_G, h_P, T   (x_G, x_P only set the random start)
    canonical:        V_GP, V_PP, x_G, x_P, T   (h_G, h_P are ignored)

Moves. Each attempt picks a move type at random with fixed probabilities:
    flip           one site changes to one of the other two states  (changes N; GC only)
    local swap     a site exchanges states with a partner at graph distance swap_d_min..swap_d_max
                   (number of bonds on the shortest path; default 1..1 = nearest neighbours)
                                                                    (conserves N; diffusion/hopping)
    nonlocal swap  two random sites exchange states                 (conserves N; equilibrium only)
1 sweep = N attempted moves, N = n_rows * n_cols. Acceptance: min(1, exp(-dE / T)).
The honeycomb is bipartite: a swap over an even distance never changes sublattice, so swaps
at one even distance alone cannot equilibrate a canonical run (run() refuses that case).

Lattice: brick-wall storage of the honeycomb, as in latticemodel.py, periodic in both
directions. n_rows and n_cols must be even. Site (r, c) has flat index r * n_cols + c and
neighbours (r+1, c), (r-1, c), plus (r, c+1) if r + c is even, else (r, c-1).
Params.lattice = "square" swaps in the periodic square lattice instead (added 2026-12-08 to
check this code against jeremy/abv_mc.py): same flat index, neighbours (r+-1, c) and (r, c+-1).
The square lattice is bipartite too, so the rule about even-distance swaps applies to both.

Usage:
    import full_simulator as fs
    result = fs.run(fs.Params(ensemble="canonical", p_flip=0.0, p_local_swap=0.5,
                              p_nonlocal_swap=0.5, x_G=0.4, x_P=0.1, T=0.3))
    fs.save(result, "out/run.npz")
"""

import json
import time
from dataclasses import dataclass, asdict
from pathlib import Path

import numpy as np
from numba import njit

G, P, E = 0, 1, 2
STATE_NAMES = ("G", "P", "E")
MOVE_NAMES = ("flip", "local_swap", "nonlocal_swap")

# Lattice name -> is it bipartite? Only a bipartite lattice has the property that a swap over an
# even graph distance never changes sublattice; the triangular lattice contains triangles, so it
# is not bipartite and that restriction does not apply to it.
LATTICES = {"honeycomb": True, "square": True, "triangular": False}


# =============================================================================
# 1. PARAMETERS
# =============================================================================

@dataclass
class Params:
    """Everything a run depends on. See the module docstring for the conventions."""
    # Lattice: N = n_rows * n_cols sites. n_rows even and >= 4, n_cols even and >= 2
    # (>= 4 on the square lattice).
    n_rows: int = 64
    n_cols: int = 64
    # "honeycomb" (3 neighbours), "square" (4) or "triangular" (6). Left out of run ids and seeds
    # while it is "honeycomb", so every earlier run keeps its id and seed (sweep.run_id,
    # sweep.derive_seed). The triangular lattice is the array the assembly units really sit on.
    lattice: str = "honeycomb"

    # "grand_canonical" or "canonical"
    ensemble: str = "grand_canonical"

    # The 5 standard parameters
    V_GP: float = -1.0
    V_PP: float = -1.0
    h_G: float = 0.0          # grand canonical only
    h_P: float = 0.0          # grand canonical only
    x_G: float = 0.5          # canonical: fixed fraction of G sites; GC: starting fraction
    x_P: float = 0.1          # same, for P
    T: float = 1.0

    # Energy unit. Leave at -1 (attractive Gag-Gag) unless deliberately changing the unit.
    V_GG: float = -1.0

    # Probability of each move type per attempt (must sum to 1)
    p_flip: float = 0.5
    p_local_swap: float = 0.5
    p_nonlocal_swap: float = 0.0

    # Partners for local swaps: sites at graph distance swap_d_min..swap_d_max from the chosen
    # site (bonds on the shortest path). (1, 1) = nearest neighbours; (d, d) = exactly d;
    # (1, d) = anything within d.
    swap_d_min: int = 1
    swap_d_max: int = 1

    # Run length and recording, all in sweeps
    equil_sweeps: int = 2000      # first part of the run; excluded from averages and histograms
    measure_sweeps: int = 10000   # averages and histograms come from this part
    sample_every: int = 10        # record energy and composition this often
    snapshot_every: int = 1000    # store the lattice this often
    check_every: int = 1000       # recompute energy and counts from scratch this often
    box: int = 8                  # local-composition boxes are box x box sites (in (r, c) indices)
    seed: int = 0


def validate(p):
    """Raise ValueError if the parameters are inconsistent."""
    if p.n_rows % 2 or p.n_cols % 2 or p.n_rows < 4 or p.n_cols < 2:
        raise ValueError("n_rows must be even and >= 4; n_cols must be even and >= 2")
    if p.lattice not in LATTICES:
        raise ValueError(f"lattice must be one of {sorted(LATTICES)}")
    if p.lattice in ("square", "triangular") and p.n_cols < 4:
        raise ValueError(f"the {p.lattice} lattice needs n_cols >= 4 (distinct left and right "
                         f"neighbours)")
    if p.lattice == "triangular" and p.n_rows < 4:
        raise ValueError("the triangular lattice needs n_rows >= 4")
    if p.ensemble not in ("grand_canonical", "canonical"):
        raise ValueError("ensemble must be 'grand_canonical' or 'canonical'")
    probs = (p.p_flip, p.p_local_swap, p.p_nonlocal_swap)
    if min(probs) < 0 or abs(sum(probs) - 1.0) > 1e-12:
        raise ValueError("move probabilities must be >= 0 and sum to 1")
    if p.ensemble == "canonical" and p.p_flip > 0:
        raise ValueError("flips change particle numbers: use p_flip = 0 in the canonical ensemble")
    if p.ensemble == "grand_canonical" and p.p_flip == 0:
        raise ValueError("without flips particle numbers never change: "
                         "the grand canonical ensemble needs p_flip > 0")
    if p.x_G < 0 or p.x_P < 0 or p.x_G + p.x_P > 1:
        raise ValueError("need x_G >= 0, x_P >= 0 and x_G + x_P <= 1")
    if p.T <= 0:
        raise ValueError("T must be > 0")
    for name in ("equil_sweeps", "measure_sweeps", "snapshot_every", "check_every"):
        if getattr(p, name) % p.sample_every:
            raise ValueError(f"{name} must be a multiple of sample_every")
    if p.measure_sweeps <= 0 or p.sample_every <= 0 or p.equil_sweeps < 0:
        raise ValueError("need measure_sweeps > 0, sample_every > 0, equil_sweeps >= 0")
    if p.n_rows % p.box or p.n_cols % p.box:
        raise ValueError("box must divide n_rows and n_cols")
    if not 1 <= p.swap_d_min <= p.swap_d_max:
        raise ValueError("need 1 <= swap_d_min <= swap_d_max")
    if (p.ensemble == "canonical" and p.p_nonlocal_swap == 0 and LATTICES[p.lattice]
            and p.swap_d_min == p.swap_d_max and p.swap_d_min % 2 == 0):
        raise ValueError(f"swaps over one even distance never change sublattice (the "
                         f"{p.lattice} lattice is bipartite), so a canonical run with only "
                         f"these swaps cannot equilibrate: include an odd distance or some "
                         f"nonlocal swaps")


def energy_tables(p):
    """Bond-energy table V[3, 3] and site energies h[3] from the standard parameters."""
    V = np.zeros((3, 3))
    V[G, G] = p.V_GG
    V[G, P] = V[P, G] = p.V_GP
    V[P, P] = p.V_PP
    h = np.zeros(3)
    if p.ensemble == "grand_canonical":
        h[G], h[P] = p.h_G, p.h_P
    return V, h


# =============================================================================
# 2. LATTICE
# =============================================================================

@dataclass
class Lattice:
    n_rows: int
    n_cols: int
    nbr: np.ndarray        # (N, z) neighbour indices: z = 3 (honeycomb) or 4 (square)
    bonds: np.ndarray      # (zN/2, 2) every bond once
    xy: np.ndarray         # (N, 2) plot coordinates, bond length 1
    box_size: tuple        # (Lx, Ly) of the periodic cell in plot coordinates


def build_lattice(n_rows, n_cols, kind="honeycomb"):
    """Periodic honeycomb in brick-wall storage (default). Plot coordinates match
    latticemodel.makehoneycombgrid: x = r * sqrt(3)/2, y = 1.5 c + 0.5 if r + c is even.
    kind="square": the periodic square lattice, neighbours (r+1, c), (r-1, c), (r, c+1),
    (r, c-1) in that order, plot coordinates x = r, y = c.
    kind="triangular": the periodic triangular lattice (6 neighbours), the array the assembly
    units sit on; see _build_triangular."""
    if kind == "square":
        return _build_square(n_rows, n_cols)
    if kind == "triangular":
        return _build_triangular(n_rows, n_cols)
    if kind != "honeycomb":
        raise ValueError(f"lattice must be one of {sorted(LATTICES)}")
    N = n_rows * n_cols
    nbr = np.empty((N, 3), dtype=np.int64)
    xy = np.empty((N, 2))
    bonds = []
    for r in range(n_rows):
        for c in range(n_cols):
            i = r * n_cols + c
            even = (r + c) % 2 == 0
            nbr[i, 0] = ((r + 1) % n_rows) * n_cols + c
            nbr[i, 1] = ((r - 1) % n_rows) * n_cols + c
            nbr[i, 2] = r * n_cols + ((c + 1) % n_cols if even else (c - 1) % n_cols)
            bonds.append((i, nbr[i, 0]))          # every row bond once (from the lower row)
            if even:
                bonds.append((i, nbr[i, 2]))      # every in-column bond once (from the even site)
            xy[i] = (r * np.sqrt(3) / 2, 1.5 * c + (0.5 if even else 0.0))
    return Lattice(n_rows, n_cols, nbr, np.array(bonds, dtype=np.int64), xy,
                   (n_rows * np.sqrt(3) / 2, 1.5 * n_cols))


def _build_square(n_rows, n_cols):
    """Periodic square lattice, same flat index r * n_cols + c; every bond once (to the
    next row and to the next column)."""
    r, c = np.divmod(np.arange(n_rows * n_cols), n_cols)
    nbr = np.stack([((r + 1) % n_rows) * n_cols + c, ((r - 1) % n_rows) * n_cols + c,
                    r * n_cols + (c + 1) % n_cols, r * n_cols + (c - 1) % n_cols], axis=1).astype(np.int64)
    bonds = np.concatenate([np.stack([r * n_cols + c, nbr[:, 0]], axis=1),
                            np.stack([r * n_cols + c, nbr[:, 2]], axis=1)]).astype(np.int64)
    xy = np.stack([r, c], axis=1).astype(float)
    return Lattice(n_rows, n_cols, nbr, bonds, xy, (float(n_rows), float(n_cols)))


def _build_triangular(n_rows, n_cols):
    """Periodic triangular lattice (6 neighbours), same flat index r * n_cols + c. Stored on a
    sheared square grid: the lattice vectors are a1 = (1, 0) and a2 = (1/2, sqrt(3)/2), so the
    neighbours of (r, c) are (r+-1, c), (r, c+-1) and (r+1, c-1), (r-1, c+1), all at distance 1.
    Each site's own cell is a hexagon, which is why this is the right array for assembly units
    that form hexamers. Not bipartite (it contains triangles). Every bond once: the three
    forward directions (r+1, c), (r, c+1), (r+1, c-1), giving 3N bonds."""
    r, c = np.divmod(np.arange(n_rows * n_cols), n_cols)
    i = r * n_cols + c

    def at(dr, dc):
        return ((r + dr) % n_rows) * n_cols + (c + dc) % n_cols

    nbr = np.stack([at(1, 0), at(-1, 0), at(0, 1), at(0, -1), at(1, -1), at(-1, 1)],
                   axis=1).astype(np.int64)
    bonds = np.concatenate([np.stack([i, at(1, 0)], axis=1),
                            np.stack([i, at(0, 1)], axis=1),
                            np.stack([i, at(1, -1)], axis=1)]).astype(np.int64)
    xy = np.stack([r + 0.5 * c, c * np.sqrt(3) / 2], axis=1).astype(float)
    return Lattice(n_rows, n_cols, nbr, bonds, xy, (float(n_rows), n_cols * np.sqrt(3) / 2))


def initial_state(p, rng):
    """Random arrangement with round(x_G N) G's and round(x_P N) P's; the rest empty."""
    N = p.n_rows * p.n_cols
    n_G, n_P = int(round(p.x_G * N)), int(round(p.x_P * N))
    if n_G + n_P > N:
        raise ValueError("x_G + x_P rounds to more than N sites")
    s = np.full(N, E, dtype=np.int8)
    s[:n_G] = G
    s[n_G:n_G + n_P] = P
    rng.shuffle(s)
    return s


# =============================================================================
# 3. ENERGY AND MONTE CARLO KERNELS (numba)
# =============================================================================

@njit(cache=True)
def seed_numba(seed):
    """numba keeps its own random generator; it must be seeded from jitted code."""
    np.random.seed(seed)


@njit(cache=True)
def total_energy(s, bonds, V, h):
    """Energy from scratch: every bond once plus every site."""
    En = 0.0
    for b in range(bonds.shape[0]):
        En += V[s[bonds[b, 0]], s[bonds[b, 1]]]
    for i in range(s.shape[0]):
        En += h[s[i]]
    return En


@njit(cache=True)
def delta_flip(i, new, s, nbr, V, h):
    """Energy change if site i changes from its state to `new`."""
    old = s[i]
    dE = h[new] - h[old]
    for k in range(nbr.shape[1]):
        sk = s[nbr[i, k]]
        dE += V[new, sk] - V[old, sk]
    return dE


@njit(cache=True)
def delta_swap(i, j, s, nbr, V):
    """Energy change if sites i and j exchange states. The i-j bond itself (if any)
    keeps the same pair of states, so it is skipped. Site energies are unchanged."""
    a = s[i]
    b = s[j]
    dE = 0.0
    for k in range(nbr.shape[1]):
        m = nbr[i, k]
        if m != j:
            dE += V[b, s[m]] - V[a, s[m]]
        m = nbr[j, k]
        if m != i:
            dE += V[a, s[m]] - V[b, s[m]]
    return dE


@njit(cache=True)
def _bfs(nbr, src, d_max, dist, queue):
    """Breadth-first search from src up to depth d_max. Visited sites end up in
    queue[:n] (in BFS order) with their graph distance in dist; returns n.
    dist must be -1 everywhere on entry; the caller resets the visited entries."""
    head, tail = 0, 1
    queue[0] = src
    dist[src] = 0
    while head < tail:
        u = queue[head]
        head += 1
        if dist[u] == d_max:
            continue
        for k in range(nbr.shape[1]):
            v = nbr[u, k]
            if dist[v] < 0:
                dist[v] = dist[u] + 1
                queue[tail] = v
                tail += 1
    return tail


@njit(cache=True)
def swap_partner_table(nbr, d_min, d_max):
    """Partners of every site at graph distance d_min..d_max, as a CSR table:
    the partners of site i are idx[ptr[i]:ptr[i+1]], in BFS order (so for d = 1 they
    come in the same order as nbr[i])."""
    N = nbr.shape[0]
    dist = -np.ones(N, np.int64)
    queue = np.empty(N, np.int64)
    ptr = np.zeros(N + 1, np.int64)
    for i in range(N):                                   # pass 1: count
        n = _bfs(nbr, i, d_max, dist, queue)
        c = 0
        for q in range(n):
            if dist[queue[q]] >= d_min:
                c += 1
            dist[queue[q]] = -1
        ptr[i + 1] = ptr[i] + c
    idx = np.empty(ptr[N], np.int64)
    for i in range(N):                                   # pass 2: fill
        n = _bfs(nbr, i, d_max, dist, queue)
        pos = ptr[i]
        for q in range(n):
            u = queue[q]
            if dist[u] >= d_min:
                idx[pos] = u
                pos += 1
            dist[u] = -1
    return ptr, idx


@njit(cache=True)
def n_components(ptr, idx):
    """Number of connected pieces of the graph whose edges join each site to its partners.
    Swaps alone can only reach every arrangement if this is 1."""
    N = ptr.shape[0] - 1
    comp = -np.ones(N, np.int64)
    stack = np.empty(N, np.int64)
    nc = 0
    for s0 in range(N):
        if comp[s0] >= 0:
            continue
        top = 1
        stack[0] = s0
        comp[s0] = nc
        while top > 0:
            top -= 1
            u = stack[top]
            for q in range(ptr[u], ptr[u + 1]):
                v = idx[q]
                if comp[v] < 0:
                    comp[v] = nc
                    stack[top] = v
                    top += 1
        nc += 1
    return nc


@njit(cache=True)
def mc_sweeps(s, nbr, part_ptr, part_idx, V, h, beta, p_flip, p_local, n_sweeps, counts, acc):
    """Run n_sweeps sweeps (N attempts each); s and counts are updated in place.
    Local swaps pick the partner uniformly from part_idx[part_ptr[i]:part_ptr[i+1]].

    acc[move, 0] = attempted, acc[move, 1] = null (the two sites already had the same
    state, so nothing could change), acc[move, 2] = accepted; move 0/1/2 = flip/local/nonlocal.
    Returns the total energy change.
    """
    N = s.shape[0]
    cut_flip = p_flip
    cut_local = p_flip + p_local
    dE_total = 0.0
    for _ in range(n_sweeps * N):
        u = np.random.random()
        if u < cut_flip:
            i = np.random.randint(0, N)
            old = s[i]
            new = (old + 1 + np.random.randint(0, 2)) % 3      # one of the other two states
            acc[0, 0] += 1
            dE = delta_flip(i, new, s, nbr, V, h)
            if dE <= 0.0 or np.random.random() < np.exp(-beta * dE):
                s[i] = new
                counts[old] -= 1
                counts[new] += 1
                dE_total += dE
                acc[0, 2] += 1
        else:
            i = np.random.randint(0, N)
            if u < cut_local:
                move = 1
                j = part_idx[part_ptr[i] + np.random.randint(0, part_ptr[i + 1] - part_ptr[i])]
            else:
                move = 2
                j = np.random.randint(0, N)
            acc[move, 0] += 1
            if s[i] == s[j]:
                acc[move, 1] += 1
                continue
            dE = delta_swap(i, j, s, nbr, V)
            if dE <= 0.0 or np.random.random() < np.exp(-beta * dE):
                tmp = s[i]
                s[i] = s[j]
                s[j] = tmp
                dE_total += dE
                acc[move, 2] += 1
    return dE_total


@njit(cache=True)
def add_box_counts(s, n_rows, n_cols, b, hist):
    """Cut the lattice into b x b boxes of (r, c) indices; for each box add 1 to
    hist[n_G, n_P], its numbers of G and P sites."""
    for R in range(0, n_rows, b):
        for C in range(0, n_cols, b):
            nG = 0
            nP = 0
            for r in range(R, R + b):
                for c in range(C, C + b):
                    st = s[r * n_cols + c]
                    if st == 0:
                        nG += 1
                    elif st == 1:
                        nP += 1
            hist[nG, nP] += 1


# =============================================================================
# 4. RUN
# =============================================================================

def check_consistency(s, counts, En, lat, V, h, sweep):
    """Compare the running energy and counts with a recomputation from scratch."""
    E_full = total_energy(s, lat.bonds, V, h)
    if abs(E_full - En) > 1e-8 * max(1.0, abs(E_full)):
        raise RuntimeError(f"energy drift at sweep {sweep}: running {En}, recomputed {E_full}")
    if not np.array_equal(counts, np.bincount(s, minlength=3)):
        raise RuntimeError(f"species counts out of sync at sweep {sweep}")


def block_error(x, n_blocks=20):
    """Standard error of the mean of a correlated series, from block averages."""
    n = len(x) // n_blocks
    if n == 0:
        return float("nan")
    blocks = x[: n * n_blocks].reshape(n_blocks, n).mean(axis=1)
    return float(blocks.std(ddof=1) / np.sqrt(n_blocks))


def run(p, verbose=True):
    """Run one simulation. Returns a dict of arrays and summary numbers (see `save`)."""
    validate(p)
    lat = build_lattice(p.n_rows, p.n_cols, p.lattice)
    N = p.n_rows * p.n_cols
    V, h = energy_tables(p)
    part_ptr, part_idx = swap_partner_table(lat.nbr, p.swap_d_min, p.swap_d_max)
    if p.p_local_swap > 0:
        if np.diff(part_ptr).min() == 0:
            raise ValueError(f"no sites at distance {p.swap_d_min}..{p.swap_d_max} on a "
                             f"{p.n_rows}x{p.n_cols} lattice")
        if (p.ensemble == "canonical" and p.p_nonlocal_swap == 0
                and n_components(part_ptr, part_idx) > 1):
            raise ValueError("local swaps at this distance split the lattice into separate "
                             "pieces, so a canonical run cannot equilibrate: widen the "
                             "distance range or add nonlocal swaps")
    rng = np.random.default_rng(p.seed)
    s = initial_state(p, rng)
    seed_numba(p.seed)

    counts = np.bincount(s, minlength=3).astype(np.int64)
    counts_start = counts.copy()
    acc = np.zeros((3, 3), dtype=np.int64)
    beta = 1.0 / p.T
    En = total_energy(s, lat.bonds, V, h)

    n_samples = (p.equil_sweeps + p.measure_sweeps) // p.sample_every + 1
    sample_sweeps = np.arange(n_samples) * p.sample_every
    energy = np.empty(n_samples)               # E / N
    fractions = np.empty((n_samples, 3))       # N_G / N, N_P / N, N_E / N
    energy[0], fractions[0] = En / N, counts / N
    snapshots, snapshot_sweeps = [s.copy()], [0]
    box_hist = np.zeros((p.box ** 2 + 1, p.box ** 2 + 1), dtype=np.int64)

    # Compile the kernels before timing (zero sweeps and a throwaway histogram change nothing).
    mc_sweeps(s, lat.nbr, part_ptr, part_idx, V, h, beta, p.p_flip, p.p_local_swap, 0,
              counts, acc)
    add_box_counts(s, p.n_rows, p.n_cols, p.box, np.zeros_like(box_hist))

    t0 = time.time()
    for k in range(1, n_samples):
        En += mc_sweeps(s, lat.nbr, part_ptr, part_idx, V, h, beta, p.p_flip, p.p_local_swap,
                        p.sample_every, counts, acc)
        sweep = sample_sweeps[k]
        energy[k], fractions[k] = En / N, counts / N
        if sweep % p.check_every == 0:
            check_consistency(s, counts, En, lat, V, h, sweep)
        if sweep % p.snapshot_every == 0:
            snapshots.append(s.copy())
            snapshot_sweeps.append(sweep)
        if sweep > p.equil_sweeps:
            add_box_counts(s, p.n_rows, p.n_cols, p.box, box_hist)
    elapsed = time.time() - t0
    check_consistency(s, counts, En, lat, V, h, sample_sweeps[-1])
    if p.ensemble == "canonical" and not np.array_equal(counts, counts_start):
        raise RuntimeError("particle numbers changed in a canonical run")

    meas = sample_sweeps > p.equil_sweeps
    acceptance = {}
    for m, name in enumerate(MOVE_NAMES):
        att, null, ok = (int(v) for v in acc[m])
        acceptance[name] = {"attempted": att, "null": null, "accepted": ok,
                            "accepted_of_non_null": ok / (att - null) if att > null else None}
    result = {
        "params": asdict(p),
        "sample_sweeps": sample_sweeps,
        "energy": energy,
        "fractions": fractions,
        "snapshots": np.array(snapshots, dtype=np.int8),
        "snapshot_sweeps": np.array(snapshot_sweeps),
        "final_state": s.copy(),
        "box_hist": box_hist,
        "acceptance": acceptance,
        "mean_energy": float(energy[meas].mean()),
        "mean_energy_err": block_error(energy[meas]),
        "mean_fractions": [float(v) for v in fractions[meas].mean(axis=0)],
        "mean_fractions_err": [block_error(fractions[meas, a]) for a in range(3)],
        # Fluctuations, which peak at phase transitions (both over the measurement samples):
        # heat capacity per site from energy fluctuations, N Var(E/N) / T^2 (k_B = 1; in the
        # grand canonical ensemble E includes the site energies), and the per-site number
        # fluctuations N Var(x_a) = Var(N_a) / N (zero in the canonical ensemble).
        "heat_capacity": float(N * energy[meas].var() / p.T ** 2),
        "composition_fluct": [float(N * fractions[meas, a].var()) for a in range(3)],
        "elapsed_s": elapsed,
    }
    if verbose:
        f = result["mean_fractions"]
        print(f"{p.ensemble}, {p.n_rows}x{p.n_cols}, T={p.T:g}: "
              f"{p.equil_sweeps}+{p.measure_sweeps} sweeps in {elapsed:.1f} s; "
              f"<E/N> = {result['mean_energy']:.4f} +- {result['mean_energy_err']:.4f}; "
              f"<x_G, x_P, x_E> = ({f[0]:.3f}, {f[1]:.3f}, {f[2]:.3f})")
    return result


# =============================================================================
# 5. SAVE / LOAD
# =============================================================================

def save(result, path):
    """Arrays go into a compressed .npz; everything else as JSON in key 'meta_json'."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    arrays = {k: v for k, v in result.items() if isinstance(v, np.ndarray)}
    meta = {k: v for k, v in result.items() if not isinstance(v, np.ndarray)}
    np.savez_compressed(path, meta_json=json.dumps(meta), **arrays)
    return path


def load(path):
    with np.load(path) as d:
        out = {k: d[k] for k in d.files if k != "meta_json"}
        out.update(json.loads(str(d["meta_json"])))
    return out


if __name__ == "__main__":
    run(Params(n_rows=32, n_cols=32, equil_sweeps=500, measure_sweeps=2000))
