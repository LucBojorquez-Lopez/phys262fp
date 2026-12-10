"""
Budding Agent, 2026-12-09.  REJECTION-FREE kinetic Monte Carlo for full_simulator's lattice gas:
the "n-fold way" of Bortz, Kalos & Lebowitz (1975).  Same physics and same clock as
full_simulator.mc_sweeps, without the wasted proposals.

WHY.  In the budding regime full_simulator spends almost all of its time confirming that nothing
happened.  Over Pass A (2026-12-09), at the single-island points (|V_GG| 5-6), 99.5-99.7% of swap
proposals were null (G next to G inside the island, E next to E outside it) and only 0.04-0.2%
of all attempts changed the state.  A 500 s physical run in a virion-sized box is ~4e10
attempts, ~1.6 h on one core.  This kernel executes only the moves that happen.

WHY IT IS EXACT, not an approximation.  In one attempt full_simulator proposes move m with a
fixed probability q_m and accepts it with a_m = min(1, exp(-beta dE_m)).  So an attempt changes
the state with probability R = sum_m q_m a_m, and when it does, the move is m with probability
q_m a_m / R.  A rejected attempt leaves the state alone, so the number of attempts until the
next change is GEOMETRIC with parameter R.  Drawing that number and then drawing the move IS
full_simulator's Markov chain with the rejected attempts skipped: the same trajectories in
distribution, attempt for attempt, and therefore the same physical clock (t_sweep_s in
budding_scan).  The geometric law is memoryless, so a wait that runs past a recording time is
dropped and redrawn from there - that is how the trace is sampled at fixed times.

RATES, per site or per bond, per SWEEP (= N attempts), i.e. N q_m a_m:
    flip  site i, old -> new:  nu_flip[old, new] * min(1, exp(-beta dE))
                               full_simulator: nu_flip = p_flip / 2 off the diagonal
                               (it picks the site, then one of the two other states)
    swap  bond {i, j}:         nu_swap[s_i, s_j] * min(1, exp(-beta dE)), only when s_i != s_j
                               full_simulator: nu_swap = 2 p_local / z for every pair
                               (either end can be picked first; z = coordination number)
                               A symmetric 3x3 prefactor (D-B08, Luc): nu_swap[G, P] = 0 switches
                               off the Gag <-> Gag-Pol EXCHANGE, leaving the hops (X <-> E) alone.
                               The hop entries set the clock: keep nu_swap[X, E] = 2 p_local / z.
dE comes from full_simulator's own delta_flip and delta_swap, so the energies cannot drift apart.
Any SYMMETRIC nu_flip keeps detailed balance - Metropolis rates with a symmetric prefactor need
no Hastings factor - so a restricted pathway such as Luc's question #4 (no direct G <-> P
conversion) is just nu_flip[G, P] = nu_flip[P, G] = 0.  It changes the kinetics only.

MEMBRANE TENSION (optional, Luc 2026-12-09).  A bud of area fraction f of a sphere of radius R
draws extra membrane DeltaA = 4 pi R^2 f^2 in from the surroundings (its area minus its
footprint); against a tension sigma that costs sigma DeltaA = tau n^2 / N_shell, with
tau = sigma * a_site / kT and n the number of occupied sites (G + P).  So adding one more
molecule costs ~ 2 tau f: a cost that RISES with progress, which makes growth stop at
f_inf ~ Delta / (2 tau).  The term depends only on n, which hops conserve, so only flip rates
see it; after a flip changes n every flip rate is refreshed.  Mean field: n counts every
occupied site in the box (the bud plus a dilute gas of a few molecules).

ARRIVAL PROPORTIONAL TO CONCENTRATION (optional, Luc 2026-12-09, for Gag-Pol).  With log_conc
ell_X = ln(c_X / c_ref) per species (0 = the reference, Gag), binding and unbinding become
    E -> X:  nu e^{ell_X} min(1, e^{-beta dE_int}),   X -> E:  nu min(1, e^{+beta dE_int})
with dE_int = dE + kT ell_X the energy change WITHOUT the concentration part of h_X.  Arrival
scales with concentration, sticking and escape depend only on the bonds and the membrane.  The
ratio is still e^{-beta dE} (same equilibrium, nothing counted twice: the ln(c) moved from the
acceptance to the attempt rate), and at ell = 0 the rates are exactly the plain ones above.
The two rules differ only where binding is downhill: there plain Metropolis lets a rare species
land as fast as the common one.  Direct conversions (G <-> P) keep the plain rule.

DATA STRUCTURE.  One rate per possible move (3 flip slots per site, one swap per bond) in a
binary sum tree.  Choosing a move costs O(log M); a move changes at most two sites, so only
those sites and their neighbours need new rates.

Validated in test_budding_kmc.py: exact enumeration (two species, three species, restricted
pathway), the free-diffusion clock, energy bookkeeping, and full_simulator's dynamics compared
replica by replica.
"""
import numpy as np
from numba import njit

import full_simulator as fs
from full_simulator import delta_flip, delta_swap

_E = fs.E                     # the empty state, as a compile-time constant for the kernels


# ---------------------------------------------------------------- rates and tables
def default_rates(p, z):
    """nu_flip[3, 3] and nu_swap that reproduce full_simulator.mc_sweeps exactly."""
    if abs(p.p_flip + p.p_local_swap - 1.0) > 1e-12:
        raise ValueError(
            "full_simulator gives the leftover 1 - p_flip - p_local_swap to NONLOCAL swaps, "
            "which this kernel does not do: need p_flip + p_local_swap = 1, got "
            f"{p.p_flip} + {p.p_local_swap}")
    if p.swap_d_min != 1 or p.swap_d_max != 1:
        raise ValueError("only nearest-neighbour swaps (swap_d_min = swap_d_max = 1)")
    nu_flip = np.full((3, 3), p.p_flip / 2.0)
    np.fill_diagonal(nu_flip, 0.0)
    return nu_flip, 2.0 * p.p_local_swap / z


def site_bond_table(nbr, bonds):
    """site_bonds[i, k] = index of the bond between site i and nbr[i, k]."""
    N, z = nbr.shape
    srt = np.sort(nbr, axis=1)
    if (np.diff(srt, axis=1) == 0).any():
        raise ValueError("lattice too small: some site lists the same neighbour twice")
    pos = {}
    for b, (i, j) in enumerate(bonds.tolist()):
        pos[(i, j)] = b
        pos[(j, i)] = b
    if len(pos) != 2 * len(bonds):
        raise ValueError("duplicate bonds")
    return np.array([[pos[(i, int(nbr[i, k]))] for k in range(z)] for i in range(N)],
                    dtype=np.int64)


# ---------------------------------------------------------------- the sum tree
@njit(cache=True)
def _tree_set(tree, m_pad, k, val):
    pos = m_pad + k
    if tree[pos] == val:
        return
    tree[pos] = val
    pos >>= 1
    while pos >= 1:
        tree[pos] = tree[2 * pos] + tree[2 * pos + 1]
        pos >>= 1


@njit(cache=True)
def _tree_pick(tree, m_pad, u):
    """The leaf whose cumulative interval holds u, for u in [0, tree[1])."""
    pos = 1
    while pos < m_pad:
        left = tree[2 * pos]
        if u < left:
            pos = 2 * pos
        else:
            u -= left
            pos = 2 * pos + 1
    return pos - m_pad


# ---------------------------------------------------------------- move rates
@njit(cache=True)
def _flip_dE(i, new, s, nbr, V, h, c_glob, n_occ):
    """Energy change of a flip, including the global tension term c_glob * n_occ^2."""
    old = s[i]
    dE = delta_flip(i, new, s, nbr, V, h)
    if c_glob != 0.0:
        if old == _E and new != _E:
            dE += c_glob * (2 * n_occ + 1)          # (n+1)^2 - n^2
        elif old != _E and new == _E:
            dE += c_glob * (1 - 2 * n_occ)          # (n-1)^2 - n^2
    return dE


@njit(cache=True)
def _flip_rate(i, new, s, nbr, V, h, beta, nu_flip, c_glob, n_occ, ell):
    old = s[i]
    if new == old:
        return 0.0
    nu = nu_flip[old, new]
    if nu == 0.0:
        return 0.0
    dE = _flip_dE(i, new, s, nbr, V, h, c_glob, n_occ)
    if old == _E:                                   # binding of `new`
        lc = ell[new]
        if lc != 0.0:
            nu = nu * np.exp(lc)                    # arrival ~ concentration
            dE = dE + lc / beta                     # sticking: bonds + membrane only
    elif new == _E:                                 # unbinding of `old`
        lc = ell[old]
        if lc != 0.0:
            dE = dE - lc / beta
    return nu if dE <= 0.0 else nu * np.exp(-beta * dE)


@njit(cache=True)
def _swap_rate(b, bonds, s, nbr, V, beta, nu_swap):
    i = bonds[b, 0]
    j = bonds[b, 1]
    if s[i] == s[j]:
        return 0.0
    nu = nu_swap[s[i], s[j]]                  # symmetric 3x3: the reverse swap has the same nu
    if nu == 0.0:
        return 0.0
    dE = delta_swap(i, j, s, nbr, V)
    return nu if dE <= 0.0 else nu * np.exp(-beta * dE)


@njit(cache=True)
def _refresh(u, s, nbr, bonds, site_bonds, V, h, beta, nu_flip, nu_swap, tree, m_pad,
             c_glob, n_occ, ell):
    """Recompute every move whose rate can depend on site u's neighbourhood."""
    n3 = 3 * s.shape[0]
    for new in range(3):
        _tree_set(tree, m_pad, 3 * u + new,
                  _flip_rate(u, new, s, nbr, V, h, beta, nu_flip, c_glob, n_occ, ell))
    for k in range(site_bonds.shape[1]):
        b = site_bonds[u, k]
        _tree_set(tree, m_pad, n3 + b, _swap_rate(b, bonds, s, nbr, V, beta, nu_swap))


@njit(cache=True)
def _all_flips(s, nbr, V, h, beta, nu_flip, c_glob, n_occ, tree, m_pad, ell):
    """After n_occ changed: recompute every flip leaf, then every internal node."""
    for i in range(s.shape[0]):
        for new in range(3):
            tree[m_pad + 3 * i + new] = _flip_rate(i, new, s, nbr, V, h, beta, nu_flip,
                                                   c_glob, n_occ, ell)
    for pos in range(m_pad - 1, 0, -1):
        tree[pos] = tree[2 * pos] + tree[2 * pos + 1]


@njit(cache=True)
def build_tree(s, nbr, bonds, V, h, beta, nu_flip, nu_swap, c_glob, n_occ, ell):
    N = s.shape[0]
    M = 3 * N + bonds.shape[0]
    m_pad = 1
    while m_pad < M:
        m_pad *= 2
    tree = np.zeros(2 * m_pad)
    for i in range(N):
        for new in range(3):
            tree[m_pad + 3 * i + new] = _flip_rate(i, new, s, nbr, V, h, beta, nu_flip,
                                                   c_glob, n_occ, ell)
    for b in range(bonds.shape[0]):
        tree[m_pad + 3 * N + b] = _swap_rate(b, bonds, s, nbr, V, beta, nu_swap)
    for pos in range(m_pad - 1, 0, -1):
        tree[pos] = tree[2 * pos] + tree[2 * pos + 1]
    return tree, m_pad


# ---------------------------------------------------------------- the kernel
@njit(cache=True)
def kmc_advance(s, nbr, bonds, site_bonds, V, h, beta, nu_flip, nu_swap, tree, m_pad,
                c_glob, ell, a_now, a_stop, counts, events):
    """Execute moves until the attempt clock would pass a_stop; return the energy change.

    The caller then sets its clock to a_stop: exact, because the wait is memoryless.
    s, counts, tree are updated in place; events[0] += flips done, events[1] += swaps done."""
    N = s.shape[0]
    n3 = 3 * N
    z = nbr.shape[1]
    n_occ = N - counts[_E]
    dE_total = 0.0
    while True:
        R = tree[1]
        if R <= 0.0:
            return dE_total                       # frozen: nothing can ever happen
        p = R / N                                 # chance that one attempt changes the state
        if p >= 1.0:
            wait = 1.0
        else:
            wait = 1.0 + np.floor(np.log(1.0 - np.random.random()) / np.log1p(-p))
        if a_now + wait > a_stop:
            return dE_total
        a_now += np.int64(wait)
        k = _tree_pick(tree, m_pad, np.random.random() * R)
        while tree[m_pad + k] <= 0.0:             # float round-off at a boundary: redraw
            k = _tree_pick(tree, m_pad, np.random.random() * R)
        if k < n3:
            i = k // 3
            new = k - 3 * i
            old = s[i]
            dE_total += _flip_dE(i, new, s, nbr, V, h, c_glob, n_occ)
            s[i] = new
            counts[old] -= 1
            counts[new] += 1
            events[0] += 1
            n_new = N - counts[_E]
            changed = n_new != n_occ
            n_occ = n_new
            _refresh(i, s, nbr, bonds, site_bonds, V, h, beta, nu_flip, nu_swap, tree, m_pad,
                     c_glob, n_occ, ell)
            for q in range(z):
                _refresh(nbr[i, q], s, nbr, bonds, site_bonds, V, h, beta, nu_flip, nu_swap,
                         tree, m_pad, c_glob, n_occ, ell)
            if c_glob != 0.0 and changed:           # the tension term moved every flip rate
                _all_flips(s, nbr, V, h, beta, nu_flip, c_glob, n_occ, tree, m_pad, ell)
        else:
            b = k - n3
            i = bonds[b, 0]
            j = bonds[b, 1]
            dE_total += delta_swap(i, j, s, nbr, V)
            t = s[i]
            s[i] = s[j]
            s[j] = t
            events[1] += 1
            _refresh(i, s, nbr, bonds, site_bonds, V, h, beta, nu_flip, nu_swap, tree, m_pad,
                     c_glob, n_occ, ell)
            _refresh(j, s, nbr, bonds, site_bonds, V, h, beta, nu_flip, nu_swap, tree, m_pad,
                     c_glob, n_occ, ell)
            for q in range(z):
                _refresh(nbr[i, q], s, nbr, bonds, site_bonds, V, h, beta, nu_flip, nu_swap,
                         tree, m_pad, c_glob, n_occ, ell)
                _refresh(nbr[j, q], s, nbr, bonds, site_bonds, V, h, beta, nu_flip, nu_swap,
                         tree, m_pad, c_glob, n_occ, ell)


@njit(cache=True)
def _sample(s, nbr, bonds, site_bonds, V, h, beta, nu_flip, nu_swap, tree, m_pad, c_glob,
            ell, a_now, every, n_samples, counts, events, En):
    """Record counts and energy every `every` attempts, n_samples times (fixed-time sampling,
    so plain averages over the samples are TIME averages)."""
    out_counts = np.empty((n_samples, 3), np.int64)
    out_E = np.empty(n_samples)
    for t in range(n_samples):
        a_stop = a_now + every
        En += kmc_advance(s, nbr, bonds, site_bonds, V, h, beta, nu_flip, nu_swap, tree, m_pad,
                          c_glob, ell, a_now, a_stop, counts, events)
        a_now = a_stop
        for c in range(3):
            out_counts[t, c] = counts[c]
        out_E[t] = En
    return out_counts, out_E


# ---------------------------------------------------------------- a convenient handle
class Engine:
    """Everything kmc_advance needs, built once for a lattice, parameters and starting state.

    s is updated IN PLACE.  The clock is kept in attempts (self.attempts); sweeps = attempts / N.
    nu_flip: optional symmetric 3x3 override of the flip prefactors (per site per sweep).
    tau, n_shell: the membrane-tension term tau * n^2 / n_shell (off when tau = 0).
    self.energy includes it.
    log_conc: optional ln(c_X / c_ref) per state (index E must be 0): arrival ~ concentration.
    nu_swap: optional symmetric 3x3 override of the swap prefactors (per bond per sweep); the
    default is full_simulator's 2 p_local / z for every pair.  nu_swap[G, P] = 0: no exchange."""

    def __init__(self, p, lat, s, nu_flip=None, tau=0.0, n_shell=None, log_conc=None,
                 nu_swap=None):
        fs.validate(p)
        self.V, self.h = fs.energy_tables(p)
        self.beta = 1.0 / p.T
        z = lat.nbr.shape[1]
        nf, nu_s = default_rates(p, z)
        if nu_swap is None:
            ns = np.full((3, 3), nu_s)
        else:
            ns = np.array(nu_swap, dtype=float)
            if ns.shape != (3, 3) or not np.allclose(ns, ns.T) or (ns < 0).any():
                raise ValueError("nu_swap must be a symmetric, non-negative 3x3 matrix "
                                 "(an asymmetric one breaks detailed balance)")
        np.fill_diagonal(ns, 0.0)                 # same-state swaps change nothing anyway
        self.nu_swap = ns
        if nu_flip is not None:
            nf = np.array(nu_flip, dtype=float)
            if nf.shape != (3, 3) or not np.allclose(nf, nf.T) or (nf < 0).any():
                raise ValueError("nu_flip must be a symmetric, non-negative 3x3 matrix "
                                 "(an asymmetric one breaks detailed balance)")
            np.fill_diagonal(nf, 0.0)
        self.nu_flip = nf
        self.lat = lat
        self.s = s
        self.N = s.size
        if tau and not n_shell:
            raise ValueError("the tension term needs n_shell, the sites in a complete shell")
        self.tau = float(tau)
        self.c_glob = float(tau) / n_shell if tau else 0.0
        self.ell = np.zeros(3) if log_conc is None else np.array(log_conc, dtype=float)
        if self.ell.shape != (3,) or self.ell[fs.E] != 0.0:
            raise ValueError("log_conc needs one value per state and 0 for the empty state")
        self.site_bonds = site_bond_table(lat.nbr, lat.bonds)
        self.counts = np.bincount(s, minlength=3).astype(np.int64)
        self.tree, self.m_pad = build_tree(s, lat.nbr, lat.bonds, self.V, self.h, self.beta,
                                           self.nu_flip, self.nu_swap, self.c_glob,
                                           self.n_occ, self.ell)
        self.events = np.zeros(2, np.int64)
        self.attempts = 0
        self.energy = self.lattice_energy() + self.tension_energy()

    @property
    def n_occ(self):
        return int(self.N - self.counts[fs.E])

    def lattice_energy(self):
        return fs.total_energy(self.s, self.lat.bonds, self.V, self.h)

    def tension_energy(self):
        return self.c_glob * self.n_occ ** 2

    def _args(self):
        return (self.s, self.lat.nbr, self.lat.bonds, self.site_bonds, self.V, self.h,
                self.beta, self.nu_flip, self.nu_swap, self.tree, self.m_pad, self.c_glob,
                self.ell)

    @property
    def sweeps(self):
        return self.attempts / self.N

    def run(self, n_sweeps):
        """Advance the clock by n_sweeps sweeps (rounded to whole attempts)."""
        a_stop = self.attempts + int(round(n_sweeps * self.N))
        dE = kmc_advance(*self._args(), self.attempts, a_stop, self.counts, self.events)
        self.attempts = a_stop
        self.energy += dE
        return dE

    def sample(self, n_samples, every_sweeps=1.0):
        """Counts and energy at n_samples equally spaced times."""
        every = max(1, int(round(every_sweeps * self.N)))
        c, e = _sample(*self._args(), self.attempts, every, n_samples, self.counts,
                       self.events, self.energy)
        self.attempts += every * n_samples
        self.energy = float(e[-1])
        return c, e

    def check(self):
        """Raise if the bookkeeping has drifted: counts, energy, and every rate in the tree."""
        if not np.array_equal(self.counts, np.bincount(self.s, minlength=3)):
            raise AssertionError("species counts drifted")
        E = self.lattice_energy() + self.tension_energy()
        if abs(E - self.energy) > 1e-6 * max(1.0, abs(E)):
            raise AssertionError(f"energy drifted: tracked {self.energy}, true {E}")
        fresh, _ = build_tree(self.s, self.lat.nbr, self.lat.bonds, self.V, self.h, self.beta,
                              self.nu_flip, self.nu_swap, self.c_glob, self.n_occ, self.ell)
        if not np.allclose(fresh, self.tree, rtol=1e-9, atol=1e-12):
            raise AssertionError("rate tree drifted from the configuration")
