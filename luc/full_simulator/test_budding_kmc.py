"""
Tests for budding_kmc.py, the rejection-free kernel.

    python test_budding_kmc.py       # runs everything and prints what was checked
    pytest -q test_budding_kmc.py    # the same tests under pytest

budding_kmc claims to be full_simulator's Markov chain with the rejected attempts skipped.
Independent checks of that claim:
  1. the stationary distribution equals exact enumeration: two species, three species, and
     the restricted pathway with no direct G <-> P conversion (Luc's question #4);
  2. the free-diffusion clock: one Gag alone makes 2 p_local hops per sweep, of unit length;
  3. the bookkeeping: counts, energy and every rate in the tree match a fresh rebuild;
  4. THE DYNAMICS: from a seeded island, <N_G(t)> and <E(t)> agree with full_simulator at
     several times, replica by replica.  This tests the clock mapping itself: a wrong factor
     in either the flip or the swap rate would move these means by many standard errors.
  5. THE MEMBRANE-TENSION TERM tau * n^2 / n_shell (global: n counts all occupied sites):
     exact enumeration with it (two and three species), bookkeeping, and the dynamics against
     a plain Metropolis reference kernel that carries the same term.
  6. ARRIVAL ~ CONCENTRATION (log_conc): the ell are purely kinetic, so ANY values must leave
     the equilibrium exactly unchanged -- tested with arbitrary ell for both species, with
     and without tension, and the bookkeeping with everything switched on.
  7. Luc's labels (D-B07): E_a <-> p_flip exactly; the V_PE map gives identical energies.
  8. NO Gag <-> Gag-Pol EXCHANGE (D-B08, the real runs): detailed balance checked EXACTLY over
     every state and transition with the engine's own rate functions; default prefactors
     reproduce the old trajectories bit for bit; no G-P bond ever carries a rate when off.
"""
import itertools
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import full_simulator as fs  # noqa: E402
import budding_kmc as bk     # noqa: E402
from full_simulator import delta_flip, delta_swap  # noqa: E402

Z_MAX = 4.0         # allowed |KMC - reference| in units of the combined standard error
Z_MAX_BIN = 4.5     # same, per histogram bin (many bins are tested)
RMS_Z_MAX = 1.6     # rms of the per-bin z-scores (about 1 if correct)


def _params(n_rows, n_cols, V_GG, h_G, p_flip, V_GP=0.0, V_PP=0.0, h_P=60.0,
            ensemble="grand_canonical", box=2, seed=1):
    return fs.Params(n_rows=n_rows, n_cols=n_cols, lattice="honeycomb", ensemble=ensemble,
                     T=1.0, V_GG=V_GG, V_GP=V_GP, V_PP=V_PP, h_G=h_G, h_P=h_P,
                     x_G=0.0, x_P=0.0, p_flip=p_flip, p_local_swap=1.0 - p_flip,
                     p_nonlocal_swap=0.0, swap_d_min=1, swap_d_max=1, equil_sweeps=0,
                     measure_sweeps=1, sample_every=1, snapshot_every=1, check_every=1,
                     box=box, seed=seed)


def _exact(p, species, c_glob=0.0):
    """Boltzmann weights of every configuration over the given species (exact enumeration).
    c_glob adds the tension term c_glob * n_occ^2, n_occ = number of non-empty sites."""
    lat = fs.build_lattice(p.n_rows, p.n_cols, p.lattice)
    V, h = fs.energy_tables(p)
    N = p.n_rows * p.n_cols
    S = np.array(list(itertools.product(species, repeat=N)), dtype=np.int64)
    E = V[S[:, lat.bonds[:, 0]], S[:, lat.bonds[:, 1]]].sum(1) + h[S].sum(1)
    E = E + c_glob * (S != fs.E).sum(1) ** 2
    w = np.exp(-(E - E.min()) / p.T)
    return S, E, w / w.sum()


def _compare_stationary(p, species, n_samples, nu_flip=None, label="", tau=0.0,
                        log_conc=None, nu_swap=None):
    """Run the KMC engine, compare <N_G>, <N_P>, <E> and the (N_G, N_P) histogram with exact.
    tau: the tension term, with n_shell = the number of sites (so c_glob = tau / N)."""
    N_sites = p.n_rows * p.n_cols
    S, E, w = _exact(p, species, c_glob=tau / N_sites)
    nG_ex = (S == fs.G).sum(1)
    nP_ex = (S == fs.P).sum(1)
    lat = fs.build_lattice(p.n_rows, p.n_cols, p.lattice)
    s = np.full(lat.nbr.shape[0], fs.E, dtype=np.int8)
    fs.seed_numba(p.seed)
    eng = bk.Engine(p, lat, s, nu_flip=nu_flip, tau=tau, n_shell=N_sites if tau else None,
                    log_conc=log_conc, nu_swap=nu_swap)
    eng.run(200)                                          # burn-in
    c, e = eng.sample(n_samples, every_sweeps=1.0)
    eng.check()
    zs = []
    for name, x, exact in (("<N_G>", c[:, fs.G], (w * nG_ex).sum()),
                           ("<N_P>", c[:, fs.P], (w * nP_ex).sum()),
                           ("<E>", e, (w * E).sum())):
        se = fs.block_error(x.astype(float))
        if se == 0:                     # species absent in both (e.g. P blocked by h_P = 60)
            assert abs(x.mean() - exact) < 1e-6, (name, x.mean(), exact)
            continue
        z = (x.mean() - exact) / se
        print(f"    {label}{name:6s} KMC {x.mean():9.4f} +- {se:.4f}   exact {exact:9.4f}   "
              f"z {z:+.2f}")
        assert abs(z) < Z_MAX, (name, x.mean(), exact, z)
    # the joint histogram of (N_G, N_P)
    zb = []
    N = s.size
    for nG in range(N + 1):
        for nP in range(N + 1 - nG):
            p_ex = w[(nG_ex == nG) & (nP_ex == nP)].sum()
            if p_ex < 1e-3:
                continue
            ind = ((c[:, fs.G] == nG) & (c[:, fs.P] == nP)).astype(float)
            se = fs.block_error(ind)
            zb.append((ind.mean() - p_ex) / max(se, 1e-12))
    zb = np.array(zb)
    print(f"    {label}histogram: {zb.size} bins, max |z| {np.abs(zb).max():.2f}, "
          f"rms z {np.sqrt((zb ** 2).mean()):.2f}")
    assert np.abs(zb).max() < Z_MAX_BIN
    assert np.sqrt((zb ** 2).mean()) < RMS_Z_MAX
    zs.append(zb)
    return eng


# =============================================================================
def test_exact_two_species():
    """G + E on a 4x4 honeycomb (2^16 configurations), P blocked by h_P = 60, as in budding."""
    p = _params(4, 4, V_GG=-2.0, h_G=2.7, p_flip=0.3)
    _compare_stationary(p, (fs.G, fs.E), 300_000, label="G+E 4x4  ")


def test_exact_three_species():
    """G + P + E on a 4x2 honeycomb (3^8 configurations), all interactions switched on."""
    p = _params(4, 2, V_GG=-2.0, h_G=1.5, p_flip=0.3, V_GP=-1.0, V_PP=-0.5, h_P=2.0)
    _compare_stationary(p, (fs.G, fs.P, fs.E), 300_000, label="G+P+E 4x2  ")


def test_exact_restricted_pathway():
    """No direct G <-> P conversion (only binding and unbinding): same equilibrium."""
    p = _params(4, 2, V_GG=-2.0, h_G=1.5, p_flip=0.3, V_GP=-1.0, V_PP=-0.5, h_P=2.0)
    nu = np.full((3, 3), 0.15)
    nu[fs.G, fs.P] = nu[fs.P, fs.G] = 0.0
    eng = _compare_stationary(p, (fs.G, fs.P, fs.E), 300_000, nu_flip=nu,
                              label="restricted 4x2  ")
    assert eng.nu_flip[fs.G, fs.P] == 0.0


def test_asymmetric_rates_refused():
    p = _params(4, 2, V_GG=-2.0, h_G=1.5, p_flip=0.3)
    lat = fs.build_lattice(4, 2)
    nu = np.full((3, 3), 0.15)
    nu[fs.E, fs.G] = 0.3                      # binding faster than unbinding: wrong equilibrium
    try:
        bk.Engine(p, lat, np.full(8, fs.E, dtype=np.int8), nu_flip=nu)
    except ValueError:
        return
    raise AssertionError("an asymmetric nu_flip was accepted")


def test_nonlocal_leftover_refused():
    p = _params(4, 4, V_GG=-2.0, h_G=2.7, p_flip=0.3)
    p.p_local_swap, p.p_nonlocal_swap = 0.5, 0.2
    try:
        bk.default_rates(p, 3)
    except ValueError:
        return
    raise AssertionError("a run with nonlocal swaps was accepted")


def test_free_diffusion_clock():
    """One Gag alone: 2 p_local hops per sweep (the factor 2 of budding_scan's clock), each of
    unit length, so <r^2> = 2 t a^2 with t in sweeps."""
    p = _params(32, 32, V_GG=0.0, h_G=0.0, p_flip=0.0, h_P=0.0, ensemble="canonical", box=4)
    lat = fs.build_lattice(32, 32)
    # (a) the hop rate, from one long walk
    s = np.full(lat.nbr.shape[0], fs.E, dtype=np.int8)
    s[0] = fs.G
    fs.seed_numba(11)
    eng = bk.Engine(p, lat, s)
    T = 50_000
    eng.run(T)
    rate = eng.events[1] / T
    z = (rate - 2.0) / np.sqrt(2.0 / T)           # Poisson count
    print(f"    hops per sweep {rate:.4f}, expected 2 (z {z:+.2f})")
    assert abs(z) < Z_MAX
    assert eng.events[0] == 0
    # (b) the displacement, from many short walks (short: the minimum image must not saturate)
    rng = np.random.default_rng(5)
    d2, t = [], 5
    for w in range(800):
        s = np.full(lat.nbr.shape[0], fs.E, dtype=np.int8)
        start = int(rng.integers(s.size))
        s[start] = fs.G
        fs.seed_numba(100 + w)
        bk.Engine(p, lat, s).run(t)
        d = lat.xy[int(np.flatnonzero(s == fs.G)[0])] - lat.xy[start]
        Lx, Ly = lat.box_size
        d[0] -= Lx * round(d[0] / Lx)
        d[1] -= Ly * round(d[1] / Ly)
        d2.append(float(d @ d))
    d2 = np.array(d2)
    z = (d2.mean() - 2.0 * t) / (d2.std(ddof=1) / np.sqrt(d2.size))
    print(f"    <r^2> after {t} sweeps {d2.mean():.3f} a^2, expected {2.0 * t:.1f} (z {z:+.2f})")
    assert abs(z) < Z_MAX


def test_bookkeeping():
    """Counts, energy and the whole rate tree stay consistent with the configuration."""
    import budding_scan as bs
    for p in (_params(16, 16, V_GG=-4.0, h_G=5.0, p_flip=0.02, box=4),
              _params(16, 16, V_GG=-3.0, h_G=3.5, p_flip=0.05, V_GP=-1.5, V_PP=-0.7, h_P=4.0,
                      box=4)):
        lat = fs.build_lattice(p.n_rows, p.n_cols)
        s = bs.seed_disc(lat, 60)
        fs.seed_numba(3)
        eng = bk.Engine(p, lat, s)
        for _ in range(5):
            eng.run(200)
            eng.check()
        print(f"    {eng.events.sum()} moves, counts {eng.counts.tolist()}, energy consistent")


def _replicas_metropolis(p, s0, times, n_rep, seed0):
    lat = fs.build_lattice(p.n_rows, p.n_cols)
    V, h = fs.energy_tables(p)
    ptr, idx = fs.swap_partner_table(lat.nbr, 1, 1)
    nG = np.empty((n_rep, len(times)))
    En = np.empty((n_rep, len(times)))
    for r in range(n_rep):
        s = s0.copy()
        fs.seed_numba(seed0 + r)
        counts = np.bincount(s, minlength=3).astype(np.int64)
        acc = np.zeros((3, 3), np.int64)
        E, t_prev = fs.total_energy(s, lat.bonds, V, h), 0
        for k, t in enumerate(times):
            if t > t_prev:
                E += fs.mc_sweeps(s, lat.nbr, ptr, idx, V, h, 1.0 / p.T, p.p_flip,
                                  p.p_local_swap, t - t_prev, counts, acc)
            t_prev = t
            nG[r, k] = counts[fs.G]
            En[r, k] = E
    return nG, En


def _replicas_kmc(p, s0, times, n_rep, seed0):
    lat = fs.build_lattice(p.n_rows, p.n_cols)
    nG = np.empty((n_rep, len(times)))
    En = np.empty((n_rep, len(times)))
    for r in range(n_rep):
        s = s0.copy()
        fs.seed_numba(seed0 + r)
        eng = bk.Engine(p, lat, s)
        t_prev = 0
        for k, t in enumerate(times):
            if t > t_prev:
                eng.run(t - t_prev)
            t_prev = t
            nG[r, k] = eng.counts[fs.G]
            En[r, k] = eng.energy
        eng.check()
    return nG, En


def test_dynamics_match_full_simulator():
    """THE test of the clock: a seeded island evolving under both engines."""
    import budding_scan as bs
    p = _params(16, 16, V_GG=-4.0, h_G=5.0, p_flip=0.02, box=4)     # |V| 4, Delta 1
    lat = fs.build_lattice(16, 16)
    s0 = bs.seed_disc(lat, 40)
    times = [0, 10, 25, 50, 100, 200]
    n_rep = 300
    t0 = time.time()
    gm, em = _replicas_metropolis(p, s0, times, n_rep, 1000)
    t1 = time.time()
    gk, ek = _replicas_kmc(p, s0, times, n_rep, 5000)
    t2 = time.time()
    print(f"    {n_rep} replicas each: full_simulator {t1 - t0:.1f} s, KMC {t2 - t1:.1f} s")
    print("    sweep   <N_G> full_sim     <N_G> KMC        z  |   <E> full_sim      <E> KMC        z")
    for k, t in enumerate(times):
        if t == 0:
            continue
        row = f"    {t:5d}"
        for a, b in ((gm[:, k], gk[:, k]), (em[:, k], ek[:, k])):
            se = np.sqrt(a.var(ddof=1) / n_rep + b.var(ddof=1) / n_rep)
            z = (b.mean() - a.mean()) / se
            row += f"  {a.mean():9.2f} {b.mean():12.2f} {z:+8.2f}  |"
            assert abs(z) < Z_MAX, (t, a.mean(), b.mean(), z)
            r = b.std(ddof=1) / a.std(ddof=1)
            assert 0.7 < r < 1.43, ("spread differs", t, r)
        print(row)


# =============================================================================
# 5. the membrane-tension term
def test_exact_tension_two_species():
    """G + E on 4x4 with c n^2, strong enough to pull <N_G> well below its value without it."""
    p = _params(4, 4, V_GG=-2.0, h_G=2.7, p_flip=0.3)
    _compare_stationary(p, (fs.G, fs.E), 300_000, label="tension G+E 4x4  ", tau=0.8)


def test_exact_tension_three_species():
    """G + P + E on 4x2: the term counts G and P alike (both are in the bud)."""
    p = _params(4, 2, V_GG=-2.0, h_G=1.5, p_flip=0.3, V_GP=-1.0, V_PP=-0.5, h_P=2.0)
    _compare_stationary(p, (fs.G, fs.P, fs.E), 300_000, label="tension G+P+E 4x2  ", tau=1.2)


def test_bookkeeping_tension():
    import budding_scan as bs
    p = _params(16, 16, V_GG=-3.0, h_G=3.5, p_flip=0.05, V_GP=-1.5, V_PP=-0.7, h_P=4.0, box=4)
    lat = fs.build_lattice(16, 16)
    s = bs.seed_disc(lat, 60)
    fs.seed_numba(4)
    eng = bk.Engine(p, lat, s, tau=1.0, n_shell=256)
    for _ in range(5):
        eng.run(100)
        eng.check()
    print(f"    {eng.events.sum()} moves, n_occ {eng.n_occ}, tension energy "
          f"{eng.tension_energy():.2f}, all consistent")


@njit(cache=True)
def _metropolis_tension(s, nbr, V, h, beta, p_flip, n_sweeps, counts, c_glob):
    """Reference: full_simulator.mc_sweeps' proposals (flip to one of the two other states;
    otherwise swap with a random neighbour), plus c_glob * n_occ^2 in every flip."""
    N = s.shape[0]
    z = nbr.shape[1]
    n_occ = N - counts[2]
    dE_total = 0.0
    for _ in range(n_sweeps * N):
        if np.random.random() < p_flip:
            i = np.random.randint(0, N)
            old = s[i]
            new = (old + 1 + np.random.randint(0, 2)) % 3
            dE = delta_flip(i, new, s, nbr, V, h)
            if old == 2 and new != 2:
                dE += c_glob * (2 * n_occ + 1)
            elif old != 2 and new == 2:
                dE += c_glob * (1 - 2 * n_occ)
            if dE <= 0.0 or np.random.random() < np.exp(-beta * dE):
                s[i] = new
                counts[old] -= 1
                counts[new] += 1
                if old == 2:
                    n_occ += 1
                elif new == 2:
                    n_occ -= 1
                dE_total += dE
        else:
            i = np.random.randint(0, N)
            j = nbr[i, np.random.randint(0, z)]
            if s[i] == s[j]:
                continue
            dE = delta_swap(i, j, s, nbr, V)
            if dE <= 0.0 or np.random.random() < np.exp(-beta * dE):
                tmp = s[i]
                s[i] = s[j]
                s[j] = tmp
                dE_total += dE
    return dE_total


def test_dynamics_tension_match_reference():
    """Growth that the tension term stalls near f ~ Delta / (2 tau) ~ 0.5: both engines."""
    import budding_scan as bs
    p = _params(16, 16, V_GG=-3.0, h_G=3.5, p_flip=0.05, box=4)    # Delta = 1
    tau, n_shell = 1.0, 256
    lat = fs.build_lattice(16, 16)
    V, h = fs.energy_tables(p)
    s0 = bs.seed_disc(lat, 40)
    times = [0, 25, 50, 100, 200, 400]
    n_rep = 200
    gm, gk = np.empty((n_rep, len(times))), np.empty((n_rep, len(times)))
    em, ek = np.empty((n_rep, len(times))), np.empty((n_rep, len(times)))
    c = tau / n_shell
    for r in range(n_rep):
        s = s0.copy()
        fs.seed_numba(3000 + r)
        counts = np.bincount(s, minlength=3).astype(np.int64)
        E = fs.total_energy(s, lat.bonds, V, h) + c * (counts[0] + counts[1]) ** 2
        tp = 0
        for k, t in enumerate(times):
            if t > tp:
                E += _metropolis_tension(s, lat.nbr, V, h, 1.0, p.p_flip, t - tp, counts, c)
            tp = t
            gm[r, k], em[r, k] = counts[fs.G], E
        s = s0.copy()
        fs.seed_numba(9000 + r)
        eng = bk.Engine(p, lat, s, tau=tau, n_shell=n_shell)
        tp = 0
        for k, t in enumerate(times):
            if t > tp:
                eng.run(t - tp)
            tp = t
            gk[r, k], ek[r, k] = eng.counts[fs.G], eng.energy
        if r % 50 == 0:
            eng.check()
    print("    sweep   <N_G> Metropolis   <N_G> KMC      z  |   <E> Metropolis    <E> KMC       z")
    for k, t in enumerate(times):
        if t == 0:
            continue
        row = f"    {t:5d}"
        for a, b in ((gm[:, k], gk[:, k]), (em[:, k], ek[:, k])):
            se = np.sqrt(a.var(ddof=1) / n_rep + b.var(ddof=1) / n_rep)
            z = (b.mean() - a.mean()) / se
            row += f"  {a.mean():9.2f} {b.mean():12.2f} {z:+7.2f}  |"
            assert abs(z) < Z_MAX, (t, a.mean(), b.mean(), z)
        print(row)
    print(f"    (stall predicted near n ~ {n_shell / 2:.0f} for Delta = 1, tau = 1; "
          f"reached {gk[:, -1].mean():.0f} at {times[-1]} sweeps)")


# =============================================================================
# 6. arrival proportional to concentration
def _nu_no_conversion(v=0.15):
    nu = np.full((3, 3), v)
    nu[fs.G, fs.P] = nu[fs.P, fs.G] = 0.0             # no direct G <-> P (Luc: not physical)
    return nu


def test_exact_concentration_arrival():
    """Arbitrary ell for G AND P (purely kinetic): the equilibrium must not move."""
    p = _params(4, 2, V_GG=-2.0, h_G=1.5, p_flip=0.3, V_GP=-1.5, V_PP=-0.5, h_P=2.6)
    _compare_stationary(p, (fs.G, fs.P, fs.E), 300_000, nu_flip=_nu_no_conversion(),
                        label="log_conc 4x2  ", log_conc=[-0.7, -2.0, 0.0])


def test_exact_concentration_arrival_with_tension():
    p = _params(4, 2, V_GG=-2.0, h_G=1.5, p_flip=0.3, V_GP=-1.5, V_PP=-0.5, h_P=2.6)
    _compare_stationary(p, (fs.G, fs.P, fs.E), 300_000, nu_flip=_nu_no_conversion(),
                        label="log_conc+tension 4x2  ", tau=1.2, log_conc=[0.0, -np.log(19), 0.0])


def test_bookkeeping_everything_on():
    """Three species, tension, concentration-proportional arrival, no conversion."""
    import budding_scan as bs
    p = _params(16, 16, V_GG=-4.0, h_G=5.0, p_flip=0.05, V_GP=-3.5, V_PP=-3.5,
                h_P=5.0 + np.log(19), box=4)
    lat = fs.build_lattice(16, 16)
    s = bs.seed_disc(lat, 60)
    fs.seed_numba(8)
    eng = bk.Engine(p, lat, s, nu_flip=_nu_no_conversion(0.025), tau=1.0, n_shell=256,
                    log_conc=[0.0, -np.log(19), 0.0])
    for _ in range(5):
        eng.run(200)
        eng.check()
    print(f"    {eng.events.sum()} moves, counts {eng.counts.tolist()}, all consistent")


def test_log_conc_refused_on_empty():
    p = _params(4, 2, V_GG=-2.0, h_G=1.5, p_flip=0.3)
    try:
        bk.Engine(p, fs.build_lattice(4, 2), np.full(8, fs.E, dtype=np.int8),
                  log_conc=[0.0, 0.0, 1.0])
    except ValueError:
        return
    raise AssertionError("a log_conc on the empty state was accepted")


# 7. Luc's labels (D-B07): the barrier E_a for p_flip, and the Gag-Pol--empty penalty V_PE
def test_ea_is_p_flip_relabelled():
    """E_a = ln(4 p_local / p_flip) and back, exactly; plain MH's 50/50 is E_a = ln 4."""
    import budding_scan as bs
    for pf in (1e-7, 1.65e-5, 2.68e-5, 1e-3, 0.5, 0.9):
        assert abs(bs.p_flip_from_Ea(bs.Ea_from_p_flip(pf)) / pf - 1) < 1e-12, pf
    assert abs(bs.Ea_from_p_flip(0.5) - np.log(4)) < 1e-12
    dwell = bs.T_HOP_S * np.exp(bs.Ea_from_p_flip(1.65e-5))     # lone Gag, 40% point
    assert 5.0 < dwell < 5.2, dwell
    r = bs.resolve_spec(dict(V_GG=4.0, Delta=1.0, E_a=bs.Ea_from_p_flip(1.65e-5)))
    assert abs(r["p_flip"] / 1.65e-5 - 1) < 1e-12
    for bad in (dict(V_GG=4.0), dict(V_GG=4.0, p_flip=1e-5, E_a=12.0)):
        try:
            bs.resolve_spec(bad)
        except ValueError:
            continue
        raise AssertionError(f"resolve_spec accepted {bad}")
    print(f"    round trip exact; 50/50 = ln 4; lone-Gag dwell {dwell:.2f} s at p_flip 1.65e-5")


def test_v_pe_gauge_exact():
    """Luc's co-assembly label: a Gag-Pol--empty contact costs V_PE and h_P = h_G + ln r is kept.
    make_params maps it into the engine's V_PE = 0 gauge: every energy must be identical."""
    import budding_scan as bs
    lat = fs.build_lattice(8, 8)
    rng = np.random.default_rng(3)
    for V_GP, V_PE in ((-4.0, 0.0), (-3.0, 2.0), (-5.0, 6.0)):
        V_PP = V_PE                                   # Luc: only Gag stabilises Gag-Pol
        p = bs.make_params(4.0, 1.0, 1e-5, 8, 8, V_GP=V_GP, V_PP=V_PP, pol_ratio=20.0,
                           V_PE=V_PE)
        V_eng, h_eng = fs.energy_tables(p)
        V_luc, h_luc = np.zeros((3, 3)), np.zeros(3)
        V_luc[fs.G, fs.G] = -4.0
        V_luc[fs.G, fs.P] = V_luc[fs.P, fs.G] = V_GP
        V_luc[fs.P, fs.P] = V_PP
        V_luc[fs.P, fs.E] = V_luc[fs.E, fs.P] = V_PE
        h_luc[fs.G], h_luc[fs.P] = 5.0, 5.0 + np.log(20.0)
        worst = 0.0
        for _ in range(200):
            s = rng.choice(np.array([fs.G, fs.P, fs.E]), size=64, p=[0.4, 0.2, 0.4])
            worst = max(worst, abs(fs.total_energy(s, lat.bonds, V_eng, h_eng)
                                   - fs.total_energy(s, lat.bonds, V_luc, h_luc)))
        assert worst < 1e-9, (V_GP, V_PE, worst)
    a = bs.make_params(4.0, 1.0, 1e-5, 8, 8, V_GP=-4.0, V_PP=-4.0, pol_ratio=20.0)
    b = bs.make_params(4.0, 1.0, 1e-5, 8, 8, V_GP=-4.0, V_PP=-4.0, pol_ratio=20.0, V_PE=0.0)
    assert (a.V_GP, a.V_PP, a.h_P) == (b.V_GP, b.V_PP, b.h_P)
    print("    energies identical in both labellings; V_PE = 0 reproduces the old parameters")


def test_run_spec_with_ea_and_v_pe():
    """End to end through budding_scan._run_spec with a pass-2 style spec (E_a, V_PE = V_PP,
    Gag-Pol, concentration arrival, tension): it runs, and the saved spec carries both."""
    import json
    import tempfile
    import budding_scan as bs
    spec = dict(V_GG=4.0, Delta=1.0, E_a=bs.Ea_from_p_flip(0.01), tau=1.25, n_rows=16,
                n_cols=16, n_seed=30, init="disc", max_sweeps=300, chunk=100, stop_frac=None,
                seed=1, engine="kmc", V_GP=-4.0, V_PP=2.0, V_PE=2.0, pol_ratio=20.0,
                arrival="concentration", max_snaps=5)
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "runs").mkdir()
        res = bs._run_spec(spec, d)
        assert res["status"] == "ok", res.get("traceback", res["status"])
        saved = json.loads((Path(d) / "runs" / f"{bs.run_id(spec)}.json").read_text())
    sp, pr = saved["spec"], saved["params"]
    assert abs(sp["p_flip"] - 0.01) < 1e-12 and abs(sp["E_a"] - spec["E_a"]) < 1e-12
    assert abs(pr["V_GP"] - (-6.0)) < 1e-12 and abs(pr["V_PP"] - (-2.0)) < 1e-12
    assert abs(pr["h_P"] - (5.0 + np.log(20.0) + 6.0)) < 1e-12
    print(f"    ran {saved['sweeps_done']} sweeps; engine V_GP {pr['V_GP']}, V_PP {pr['V_PP']}, "
          f"h_P {pr['h_P']:.3f}; n_P final {saved.get('final_n_P')}")


# 8. D-B08 (Luc): no Gag <-> Gag-Pol EXCHANGE in the real runs (a per-pair swap prefactor)
def _nu_swap_no_exchange(p, z=3):
    ns = np.full((3, 3), 2.0 * p.p_local_swap / z)
    ns[fs.G, fs.P] = ns[fs.P, fs.G] = 0.0
    return ns


def _generator_check(p, nu_flip, nu_swap, tau, ell):
    """EXACT, no sampling: enumerate every state of a small lattice, take every transition rate
    from the engine's own rate functions (_flip_rate, _swap_rate), and test detailed balance
    pi_a r_ab = pi_b r_ba against the Boltzmann weights (tension included) for EVERY pair, plus
    that every state is reachable from the empty one.  Together: the stationary distribution IS
    Boltzmann.  (A sampled comparison needs error bars, and without exchange the small lattice
    mixes slowly enough that block errors come out too small -- seen 2026-12-09.)"""
    lat = fs.build_lattice(p.n_rows, p.n_cols, p.lattice)
    N = p.n_rows * p.n_cols
    V, h = fs.energy_tables(p)
    c_glob, ell = tau / N, np.array(ell, dtype=float)
    states = np.array(list(itertools.product((fs.G, fs.P, fs.E), repeat=N)), dtype=np.int8)
    index = {st.tobytes(): a for a, st in enumerate(states)}
    logpi = -np.array([fs.total_energy(st, lat.bonds, V, h)
                       + c_glob * int((st != fs.E).sum()) ** 2 for st in states]) / p.T
    rate = {}
    for a, st in enumerate(states):
        n_occ = int((st != fs.E).sum())
        for i in range(N):
            for new in range(3):
                if new != st[i]:
                    r = bk._flip_rate(i, new, st, lat.nbr, V, h, 1.0 / p.T, nu_flip, c_glob,
                                      n_occ, ell)
                    if r > 0:
                        t = st.copy()
                        t[i] = new
                        b = index[t.tobytes()]
                        rate[(a, b)] = rate.get((a, b), 0.0) + r
        for k in range(lat.bonds.shape[0]):
            r = bk._swap_rate(k, lat.bonds, st, lat.nbr, V, 1.0 / p.T, nu_swap)
            if r > 0:
                t = st.copy()
                i, j = lat.bonds[k]
                t[i], t[j] = st[j], st[i]
                b = index[t.tobytes()]
                rate[(a, b)] = rate.get((a, b), 0.0) + r
    worst, one_way = 0.0, 0
    for (a, b), r in rate.items():
        rb = rate.get((b, a), 0.0)
        if rb == 0.0:
            one_way += 1
        else:
            worst = max(worst, abs(np.log(r) + logpi[a] - np.log(rb) - logpi[b]))
    adj = {}
    for (a, b) in rate:
        adj.setdefault(a, []).append(b)
    start = index[np.full(N, fs.E, np.int8).tobytes()]
    seen, stack = {start}, [start]
    while stack:
        for v in adj.get(stack.pop(), []):
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return len(states), len(rate), worst, one_way, len(seen)


def test_exact_exchange_off():
    """Exchange off is a symmetric change of prefactors, so the equilibrium cannot move: checked
    EXACTLY (all 3^8 states, every transition) with three species, tension and concentration-
    proportional arrival, with exchange on and off."""
    p = _params(4, 2, V_GG=-2.0, h_G=1.5, p_flip=0.3, V_GP=-1.5, V_PP=-0.5, h_P=2.6)
    for exch in (True, False):
        ns = np.full((3, 3), 2.0 * p.p_local_swap / 3) if exch else _nu_swap_no_exchange(p)
        np.fill_diagonal(ns, 0.0)
        n_st, n_tr, worst, one_way, reach = _generator_check(
            p, _nu_no_conversion(), ns, tau=1.2, ell=[0.0, -np.log(20), 0.0])
        print(f"    exchange {'on ' if exch else 'off'}: {n_st} states, {n_tr} transitions, "
              f"max |log detailed-balance violation| {worst:.1e}, one-way {one_way}, "
              f"reachable {reach}/{n_st}")
        assert worst < 1e-10 and one_way == 0 and reach == n_st


def test_exchange_switch():
    """(a) the default prefactors reproduce the old scalar ones bit for bit; (b) with exchange
    off no Gag--Gag-Pol bond ever carries a swap rate, while the bookkeeping stays exact."""
    import budding_scan as bs
    p = _params(16, 16, V_GG=-4.0, h_G=5.0, p_flip=0.05, V_GP=-4.0, V_PP=-4.0,
                h_P=5.0 + np.log(20), box=4)
    lat = fs.build_lattice(16, 16)
    s0 = bs.seed_disc(lat, 80)
    rng = np.random.default_rng(5)
    s0[rng.choice(np.flatnonzero(s0 == fs.G), 12, replace=False)] = fs.P
    runs = []
    for ns in (None, np.full((3, 3), 2.0 * p.p_local_swap / 3)):
        s = s0.copy()
        fs.seed_numba(11)
        eng = bk.Engine(p, lat, s, nu_flip=_nu_no_conversion(0.025), tau=1.0, n_shell=256,
                        log_conc=[0.0, -np.log(20), 0.0], nu_swap=ns)
        eng.run(300)
        runs.append((s.copy(), eng.attempts, eng.events.copy()))
    assert np.array_equal(runs[0][0], runs[1][0]) and runs[0][1] == runs[1][1], \
        "explicit default prefactors changed the trajectory"
    s = s0.copy()
    fs.seed_numba(12)
    eng = bk.Engine(p, lat, s, nu_flip=_nu_no_conversion(0.025), tau=1.0, n_shell=256,
                    log_conc=[0.0, -np.log(20), 0.0], nu_swap=_nu_swap_no_exchange(p))
    n_gp_bonds = 0
    for _ in range(10):
        eng.run(30)
        eng.check()
        b = lat.bonds
        gp = ((s[b[:, 0]] == fs.G) & (s[b[:, 1]] == fs.P)) | \
             ((s[b[:, 0]] == fs.P) & (s[b[:, 1]] == fs.G))
        leaves = eng.tree[eng.m_pad + 3 * eng.N + np.flatnonzero(gp)]
        assert gp.any() and (leaves == 0.0).all(), "a Gag--Gag-Pol bond carries a swap rate"
        n_gp_bonds += int(gp.sum())
    print(f"    default prefactors: identical trajectory over {runs[0][1]} attempts; "
          f"exchange off: {n_gp_bonds} G-P bond checks, all rates 0, bookkeeping exact")


def test_run_spec_exchange_off():
    """The real-run settings end to end: E_a, V_PE, concentration arrival, tension, NO exchange."""
    import json
    import tempfile
    import budding_scan as bs
    spec = dict(V_GG=4.0, Delta=1.0, E_a=bs.Ea_from_p_flip(0.01), tau=1.25, n_rows=16,
                n_cols=16, n_seed=30, init="disc", max_sweeps=300, chunk=100, stop_frac=None,
                seed=2, engine="kmc", V_GP=-4.0, V_PP=2.0, V_PE=2.0, pol_ratio=20.0,
                arrival="concentration", max_snaps=5, exchange=False)
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "runs").mkdir()
        res = bs._run_spec(spec, d)
        assert res["status"] == "ok", res.get("traceback", res["status"])
        saved = json.loads((Path(d) / "runs" / f"{bs.run_id(spec)}.json").read_text())
    r = saved["rates_per_s"]
    assert saved["exchange"] is False and r["exchange_free"] == 0.0
    assert abs(r["hop_free"] * bs.T_HOP_S - 1.0) < 1e-3, r["hop_free"]     # the clock: 1/t_hop
    assert abs(r["pol_arrival_attempt"] * 20.0 / r["flip_attempt"] - 1.0) < 1e-12
    print(f"    rates (1/s): hop {r['hop_free']:.4g}, flip attempt {r['flip_attempt']:.4g}, "
          f"Gag-Pol arrival {r['pol_arrival_attempt']:.4g}, exchange {r['exchange_free']}")


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            t0 = time.time()
            print(f"{name}")
            fn()
            print(f"  ok ({time.time() - t0:.1f} s)")
