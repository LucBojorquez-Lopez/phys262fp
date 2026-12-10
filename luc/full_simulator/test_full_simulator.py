"""
Tests for full_simulator.py.

    python test_full_simulator.py       # runs everything and prints what was checked
    pytest -q test_full_simulator.py    # the same tests under pytest

The main checks compare Monte Carlo results with exact enumeration over every
configuration of tiny periodic lattices, for every move mix in both ensembles.
"""
import itertools
import sys
import tempfile
import time
from dataclasses import replace
from pathlib import Path

import numpy as np
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import full_simulator as fs  # noqa: E402

mc_sweeps = fs.mc_sweeps     # module-level name, so the jitted helper below can call it
Z_MAX = 4.0                  # allowed |MC - exact| in units of the MC standard error
Z_MAX_CONFIG = 4.5           # same, per configuration (up to 100 configurations are tested)
RMS_Z_MAX = 1.6              # rms of the per-configuration z-scores (about 1 if correct)
MAX_STATES_PER_CONFIG_TEST = 10_000   # larger state spaces are too sparsely visited


# =============================================================================
# Helpers
# =============================================================================

@njit
def sample_chain(s, nbr, part_ptr, part_idx, V, h, beta, p_flip, p_local, n_samples,
                 sweeps_per_sample, E0, counts, acc, weights):
    """Run the chain. After every `sweeps_per_sample` sweeps, record the energy, N_G,
    N_P and the configuration index sum_i s_i * weights_i."""
    En = E0
    Es = np.empty(n_samples)
    nG = np.empty(n_samples)
    nP = np.empty(n_samples)
    idx = np.empty(n_samples, np.int64)
    for k in range(n_samples):
        En += mc_sweeps(s, nbr, part_ptr, part_idx, V, h, beta, p_flip, p_local,
                        sweeps_per_sample, counts, acc)
        Es[k] = En
        nG[k] = counts[0]
        nP[k] = counts[1]
        ix = 0
        for i in range(s.shape[0]):
            ix += s[i] * weights[i]
        idx[k] = ix
    return Es, nG, nP, idx


def config_weights(N):
    """Index weights so that configuration index = row number in all_configs(N)."""
    return 3 ** np.arange(N - 1, -1, -1, dtype=np.int64)


def all_configs(N):
    """Every configuration of N sites, shape (3**N, N); row k has index k."""
    return np.indices((3,) * N).reshape(N, -1).T.astype(np.int8)


def canonical_configs(N, nG, nP):
    """Every configuration with exactly nG G's and nP P's (rest E)."""
    blocks = []
    for g in itertools.combinations(range(N), nG):
        rest = [i for i in range(N) if i not in g]
        pc = np.array(list(itertools.combinations(rest, nP)), dtype=np.int64).reshape(-1, nP)
        blk = np.full((len(pc), N), fs.E, dtype=np.int8)
        blk[:, list(g)] = fs.G
        if nP:
            blk[np.arange(len(pc))[:, None], pc] = fs.P
        blocks.append(blk)
    return np.concatenate(blocks)


def exact(confs, lat, V, h, T):
    """Boltzmann probabilities over the given configurations, and the exact averages.
    The energy here is computed independently of the numba code (numpy table lookups)."""
    En = (V[confs[:, lat.bonds[:, 0]], confs[:, lat.bonds[:, 1]]].sum(axis=1)
          + h[confs].sum(axis=1))
    w = np.exp(-(En - En.min()) / T)
    w /= w.sum()
    return w, {"E": w @ En, "N_G": w @ (confs == fs.G).sum(1), "N_P": w @ (confs == fs.P).sum(1)}


def mc(lat, V, h, T, p_flip, p_local, s0, n_samples, sweeps_per_sample, seed, d_range=(1, 1)):
    """Monte Carlo samples (E, N_G, N_P, configuration index) from the repo kernel."""
    s = s0.copy()
    fs.seed_numba(seed)
    counts = np.bincount(s, minlength=3).astype(np.int64)
    acc = np.zeros((3, 3), np.int64)
    E0 = fs.total_energy(s, lat.bonds, V, h)
    ptr, pidx = fs.swap_partner_table(lat.nbr, *d_range)
    Es, nG, nP, idx = sample_chain(s, lat.nbr, ptr, pidx, V, h, 1.0 / T, p_flip, p_local, n_samples,
                                   sweeps_per_sample, E0, counts, acc,
                                   config_weights(len(s)))
    assert abs(Es[-1] - fs.total_energy(s, lat.bonds, V, h)) < 1e-9, "running energy drifted"
    assert np.array_equal(counts, np.bincount(s, minlength=3)), "counts out of sync"
    return {"E": Es, "N_G": nG, "N_P": nP}, idx


def z_score(x, exact_value, n_blocks=50):
    n = len(x) // n_blocks
    blocks = x[: n * n_blocks].reshape(n_blocks, n).mean(axis=1)
    se = blocks.std(ddof=1) / np.sqrt(n_blocks)
    return (x.mean() - exact_value) / se


def config_z_scores(idx, conf_index, w, coverage=0.9, max_configs=100, n_batches=100):
    """Compare how often MC visits each of the most probable configurations with its exact
    probability. Uses enough configurations to cover `coverage` of the probability (at most
    `max_configs`). Errors come from batch means, so they stay valid when successive samples
    are correlated. Returns the z-scores and the probability mass they cover."""
    pos = np.searchsorted(conf_index, idx)
    assert np.all(conf_index[np.minimum(pos, len(conf_index) - 1)] == idx), \
        "MC visited a configuration outside the ensemble"
    order = np.argsort(w)[::-1]
    K = min(max_configs, int(np.searchsorted(np.cumsum(w[order]), coverage)) + 1)
    batches = pos[: len(pos) // n_batches * n_batches].reshape(n_batches, -1)
    z = []
    for k in order[:K]:
        freq = (batches == k).mean(axis=1)
        se = freq.std(ddof=1) / np.sqrt(n_batches)
        z.append((freq.mean() - w[k]) / se if se > 0 else (0.0 if freq.mean() == w[k] else np.inf))
    return np.array(z), w[order[:K]].sum()


def check_configs(idx, conf_index, w):
    """Per-configuration test: no single z beyond Z_MAX_CONFIG, and the rms z near 1."""
    z, mass = config_z_scores(idx, conf_index, w)
    rms = float(np.sqrt(np.mean(z ** 2)))
    ok = np.max(np.abs(z)) < Z_MAX_CONFIG and rms < RMS_Z_MAX
    return ok, f"{len(z)} most likely configurations ({100 * mass:.0f}% of probability): " \
               f"max |z| = {np.max(np.abs(z)):.2f}, rms z = {rms:.2f}"


def standard_tables(V_GP, V_PP, h_G=0.0, h_P=0.0, ensemble="grand_canonical"):
    return fs.energy_tables(fs.Params(ensemble=ensemble, V_GP=V_GP, V_PP=V_PP, h_G=h_G, h_P=h_P,
                                      p_flip=0.0 if ensemble == "canonical" else 0.5))


# =============================================================================
# Tests
# =============================================================================

def test_geometry():
    for n_rows, n_cols in [(4, 2), (4, 4), (6, 4), (8, 8), (16, 12)]:
        lat = fs.build_lattice(n_rows, n_cols)
        N = n_rows * n_cols
        for i in range(N):
            assert len(set(lat.nbr[i].tolist())) == 3 and i not in lat.nbr[i]
            for j in lat.nbr[i]:
                assert i in lat.nbr[j]
        bset = {frozenset(b) for b in lat.bonds.tolist()}
        assert len(lat.bonds) == 3 * N // 2 == len(bset)
        assert bset == {frozenset((i, int(j))) for i in range(N) for j in lat.nbr[i]}
        parity = (np.arange(N) // n_cols + np.arange(N) % n_cols) % 2
        assert np.all(parity[lat.bonds[:, 0]] != parity[lat.bonds[:, 1]])      # bipartite
        Lx, Ly = lat.box_size
        d = lat.xy[:, None, :] - lat.xy[None, :, :]
        d[..., 0] -= Lx * np.round(d[..., 0] / Lx)
        d[..., 1] -= Ly * np.round(d[..., 1] / Ly)
        dist = np.hypot(d[..., 0], d[..., 1])
        A = np.zeros((N, N), bool)
        A[lat.bonds[:, 0], lat.bonds[:, 1]] = True
        A |= A.T
        assert np.allclose(dist[A], 1.0)
        if n_rows >= 6 and n_cols >= 4:          # tiny cells have close periodic images
            assert dist[~A & ~np.eye(N, dtype=bool)].min() > 1.7
    print("geometry: every site has 3 distinct, symmetric neighbours; 3N/2 unique bonds; "
          "bipartite; bonds have length 1 (minimum image); non-neighbours are >= sqrt(3) apart")


def test_energy_changes():
    rng = np.random.default_rng(1)
    lat = fs.build_lattice(8, 6)
    N = lat.nbr.shape[0]
    A = rng.normal(size=(3, 3))
    V, h = (A + A.T) / 2, rng.normal(size=3)               # general tables, not just standard
    s = rng.integers(0, 3, N).astype(np.int8)
    worst = [0.0, 0.0, 0.0]
    for trial in range(6000):
        kind = trial % 3
        E0 = fs.total_energy(s, lat.bonds, V, h)
        t = s.copy()
        if kind == 0:
            i = int(rng.integers(N))
            new = (int(s[i]) + 1 + int(rng.integers(2))) % 3
            dE = fs.delta_flip(i, new, s, lat.nbr, V, h)
            t[i] = new
        else:
            i = int(rng.integers(N))
            j = int(lat.nbr[i, rng.integers(3)]) if kind == 1 else int(rng.integers(N))
            dE = fs.delta_swap(i, j, s, lat.nbr, V)
            t[i], t[j] = s[j], s[i]
        worst[kind] = max(worst[kind], abs(fs.total_energy(t, lat.bonds, V, h) - E0 - dE))
        if rng.random() < 0.5:
            s = t
    assert max(worst) < 1e-10
    print(f"energy changes: flip, local swap and nonlocal swap match a full recomputation "
          f"(2000 moves each, general V and h; max error {max(worst):.1e})")


GC_MIXES = {"flips only": (1.0, 0.0), "flips + local swaps": (0.5, 0.5),
            "flips + nonlocal swaps": (0.5, 0.0), "all three": (0.4, 0.3)}   # (p_flip, p_local)
CANONICAL_MIXES = {"local swaps only": (0.0, 1.0), "nonlocal swaps only": (0.0, 0.0),
                   "local + nonlocal": (0.0, 0.5)}


def test_exact_grand_canonical():
    rng = np.random.default_rng(2)
    A = rng.normal(size=(3, 3))
    cases = [
        ("4x2, standard parameters, T=0.7", (4, 2), *standard_tables(-0.4, -0.7, 0.9, 1.2), 0.7),
        ("6x2, standard parameters, T=1.5", (6, 2), *standard_tables(-0.4, -0.7, 0.9, 1.2), 1.5),
        ("4x2, general V and h, T=1.0", (4, 2), (A + A.T) / 2, rng.normal(size=3), 1.0),
    ]
    worst_z = 0.0
    for label, (n_rows, n_cols), V, h, T in cases:
        lat = fs.build_lattice(n_rows, n_cols)
        N = n_rows * n_cols
        confs = all_configs(N)
        w, ex = exact(confs, lat, V, h, T)
        s0 = rng.integers(0, 3, N).astype(np.int8)
        print(f"  grand canonical, {label} ({len(confs)} configurations):")
        for k, (mix, (pf, pl)) in enumerate(GC_MIXES.items()):
            n_samples = 1_000_000 if N <= 8 else 300_000
            obs, idx = mc(lat, V, h, T, pf, pl, s0, n_samples, 2, seed=100 + k)
            z = {name: z_score(obs[name], ex[name]) for name in ex}
            worst_z = max(worst_z, *map(abs, z.values()))
            print(f"    {mix:24s} z(E, N_G, N_P) = ({z['E']:+5.2f}, {z['N_G']:+5.2f}, "
                  f"{z['N_P']:+5.2f})")
            assert max(map(abs, z.values())) < Z_MAX, (label, mix, z)
            if len(confs) <= MAX_STATES_PER_CONFIG_TEST:
                ok, msg = check_configs(idx, np.arange(len(confs)), w)
                print(f"    {'':24s} {msg}")
                assert ok, (label, mix, msg)
    print(f"grand canonical vs exact enumeration: all mixes pass (worst |z| of averages = "
          f"{worst_z:.2f}; per-configuration probabilities also match on the 8-site lattices)")


def test_exact_canonical():
    rng = np.random.default_rng(3)
    cases = [
        ("4x4, 6 G / 3 P / 7 E, T=0.6", (4, 4), (6, 3), 0.6),
        ("4x4, 6 G / 3 P / 7 E, T=1.5", (4, 4), (6, 3), 1.5),
        ("4x2, 3 G / 2 P / 3 E, T=0.8", (4, 2), (3, 2), 0.8),
    ]
    V, h = standard_tables(-0.4, -0.7, ensemble="canonical")
    worst_z = 0.0
    for label, (n_rows, n_cols), (nG, nP), T in cases:
        lat = fs.build_lattice(n_rows, n_cols)
        N = n_rows * n_cols
        confs = canonical_configs(N, nG, nP)
        w, ex = exact(confs, lat, V, h, T)
        conf_index = confs.astype(np.int64) @ config_weights(N)
        order = np.argsort(conf_index)
        conf_index, w = conf_index[order], w[order]
        s0 = confs[rng.integers(len(confs))].copy()
        print(f"  canonical, {label} ({len(confs)} configurations):")
        for k, (mix, (pf, pl)) in enumerate(CANONICAL_MIXES.items()):
            obs, idx = mc(lat, V, h, T, pf, pl, s0, 300_000, 2, seed=200 + k)
            assert np.all(obs["N_G"] == nG) and np.all(obs["N_P"] == nP)
            zE = z_score(obs["E"], ex["E"])
            worst_z = max(worst_z, abs(zE))
            print(f"    {mix:24s} z(E) = {zE:+5.2f}")
            assert abs(zE) < Z_MAX, (label, mix, zE)
            if len(confs) <= MAX_STATES_PER_CONFIG_TEST:
                ok, msg = check_configs(idx, conf_index, w)
                print(f"    {'':24s} {msg}")
                assert ok, (label, mix, msg)
    print(f"canonical vs exact enumeration: all mixes pass, particle numbers conserved "
          f"(worst |z| of averages = {worst_z:.2f}; per-configuration probabilities also "
          f"match on the 8-site lattice)")


def test_square_geometry():
    """lattice="square" (added 2026-12-08): 4 distinct symmetric neighbours, 2N unique bonds,
    bipartite, bond length 1; the honeycomb default is unchanged."""
    for n_rows, n_cols in [(4, 4), (6, 4), (8, 8), (16, 12)]:
        lat = fs.build_lattice(n_rows, n_cols, "square")
        N = n_rows * n_cols
        assert lat.nbr.shape == (N, 4)
        for i in range(N):
            assert len(set(lat.nbr[i].tolist())) == 4 and i not in lat.nbr[i]
            for j in lat.nbr[i]:
                assert i in lat.nbr[j]
        bset = {frozenset(b) for b in lat.bonds.tolist()}
        assert len(lat.bonds) == 2 * N == len(bset)
        assert bset == {frozenset((i, int(j))) for i in range(N) for j in lat.nbr[i]}
        parity = (np.arange(N) // n_cols + np.arange(N) % n_cols) % 2
        assert np.all(parity[lat.bonds[:, 0]] != parity[lat.bonds[:, 1]])      # bipartite
        Lx, Ly = lat.box_size
        d = lat.xy[:, None, :] - lat.xy[None, :, :]
        d[..., 0] -= Lx * np.round(d[..., 0] / Lx)
        d[..., 1] -= Ly * np.round(d[..., 1] / Ly)
        dist = np.hypot(d[..., 0], d[..., 1])
        A = np.zeros((N, N), bool)
        A[lat.bonds[:, 0], lat.bonds[:, 1]] = True
        A |= A.T
        assert np.allclose(dist[A], 1.0)
        assert dist[~A & ~np.eye(N, dtype=bool)].min() > 1.4                    # sqrt(2)
    honey = fs.build_lattice(8, 6)
    assert np.array_equal(honey.nbr, fs.build_lattice(8, 6, "honeycomb").nbr)
    print("square geometry: every site has 4 distinct, symmetric neighbours; 2N unique bonds; "
          "bipartite; bond length 1; non-neighbours >= sqrt(2) apart; honeycomb default unchanged")


def test_square_energy_changes():
    rng = np.random.default_rng(11)
    lat = fs.build_lattice(8, 6, "square")
    N = lat.nbr.shape[0]
    A = rng.normal(size=(3, 3))
    V, h = (A + A.T) / 2, rng.normal(size=3)
    s = rng.integers(0, 3, N).astype(np.int8)
    worst = [0.0, 0.0, 0.0]
    for trial in range(6000):
        kind = trial % 3
        E0 = fs.total_energy(s, lat.bonds, V, h)
        t = s.copy()
        if kind == 0:
            i = int(rng.integers(N))
            new = (int(s[i]) + 1 + int(rng.integers(2))) % 3
            dE = fs.delta_flip(i, new, s, lat.nbr, V, h)
            t[i] = new
        else:
            i = int(rng.integers(N))
            j = int(lat.nbr[i, rng.integers(4)]) if kind == 1 else int(rng.integers(N))
            dE = fs.delta_swap(i, j, s, lat.nbr, V)
            t[i], t[j] = s[j], s[i]
        worst[kind] = max(worst[kind], abs(fs.total_energy(t, lat.bonds, V, h) - E0 - dE))
        if rng.random() < 0.5:
            s = t
    assert max(worst) < 1e-10
    print(f"square energy changes: flip, local swap and nonlocal swap match a full recomputation "
          f"(2000 moves each; max error {max(worst):.1e})")


def test_square_exact_canonical():
    """Canonical MC on the 4x4 square lattice against exact enumeration, including the couplings
    of Jeremy's case (V_GP -1.25, V_PP -2) used to compare with jeremy/abv_mc.py."""
    rng = np.random.default_rng(13)
    cases = [("4x4 square, 6 G / 3 P / 7 E, T=0.6, V_GP -0.4, V_PP -0.7", (6, 3), (-0.4, -0.7), 0.6),
             ("4x4 square, 4 G / 4 P / 8 E, T=0.5, V_GP -1.25, V_PP -2", (4, 4), (-1.25, -2.0), 0.5)]
    lat = fs.build_lattice(4, 4, "square")
    N = 16
    worst_z = 0.0
    for label, (nG, nP), (vgp, vpp), T in cases:
        V, h = standard_tables(vgp, vpp, ensemble="canonical")
        confs = canonical_configs(N, nG, nP)
        w, ex = exact(confs, lat, V, h, T)
        s0 = confs[rng.integers(len(confs))].copy()
        print(f"  canonical, {label} ({len(confs)} configurations):")
        for k, (mix, (pf, pl)) in enumerate(CANONICAL_MIXES.items()):
            obs, _ = mc(lat, V, h, T, pf, pl, s0, 300_000, 2, seed=300 + k)
            assert np.all(obs["N_G"] == nG) and np.all(obs["N_P"] == nP)
            zE = z_score(obs["E"], ex["E"])
            worst_z = max(worst_z, abs(zE))
            print(f"    {mix:24s} <E> = {obs['E'].mean():+.4f} vs exact {ex['E']:+.4f}, z = {zE:+5.2f}")
            assert abs(zE) < Z_MAX, (label, mix, zE)
    print(f"square lattice, canonical vs exact enumeration: all mixes pass (worst |z| = {worst_z:.2f})")


def test_triangular_geometry():
    """lattice="triangular" (added 2026-12-08): 6 distinct symmetric neighbours, 3N unique bonds,
    all of length 1, and NOT bipartite (it contains triangles, unlike the other two lattices)."""
    for n_rows, n_cols in [(4, 4), (6, 4), (8, 8), (12, 10)]:
        lat = fs.build_lattice(n_rows, n_cols, "triangular")
        N = n_rows * n_cols
        assert lat.nbr.shape == (N, 6)
        for i in range(N):
            assert len(set(lat.nbr[i].tolist())) == 6 and i not in lat.nbr[i]
            for j in lat.nbr[i]:
                assert i in lat.nbr[j]
        bset = {frozenset(b) for b in lat.bonds.tolist()}
        assert len(lat.bonds) == 3 * N == len(bset)
        assert bset == {frozenset((i, int(j))) for i in range(N) for j in lat.nbr[i]}
        # every bond has length 1 in the triangular metric |dr a1 + dc a2|^2 = dr^2 + dr dc + dc^2,
        # minimised over periodic images
        rr, cc = np.divmod(np.arange(N), n_cols)
        for i, j in lat.bonds.tolist():
            dr, dc = int(rr[i] - rr[j]), int(cc[i] - cc[j])
            d2 = min((dr + k * n_rows) ** 2 + (dr + k * n_rows) * (dc + l * n_cols)
                     + (dc + l * n_cols) ** 2
                     for k in (-1, 0, 1) for l in (-1, 0, 1))
            assert d2 == 1, (i, j, d2)
        # not bipartite: (r,c), (r+1,c) and (r,c+1) form a triangle
        i = 0
        a, b = int(lat.nbr[i, 0]), int(lat.nbr[i, 2])
        assert b in lat.nbr[a].tolist(), "triangular lattice should contain triangles"
        assert fs.LATTICES["triangular"] is False
    # the other two are bipartite, and the honeycomb default is untouched
    for kind in ("honeycomb", "square"):
        lat = fs.build_lattice(8, 6, kind)
        parity = (np.arange(48) // 6 + np.arange(48) % 6) % 2
        assert np.all(parity[lat.bonds[:, 0]] != parity[lat.bonds[:, 1]])
        assert fs.LATTICES[kind] is True
    print("triangular geometry: 6 distinct, symmetric neighbours; 3N unique bonds of length 1; "
          "contains triangles, so not bipartite; the other two lattices still are")


def test_triangular_exact_canonical():
    """Canonical MC on a small triangular lattice against exact enumeration, with the interaction
    ordering supplied by Luc (|V_GG| > |V_GP| > |V_PP|)."""
    rng = np.random.default_rng(17)
    lat = fs.build_lattice(4, 4, "triangular")
    N = 16
    V, h = standard_tables(-0.64, -0.45, ensemble="canonical")
    confs = canonical_configs(N, 5, 2)
    w, ex = exact(confs, lat, V, h, 0.6)
    s0 = confs[rng.integers(len(confs))].copy()
    worst = 0.0
    print(f"  canonical, 4x4 triangular, 5 G / 2 P / 9 E, T=0.6 ({len(confs)} configurations):")
    for k, (mix, (pf, pl)) in enumerate(CANONICAL_MIXES.items()):
        obs, _ = mc(lat, V, h, 0.6, pf, pl, s0, 300_000, 2, seed=400 + k)
        assert np.all(obs["N_G"] == 5) and np.all(obs["N_P"] == 2)
        zE = z_score(obs["E"], ex["E"])
        worst = max(worst, abs(zE))
        print(f"    {mix:24s} <E> = {obs['E'].mean():+.4f} vs exact {ex['E']:+.4f}, z = {zE:+5.2f}")
        assert abs(zE) < Z_MAX, (mix, zE)
    # distance-2 swaps alone DO equilibrate here: the lattice is not bipartite, so validate()
    # must not raise (it does for the honeycomb and square lattices)
    kw = dict(ensemble="canonical", p_flip=0.0, p_local_swap=1.0, p_nonlocal_swap=0.0,
              swap_d_min=2, swap_d_max=2, n_rows=8, n_cols=8, box=4)
    fs.validate(fs.Params(lattice="triangular", **kw))
    for kind in ("honeycomb", "square"):
        try:
            fs.validate(fs.Params(lattice=kind, **kw))
        except ValueError:
            continue
        raise AssertionError(f"{kind} is bipartite; even-distance swaps should be refused")
    print(f"triangular, canonical vs exact enumeration: all mixes pass (worst |z| = {worst:.2f}); "
          f"even-distance swaps allowed here but still refused on the bipartite lattices")


def test_noninteracting_limit():
    """With all bond energies 0, sites are independent: x_a = exp(-h_a/T) / sum_b exp(-h_b/T)."""
    p = fs.Params(n_rows=32, n_cols=32, V_GG=0.0, V_GP=0.0, V_PP=0.0, h_G=0.3, h_P=-0.2,
                  T=0.8, equil_sweeps=200, measure_sweeps=4000, sample_every=10, seed=5)
    res = fs.run(p, verbose=False)
    wts = np.exp(-np.array([p.h_G, p.h_P, 0.0]) / p.T)
    expected = wts / wts.sum()
    z = [(res["mean_fractions"][a] - expected[a]) / res["mean_fractions_err"][a] for a in range(3)]
    assert max(map(abs, z)) < Z_MAX, z
    print(f"non-interacting limit: fractions {np.round(res['mean_fractions'], 4)} vs exact "
          f"{np.round(expected, 4)} (z = {', '.join(f'{v:+.2f}' for v in z)})")


def test_box_histogram():
    rng = np.random.default_rng(4)
    n_rows, n_cols, b = 16, 12, 4
    s = rng.integers(0, 3, n_rows * n_cols).astype(np.int8)
    hist = np.zeros((b * b + 1, b * b + 1), np.int64)
    fs.add_box_counts(s, n_rows, n_cols, b, hist)
    blocks = s.reshape(n_rows // b, b, n_cols // b, b)
    expected = np.zeros_like(hist)
    np.add.at(expected, ((blocks == fs.G).sum(axis=(1, 3)).ravel(),
                         (blocks == fs.P).sum(axis=(1, 3)).ravel()), 1)
    assert np.array_equal(hist, expected)
    print("box histogram: matches an independent numpy computation")


def test_run_driver():
    base = fs.Params(n_rows=16, n_cols=16, equil_sweeps=200, measure_sweeps=1000,
                     sample_every=10, snapshot_every=200, check_every=100, box=4)
    can = fs.run(replace(base, ensemble="canonical", p_flip=0.0, p_local_swap=0.5,
                         p_nonlocal_swap=0.5, T=0.5, x_G=0.4, x_P=0.1), verbose=False)
    assert np.ptp(can["fractions"], axis=0).max() == 0.0          # numbers fixed
    assert can["composition_fluct"] == [0.0, 0.0, 0.0] and can["heat_capacity"] > 0
    n_meas = base.measure_sweeps // base.sample_every
    assert can["box_hist"].sum() == n_meas * (16 // 4) ** 2
    assert can["snapshots"].shape == (1 + 1200 // 200, 256)
    assert can["acceptance"]["flip"]["attempted"] == 0
    gc = fs.run(replace(base, T=0.5, h_G=0.5, h_P=1.0, x_G=0.2, x_P=0.2), verbose=False)
    assert np.ptp(gc["fractions"][:, 0]) > 0                       # numbers change
    again = fs.run(replace(base, T=0.5, h_G=0.5, h_P=1.0, x_G=0.2, x_P=0.2), verbose=False)
    other = fs.run(replace(base, T=0.5, h_G=0.5, h_P=1.0, x_G=0.2, x_P=0.2, seed=1),
                   verbose=False)
    assert np.array_equal(gc["energy"], again["energy"])           # reproducible
    assert not np.array_equal(gc["energy"], other["energy"])       # seed matters
    with tempfile.TemporaryDirectory() as tmp:
        loaded = fs.load(fs.save(gc, Path(tmp) / "run.npz"))
    assert np.array_equal(loaded["energy"], gc["energy"])
    assert loaded["params"] == gc["params"] and loaded["acceptance"] == gc["acceptance"]
    print("run driver: canonical numbers fixed, GC numbers move, energy checks pass, "
          "same seed reproduces, save/load round-trips")


def test_plotting_smoke():
    import matplotlib
    matplotlib.use("Agg")
    import plotting
    res = fs.run(fs.Params(n_rows=16, n_cols=16, ensemble="canonical", p_flip=0.0,
                           p_local_swap=0.5, p_nonlocal_swap=0.5, T=0.4, equil_sweeps=100,
                           measure_sweeps=200, snapshot_every=100, check_every=100, box=4),
                 verbose=False)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "summary.png"
        plotting.plot_summary(res, path)
        assert path.stat().st_size > 10_000
    print("plotting: summary figure renders")


def python_bfs_distances(nbr, src):
    """Independent (pure Python) graph distances from src to every site."""
    dist = {int(src): 0}
    frontier = [int(src)]
    while frontier:
        nxt = []
        for u in frontier:
            for v in nbr[u]:
                if int(v) not in dist:
                    dist[int(v)] = dist[u] + 1
                    nxt.append(int(v))
        frontier = nxt
    return dist


def test_swap_partners():
    lat = fs.build_lattice(16, 16)
    N = lat.nbr.shape[0]
    ptr, idx = fs.swap_partner_table(lat.nbr, 1, 1)
    assert np.array_equal(idx.reshape(N, 3), lat.nbr)          # d = 1: same order as nbr
    for d_min, d_max in [(2, 2), (3, 3), (1, 4), (2, 5)]:
        ptr, idx = fs.swap_partner_table(lat.nbr, d_min, d_max)
        expected_size = sum(3 * d for d in range(d_min, d_max + 1))   # shell d has 3d sites
        assert np.all(np.diff(ptr) == expected_size), (d_min, d_max)
        for i in (0, 1, 37, 200, N - 1):
            dist = python_bfs_distances(lat.nbr, i)
            want = {j for j, d in dist.items() if d_min <= d <= d_max}
            assert set(idx[ptr[i]:ptr[i + 1]].tolist()) == want
        pairs = {(i, int(j)) for i in range(N) for j in idx[ptr[i]:ptr[i + 1]]}
        assert all((j, i) in pairs for i, j in pairs)            # symmetric relation
    # bipartite: one even distance splits the lattice into the two sublattices
    assert fs.n_components(*fs.swap_partner_table(lat.nbr, 2, 2)) == 2
    assert fs.n_components(*fs.swap_partner_table(lat.nbr, 3, 3)) == 1
    assert fs.n_components(*fs.swap_partner_table(lat.nbr, 1, 2)) == 1
    print("swap partners: match an independent BFS; shell d has 3d sites; relation symmetric; "
          "exactly-2 swaps split the lattice into its two sublattices")


def test_even_distance_freezes_sublattices():
    """Why validate() refuses exactly-even-distance swaps in canonical runs: they conserve
    the number of each species on each sublattice."""
    rng = np.random.default_rng(6)
    lat = fs.build_lattice(16, 16)
    N = lat.nbr.shape[0]
    sub = (np.arange(N) // 16 + np.arange(N) % 16) % 2
    s = rng.integers(0, 3, N).astype(np.int8)
    before = [int(np.sum((s == a) & (sub == 0))) for a in range(3)]
    ptr, idx = fs.swap_partner_table(lat.nbr, 2, 2)
    V, h = standard_tables(-0.4, -0.7, ensemble="canonical")
    acc = np.zeros((3, 3), np.int64)
    fs.seed_numba(1)
    fs.mc_sweeps(s, lat.nbr, ptr, idx, V, h, 1.0, 0.0, 1.0, 200,
                 np.bincount(s, minlength=3).astype(np.int64), acc)
    after = [int(np.sum((s == a) & (sub == 0))) for a in range(3)]
    assert acc[1, 2] > 1000 and before == after
    print(f"even-distance swaps: {acc[1, 2]} accepted swaps, species counts on sublattice A "
          f"unchanged {before} -> {after}")


def test_exact_distance_swaps():
    """Swaps at distance d > 1 sample the same distributions (exact enumeration)."""
    rng = np.random.default_rng(7)
    worst_z = 0.0
    V, h = standard_tables(-0.4, -0.7, ensemble="canonical")
    cases = [("4x4, 6 G / 3 P / 7 E, T=0.6", (4, 4), (6, 3), 0.6, [(1, 2), (3, 3), (1, 3)]),
             # on the 8-site torus, exactly-3 swaps pair each site with a single partner
             # (4 separate pieces), so only ranges that connect the lattice are used there
             ("4x2, 3 G / 2 P / 3 E, T=0.8", (4, 2), (3, 2), 0.8, [(1, 2), (1, 3)])]
    for label, (n_rows, n_cols), (nG, nP), T, d_ranges in cases:
        lat = fs.build_lattice(n_rows, n_cols)
        N = n_rows * n_cols
        confs = canonical_configs(N, nG, nP)
        w, ex = exact(confs, lat, V, h, T)
        conf_index = confs.astype(np.int64) @ config_weights(N)
        order = np.argsort(conf_index)
        conf_index, w = conf_index[order], w[order]
        s0 = confs[rng.integers(len(confs))].copy()
        print(f"  canonical, {label}, local swaps only:")
        for k, d_range in enumerate(d_ranges):
            assert fs.n_components(*fs.swap_partner_table(lat.nbr, *d_range)) == 1
            obs, idx = mc(lat, V, h, T, 0.0, 1.0, s0, 300_000, 2, seed=300 + k, d_range=d_range)
            zE = z_score(obs["E"], ex["E"])
            worst_z = max(worst_z, abs(zE))
            print(f"    distance {d_range[0]}..{d_range[1]}:  z(E) = {zE:+5.2f}")
            assert abs(zE) < Z_MAX, (label, d_range, zE)
            if len(confs) <= MAX_STATES_PER_CONFIG_TEST:
                ok, msg = check_configs(idx, conf_index, w)
                print(f"    {'':16s}{msg}")
                assert ok, (label, d_range, msg)
    try:                                       # and run() refuses the disconnected case
        fs.run(fs.Params(n_rows=4, n_cols=2, box=2, ensemble="canonical", p_flip=0.0,
                         p_local_swap=1.0, swap_d_min=3, swap_d_max=3, x_G=0.375, x_P=0.25,
                         equil_sweeps=0, measure_sweeps=10, snapshot_every=10, check_every=10),
               verbose=False)
        raise AssertionError("run() accepted swaps that split the lattice")
    except ValueError:
        pass
    lat = fs.build_lattice(4, 2)
    Vg, hg = standard_tables(-0.4, -0.7, 0.9, 1.2)
    confs = all_configs(8)
    w, ex = exact(confs, lat, Vg, hg, 0.7)
    print("  grand canonical, 4x2, T=0.7, flips + swaps at distance exactly 2:")
    obs, idx = mc(lat, Vg, hg, 0.7, 0.5, 0.5, rng.integers(0, 3, 8).astype(np.int8),
                  1_000_000, 2, seed=310, d_range=(2, 2))
    z = {name: z_score(obs[name], ex[name]) for name in ex}
    worst_z = max(worst_z, *map(abs, z.values()))
    ok, msg = check_configs(idx, np.arange(len(confs)), w)
    print(f"    z(E, N_G, N_P) = ({z['E']:+5.2f}, {z['N_G']:+5.2f}, {z['N_P']:+5.2f});  {msg}")
    assert max(map(abs, z.values())) < Z_MAX and ok
    print(f"distance-d swaps vs exact enumeration: all pass (worst |z| of averages = {worst_z:.2f})")


def test_validation():
    bad = [dict(ensemble="canonical", p_flip=0.5),
           dict(p_flip=0.0, p_local_swap=1.0),
           dict(n_rows=63),
           dict(p_flip=0.5, p_local_swap=0.6),
           dict(box=7),
           dict(x_G=0.7, x_P=0.4),
           dict(T=0.0),
           dict(swap_d_min=0),
           dict(swap_d_min=3, swap_d_max=2),
           # exactly-even-distance swaps alone never change sublattice (bipartite lattice)
           dict(ensemble="canonical", p_flip=0.0, p_local_swap=1.0, swap_d_min=2, swap_d_max=2)]
    for kw in bad:
        try:
            fs.validate(fs.Params(**kw))
        except ValueError:
            continue
        raise AssertionError(f"accepted invalid parameters {kw}")
    print(f"validation: {len(bad)} invalid parameter sets are rejected")


if __name__ == "__main__":
    t_all = time.time()
    for test in (test_geometry, test_swap_partners, test_energy_changes, test_box_histogram,
                 test_validation, test_even_distance_freezes_sublattices, test_run_driver,
                 test_plotting_smoke, test_noninteracting_limit, test_exact_grand_canonical,
                 test_exact_canonical, test_exact_distance_swaps, test_square_geometry,
                 test_square_energy_changes, test_square_exact_canonical,
                 test_triangular_geometry, test_triangular_exact_canonical):
        t0 = time.time()
        test()
        print(f"  [{test.__name__} passed in {time.time() - t0:.1f} s]\n")
    print(f"All tests passed in {time.time() - t_all:.0f} s")
