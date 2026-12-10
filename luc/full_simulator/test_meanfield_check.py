"""
Tests for meanfield_check.py.

    python test_meanfield_check.py       # runs everything and prints what was checked
    pytest -q test_meanfield_check.py    # the same tests under pytest
"""
import itertools
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import full_simulator as fs  # noqa: E402
import meanfield_check as mf  # noqa: E402


def _setup(n_rows, n_cols, name="case2", seed=3):
    V_pdf, p = mf.couplings(name)
    lat, part_ptr, part_idx, sub, ph_c, ph_s = mf.geometry(n_rows, n_cols, (1,))
    p = fs.Params(**{**p.__dict__, "n_rows": n_rows, "n_cols": n_cols})
    s = fs.initial_state(p, np.random.default_rng(seed))
    return -V_pdf, lat, part_ptr, part_idx, sub, ph_c, ph_s, s


def test_metropolis_matches_engine():
    """With Metropolis acceptance the kernel makes exactly the engine's moves (same draws)."""
    V, lat, ptr, idx, sub, ph_c, ph_s, s0 = _setup(8, 8)
    N, sweeps, beta = s0.size, 7, 0.8
    s1 = s0.copy()
    fs.seed_numba(11)
    fs.mc_sweeps(s1, lat.nbr, ptr, idx, V, np.zeros(3), beta, 0.0, 1.0, sweeps,
                 np.bincount(s1, minlength=3).astype(np.int64), np.zeros((3, 3), np.int64))
    s2 = s0.copy()
    nA, K, F = mf.tallies(s2, lat, sub, ph_c, ph_s)
    fs.seed_numba(11)
    mf.local_swap_block(s2, lat.nbr, ptr, idx, V, beta, False, sweeps * N, sub, nA, K, ph_c,
                        ph_s, F)
    assert not np.array_equal(s0, s1), "nothing moved"
    assert np.array_equal(s1, s2)
    return "Metropolis kernel = engine's mc_sweeps, site by site, after 7 sweeps"


def test_bookkeeping():
    """Incremental sublattice counts, bond-pair counts and Fourier sums match a recount."""
    V, lat, ptr, idx, sub, ph_c, ph_s, s = _setup(16, 12)
    nA, K, F = mf.tallies(s, lat, sub, ph_c, ph_s)
    fs.seed_numba(5)
    for glauber in (True, False):
        mf.local_swap_block(s, lat.nbr, ptr, idx, V, 0.5, glauber, 20 * s.size, sub, nA, K,
                            ph_c, ph_s, F)
        nA2, K2, F2 = mf.tallies(s, lat, sub, ph_c, ph_s)
        assert np.array_equal(nA, nA2) and np.array_equal(K, K2) and np.allclose(F, F2)
    return "nA, K, F after 40 sweeps equal a recount"


def test_heat_bath_samples_boltzmann():
    """Heat-bath local swaps on the 8-site honeycomb sample the canonical Boltzmann
    distribution: the average bond-pair counts agree with exact enumeration."""
    V, lat, ptr, idx, sub, ph_c, ph_s, _ = _setup(4, 2)
    amounts = (3, 2, 3)
    beta = 1.3
    base = np.repeat(np.arange(3), amounts).astype(np.int8)
    states = {tuple(p) for p in itertools.permutations(base)}
    w_sum, K_exact = 0.0, np.zeros((3, 3))
    for st in states:
        s = np.array(st, np.int8)
        w = np.exp(-beta * fs.total_energy(s, lat.bonds, V, np.zeros(3)))
        _, K, _ = mf.tallies(s, lat, sub, ph_c[:0], ph_s[:0])
        w_sum += w
        K_exact += w * K
    K_exact /= w_sum
    s = base.copy()
    nA, K, F = mf.tallies(s, lat, sub, ph_c[:0], ph_s[:0])
    fs.seed_numba(2)
    n_rec = 200_000
    rec_nA = np.empty((n_rec, 3), np.int64)
    rec_K = np.empty((n_rec, 3, 3), np.int64)
    mf.run_recorded(s, lat.nbr, ptr, idx, V, beta, True, 8, sub, nA, K, ph_c[:0], ph_s[:0], F,
                    rec_nA, rec_K, np.empty((0, 0, 2, 2, 3)))
    blocks = rec_K.reshape(50, -1, 3, 3).mean(axis=1)
    mean, se = blocks.mean(axis=0), blocks.std(axis=0, ddof=1) / np.sqrt(50)
    off = ~np.eye(3, dtype=bool)
    z = np.abs(mean - K_exact)[off] / se[off]
    assert z.max() < 4.5, (mean, K_exact, z)
    return f"{len(states)} states, unlike bond counts within {z.max():.2f} standard errors"


def test_meanfield_limit_is_exact_O_beta():
    """The independent-site drift with the heat-bath rate, linearised in f_- and taken to
    beta -> 0, is (6/tau)[I + beta C0 V]: the 'exact O(beta)' line of the module docstring."""
    worst = 0.0
    for name in mf.SETS:
        V_pdf, p = mf.couplings(name)
        x = np.array([p.x_G, p.x_P, 1 - p.x_G - p.x_P])
        beta = 1e-4
        M = mf.M_meanfield(x, V_pdf, beta, "glauber")
        slope = (M * mf.TAU["glauber"] / 6 - np.eye(2)) / beta
        target = mf.W.T @ mf.C0(x) @ V_pdf @ mf.W
        worst = max(worst, np.abs(slope - target).max())
    assert worst < 1e-3, worst
    return f"5 parameter sets, largest difference {worst:.1e}"


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            print(f"{name}: {fn()}")
