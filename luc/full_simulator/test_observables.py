"""
Tests for observables.py.   python test_observables.py   (or pytest)
Exact values on constructed configurations, plus independent recomputations.
"""
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import full_simulator as fs  # noqa: E402
import observables as ob  # noqa: E402

G, P, E = fs.G, fs.P, fs.E


def test_slab():
    n_rows, n_cols = 64, 32
    lat = fs.build_lattice(n_rows, n_cols)
    N = n_rows * n_cols
    rows = np.arange(N) // n_cols
    s = np.where(rows < n_rows // 2, G, E).astype(np.int8)     # G slab, empty slab
    v = ob.Observer(lat)(s)
    # unlike bonds: only the row bonds across the two interfaces, n_cols each
    A_exact = 3 * (1 - 2 * n_cols / (3 * N / 2))
    assert abs(v["agreement"] - A_exact) < 1e-12
    assert abs(v["agreement_norm"] - (A_exact / 3 - 0.5) / 0.5) < 1e-12
    sk_exact = 1 / (n_rows ** 2 * np.sin(np.pi / n_rows) ** 2)   # discrete slab sum
    assert abs(v["sk_G"] - sk_exact) < 1e-12 and abs(v["sk_E"] - sk_exact) < 1e-12
    assert abs(v["sk_norm_G"] - sk_exact * np.pi ** 2) < 1e-12   # x = 1/2: divide by 1/pi^2
    assert v["stag_G"] == 0.0 and v["cluster_G"] == 1.0 and v["cluster_E"] == 1.0
    assert np.isnan(v["agreement_P"]) and v["frac_P"] == 0.0
    print(f"slab: agreement {v['agreement']:.4f} (exact), normalized {v['agreement_norm']:.4f}, "
          f"S(k_min)/N = {v['sk_G']:.5f} (exact; ideal-slab normalized {v['sk_norm_G']:.3f}), "
          f"one cluster per species")


def test_alternating_and_pure():
    lat = fs.build_lattice(16, 16)
    N = 256
    parity = (np.arange(N) // 16 + np.arange(N) % 16) % 2
    s = np.where(parity == 0, G, P).astype(np.int8)          # G on one sublattice, P on the other
    v = ob.Observer(lat)(s)
    assert v["agreement"] == 0.0 and abs(v["agreement_norm"] + 1) < 1e-12
    assert v["stag_G"] == 1.0 and v["stag_P"] == 1.0 and v["agreement_G"] == 0.0
    assert abs(v["cluster_G"] - 1 / (N / 2)) < 1e-12            # every G isolated
    pure = ob.Observer(lat)(np.full(N, G, np.int8))
    assert pure["agreement"] == 3.0 and np.isnan(pure["agreement_norm"])
    print("alternation: agreement 0, normalized -1, sublattice order 1, isolated sites; "
          "pure state: normalized score undefined (nan)")


def independent(s, lat):
    """Slow pure-Python recomputation of the main quantities."""
    N = len(s)
    same = [sum(s[j] == s[i] for j in lat.nbr[i]) for i in range(N)]
    Lx, Ly = lat.box_size
    out = {"agreement": np.mean(same)}
    for a, name in enumerate(ob.SPECIES):
        idx = [i for i in range(N) if s[i] == a]
        best = 0.0
        for k in ((2 * np.pi / Lx, 0.0), (0.0, 2 * np.pi / Ly)):
            z = sum(np.exp(1j * (k[0] * lat.xy[i, 0] + k[1] * lat.xy[i, 1])) for i in idx)
            best = max(best, abs(z) ** 2 / N ** 2)
        out[f"sk_{name}"] = best
        seen, largest = set(), 0
        for i0 in idx:                                       # BFS clusters
            if i0 in seen:
                continue
            stack, size = [i0], 0
            seen.add(i0)
            while stack:
                u = stack.pop()
                size += 1
                for v in lat.nbr[u]:
                    if s[v] == a and int(v) not in seen:
                        seen.add(int(v))
                        stack.append(int(v))
            largest = max(largest, size)
        out[f"cluster_{name}"] = largest / len(idx)
    return out


def test_random_vs_independent():
    rng = np.random.default_rng(0)
    lat = fs.build_lattice(12, 10)
    calc = ob.Observer(lat)
    for _ in range(5):
        s = rng.choice(3, size=120, p=[0.5, 0.2, 0.3]).astype(np.int8)
        v, w = calc(s), independent(s, lat)
        for key, val in w.items():
            assert abs(v[key] - val) < 1e-10, (key, v[key], val)
    big = fs.build_lattice(64, 64)
    vals = [ob.Observer(big)(rng.choice(3, size=4096, p=[0.4, 0.2, 0.4]).astype(np.int8))
            for _ in range(10)]
    a_norm = np.array([v["agreement_norm"] for v in vals])
    assert abs(a_norm.mean()) < 0.02 and np.all(np.abs(a_norm) < 0.05)
    assert max(v["sk_G"] for v in vals) < 0.005 and max(v["stag_G"] for v in vals) < 0.1
    print(f"random arrangements: all quantities match an independent recomputation; "
          f"normalized agreement {a_norm.mean():+.4f} +- {a_norm.std():.4f} (random -> 0)")


def test_drift_and_run():
    rng = np.random.default_rng(1)
    assert abs(ob.drift_z(rng.normal(size=1000))) < 4
    # a steady ramp: the trend inside each half widens the block errors, so z is about 7.4
    # (well above the flag level of 3) rather than huge
    assert ob.drift_z(np.linspace(0, 1, 1000) + 0.01 * rng.normal(size=1000)) > 5
    p = fs.Params(n_rows=16, n_cols=16, ensemble="canonical", p_flip=0.0, p_local_swap=0.5,
                  p_nonlocal_swap=0.5, x_G=0.5, x_P=0.0, T=0.2, equil_sweeps=500,
                  measure_sweeps=2000, snapshot_every=100, check_every=100, box=4)
    res = fs.run(p, verbose=False)
    v = ob.run_observables(res)
    assert v["n_snapshots"] == 20 and v["agreement_norm"] > 0.7 and v["sk_norm_G"] > 0.5
    hot = ob.run_observables(fs.run(fs.Params(**{**p.__dict__, "T": 5.0}), verbose=False))
    assert abs(hot["agreement_norm"]) < 0.15 and hot["sk_norm_G"] < 0.2
    print(f"drift check works; a G-E run at T=0.2 (T_c=0.38) is ordered (normalized agreement "
          f"{v['agreement_norm']:.2f}), at T=5 it is not ({hot['agreement_norm']:+.2f})")


def test_antiphase_domains():
    """Two halves alternating in opposite registry: global sublattice order cancels to 0,
    the box-local measure still sees perfect alternation."""
    lat = fs.build_lattice(64, 64)
    N = 4096
    r, c = np.arange(N) // 64, np.arange(N) % 64
    parity = (r + c) % 2
    flip = r >= 32
    s = np.where((parity == 0) ^ flip, G, P).astype(np.int8)
    v = ob.Observer(lat)(s)
    assert v["stag_G"] == 0.0 and v["stag_box_G"] == 1.0 and v["stag_box_P"] == 1.0
    assert v["stag_box_rand_G"] < 0.2 and abs(v["agreement_norm"] + 1) < 0.05
    rnd = ob.Observer(lat)(np.random.default_rng(3).choice(3, size=N).astype(np.int8))
    assert abs(rnd["stag_box_G"] - rnd["stag_box_rand_G"]) < 0.05
    print(f"antiphase domains: global sublattice order {v['stag_G']:.2f}, box-local "
          f"{v['stag_box_G']:.2f} (random baseline {v['stag_box_rand_G']:.2f}); "
          f"random arrangement: box-local {rnd['stag_box_G']:.3f} vs baseline {rnd['stag_box_rand_G']:.3f}")


if __name__ == "__main__":
    t_all = time.time()
    for test in (test_slab, test_alternating_and_pure, test_antiphase_domains,
                 test_random_vs_independent, test_drift_and_run):
        t0 = time.time()
        test()
        print(f"  [{test.__name__} passed in {time.time() - t0:.1f} s]\n")
    print(f"All observable tests passed in {time.time() - t_all:.0f} s")
