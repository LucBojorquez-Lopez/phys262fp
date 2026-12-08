"""
Tests for the helpers in analyze_overnight.py.   python test_analyze_overnight.py   (or pytest)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analyze_overnight as an  # noqa: E402


def test_exact_honeycomb():
    """The exact nearest-neighbour correlation against independent known results."""
    assert abs(an.honeycomb_nn_corr(an.K_C) - 4 / (3 * np.sqrt(3))) < 1e-9     # at T_c
    for K in (0.02, 0.05):                                    # high-T series t + 2 t^5
        t = np.tanh(K)
        assert abs(an.honeycomb_nn_corr(K) - (t + 2 * t ** 5)) < 1e-8
    # low-T series: 1 - 4 e^{-6K} - 8 e^{-8K} (single flipped spins, then flipped pairs)
    K = 2.0
    assert abs((1 - an.honeycomb_nn_corr(K)) / (4 * np.exp(-6 * K) + 8 * np.exp(-8 * K)) - 1) < 0.02
    us = [an.honeycomb_nn_corr(K) for K in np.linspace(0.05, 3, 40)]
    assert np.all(np.diff(us) > 0)                            # monotonic in K
    assert an.exact_edge_A(-2.0, 1.0) == -an.exact_edge_A(2.0, 1.0) < 0     # alternation sign
    assert an.exact_edge_A(0.0, 1.0) == 0.0
    print(f"exact honeycomb correlation: u(K_c) = {an.honeycomb_nn_corr(an.K_C):.6f} "
          f"= 4/(3 sqrt 3); high- and low-temperature series match")


def test_onset():
    Ts = [0.15, 0.3, 0.55, 1.0]
    t, flag = an.onset(Ts, [0.9, 0.8, 0.4, 0.1], threshold=0.5)
    assert flag == "" and abs(t - (0.3 + 0.3 / 0.4 * 0.25)) < 1e-12        # linear crossing
    assert an.onset(Ts, [0.1, 0.1, 0.1, 0.1], threshold=0.5)[1] == "below"
    assert an.onset(Ts, [0.9, 0.9, 0.9, 0.9], threshold=0.5) == (1.0, "above")
    # unsorted input and a missing value give the same answer
    t2, _ = an.onset([0.55, 0.15, 1.0, 0.3, 0.2], [0.4, 0.9, 0.1, 0.8, np.nan], threshold=0.5)
    assert abs(t2 - t) < 1e-12
    # a dip below the threshold at an intermediate T: the HIGHEST ordered T counts
    t3, _ = an.onset(Ts, [0.9, 0.3, 0.7, 0.1], threshold=0.5)
    assert abs(t3 - (0.55 + 0.2 / 0.6 * 0.45)) < 1e-12
    print("onset: linear interpolation, flags, ordering and missing values behave as documented")


def test_alternation():
    base = {f"{k}_{s}": np.nan for k in ("frac", "stag", "stag_box", "stag_box_rand")
            for s in "GPE"}
    # perfect G/P alternation with no E: box-local measure 1 for G and P
    r = pd.Series({**base, "frac_G": 0.5, "frac_P": 0.5, "frac_E": 0.0, "stag_G": 1.0,
                   "stag_P": 1.0, "stag_box_G": 1.0, "stag_box_P": 1.0, "stag_box_rand_G": 0.1,
                   "stag_box_rand_P": 0.1})
    assert abs(an.alternation(r) - 1.0) < 1e-12 and abs(an.alternation(r, local=False) - 1) < 1e-12
    # species at x = 0.25 sitting entirely on one sublattice: top = min(1, 2x) = 0.5
    r2 = pd.Series({**base, "frac_G": 0.25, "frac_P": 0.0, "frac_E": 0.75, "stag_G": 0.5,
                    "stag_box_G": 0.5, "stag_box_rand_G": 0.1, "stag_E": 0.5,
                    "stag_box_E": 0.5, "stag_box_rand_E": 0.1})
    assert abs(an.alternation(r2) - 1.0) < 1e-12           # G: (0.5-0.1)/(0.5-0.1)
    # a random arrangement reads ~0; a rare species (x < MIN_FRACTION) is ignored
    r3 = pd.Series({**base, "frac_G": 0.5, "frac_P": 0.02, "frac_E": 0.48, "stag_box_G": 0.1,
                    "stag_box_rand_G": 0.1, "stag_box_P": 1.0, "stag_box_rand_P": 0.5,
                    "stag_box_E": 0.1, "stag_box_rand_E": 0.1})
    assert abs(an.alternation(r3)) < 1e-12
    print("alternation measure: 1 for perfect alternation (any composition), 0 for random, "
          "rare species ignored")


def test_species_segregation():
    """A* is exactly the weighted mean of the per-species scores A*_X (weights x(1-x)), so a
    dense G+P slab next to an empty slab reads only moderately in A*, while the species
    measure sees the segregation in full."""
    import full_simulator as fs
    import observables as ob
    lat = fs.build_lattice(64, 64)
    rng = np.random.default_rng(0)
    rows = np.arange(4096) // 64
    s = np.where(rows < 43, rng.choice([fs.G, fs.P], size=4096), fs.E).astype(np.int8)
    v = ob.Observer(lat)(s)
    x = np.array([v[f"frac_{k}"] for k in "GPE"])
    a = np.array([v[f"agreement_norm_{k}"] for k in "GPE"])
    w = x * (1 - x)
    assert abs(v["agreement_norm"] - (w * a).sum() / w.sum()) < 1e-12           # the identity
    seg = an.species_segregation(pd.Series(v))
    assert seg > 0.9 and seg > v["agreement_norm"] + 0.3
    rnd = ob.Observer(lat)(rng.choice(3, size=4096).astype(np.int8))
    assert abs(an.species_segregation(pd.Series(rnd))) < 0.03
    parity = (rows + np.arange(4096) % 64) % 2
    alt = ob.Observer(lat)(np.where(parity == 0, fs.G, fs.P).astype(np.int8))
    assert an.species_segregation(pd.Series(alt)) == -1.0
    print(f"species segregation: dense (G+P) slab next to an empty slab gives A* = "
          f"{v['agreement_norm']:.2f} but max_X A*_X = {seg:.2f}; random {an.species_segregation(pd.Series(rnd)):+.3f}; "
          f"G/P alternation -1")


def test_gc_phases():
    base = dict(V_GP=-1.0, V_PP=0.0, h_G=0.0, h_P=0.0, T=0.25)

    def run(i, xg, xp, alt=0.0, seg=0.0, A=0.0):
        return dict(base, run_id=f"r{i}", frac_G=xg, frac_P=xp, frac_E=1 - xg - xp,
                    mean_x_G=xg, mean_x_P=xp, mean_x_E=1 - xg - xp, alternation=alt,
                    seg_species=seg, agreement_norm=A)
    assert an.gc_phase(pd.Series(run(0, 0.97, 0.01))) == "G"
    assert an.gc_phase(pd.Series(run(0, 0.5, 0.5, alt=0.9, A=-0.9))) == "alt"
    assert an.gc_phase(pd.Series(run(0, 0.4, 0.2, seg=0.8))) == "seg"
    assert an.gc_phase(pd.Series(run(0, 0.4, 0.2))) == "mix"
    # two starts end empty, one in the alternating compound: labels "E/alt", hysteresis
    pts = an.gc_points(pd.DataFrame([run(0, 0.01, 0.01), run(1, 0.02, 0.01),
                                     run(2, 0.5, 0.5, alt=0.95)]))
    assert pts.phases.iloc[0] == "E/alt" and bool(pts.hysteresis.iloc[0])
    pts = an.gc_points(pd.DataFrame([run(i, 0.5, 0.5, alt=0.95) for i in range(3)]))
    assert pts.phases.iloc[0] == "alt" and not bool(pts.hysteresis.iloc[0])
    print("grand canonical labels: pure / alternating / two-phase / mixture, and disagreeing "
          "starts are reported as hysteresis")


def test_validation_on_exact_data():
    """Feed validation() synthetic runs whose A* equals the exact value: every observed
    crossing must equal the exact-on-grid crossing, and the deviations must be 0."""
    rows = []
    for vgp in (-2.0, 0.0, 1.0):
        for vpp in (-1.0, 0.0, 1.0):
            for (xg, xp, eps) in ((0.5, 0.0, 1.0), (0.0, 0.5, -vpp), (0.5, 0.5, 1 - vpp + 2 * vgp)):
                for T in (0.15, 0.3, 0.55, 1.0, 1.9):
                    A = an.exact_edge_A(eps, T)
                    rows.append(dict(V_GP=vgp, V_PP=vpp, x_G=xg, x_P=xp, T=T, agreement_norm=A,
                                     alternation=abs(A) if eps < 0 else 0.0))
    runs, val = an.validation(pd.DataFrame(rows))
    v = val[val.kind != "none"]
    ok = v.flag == ""
    assert ok.sum() > 5
    assert np.allclose(v.T_cross_obs[ok], v.T_cross_grid[ok]) and np.allclose(v.max_dev_hot.dropna(), 0)
    assert np.allclose(v.T_cross_exact / v.T_c, 1.3257136, atol=1e-6)
    none = val[val.kind == "none"]
    assert len(none) and np.allclose(none.mean_abs_A, 0)
    print(f"validation(): exact input reproduces the exact crossings in all {ok.sum()} cases "
          f"with a crossing on the grid; T_cross_exact = 1.3257 T_c")


def test_gallery_helpers():
    """Composition selection and labels, the lowest possible A*, number formatting, and the
    candidate filter used by the snapshot galleries."""
    # lowest A*: -1 at 1:1, -1/2 at 1:1:1 (A = 0 possible), -0.2 at 5:1 (isolated minority)
    assert np.isclose(an.lowest_agreement((1, 1, 0)), -1.0)
    assert np.isclose(an.lowest_agreement((1, 1, 1)), -0.5)
    assert np.isclose(an.lowest_agreement((5, 1, 0)), -0.2)
    # brute force on the 5:1 case: 1/6 of the sites, isolated on one sublattice, gives A/3 = 2/3
    x = np.array([5, 1]) / 6
    assert np.isclose(an.lowest_agreement((5, 1, 0)), (2 / 3 - (x ** 2).sum()) / (1 - (x ** 2).sum()))
    sixth = 1 / 6
    df = pd.DataFrame(dict(x_G=[0.5, 0.0, 2 * sixth, 5 * sixth, sixth, 0.5],
                           x_P=[0.5, 0.5, 2 * sixth, 0.0, 2 * sixth, 0.0]))
    assert list(an._with_ratio(df, (1, 1, 0)).index) == [0, 1, 5]        # G+P, P+E, G+E at 1:1
    assert list(an._with_ratio(df, (1, 1, 1)).index) == [2]
    assert list(an._with_ratio(df, (5, 1, 0)).index) == [3]
    labels = [an._ratio_label(r) for _, r in df.iterrows()]
    assert labels == ["G+P  1:1", "P+E  1:1", "G+P+E  1:1:1", "G+E  5:1", "G+P+E  1:2:3",
                      "G+E  1:1"]
    assert an._fmt2(-0.001) == "0.00" and an._fmt2(0.25) == "+0.25" and an._fmt2(-0.5) == "−0.50"
    # candidates: cold and drifting runs are dropped; minX ignores rare species
    base = {f"{k}_{s}": 0.0 for k in ("frac", "agreement_norm") for s in "GPE"}
    runs = pd.DataFrame([
        {**base, "T": 0.3, "drift_z_energy": 0.5, "frac_G": 0.5, "frac_P": 0.48, "frac_E": 0.02,
         "agreement_norm_G": 0.4, "agreement_norm_P": -0.2, "agreement_norm_E": -0.9},
        {**base, "T": 0.15, "drift_z_energy": 0.5},
        {**base, "T": 0.3, "drift_z_energy": -4.0}])
    c = an.gallery_candidates(runs)
    assert len(c) == 1 and np.isclose(c.minX.iloc[0], -0.2)
    print("gallery helpers: composition classes, ratio labels, lowest A* (−1, −0.5, −0.2), "
          "number format and candidate filter behave as documented")


if __name__ == "__main__":
    for test in (test_exact_honeycomb, test_onset, test_alternation, test_species_segregation,
                 test_gc_phases, test_validation_on_exact_data, test_gallery_helpers):
        test()
        print(f"  [{test.__name__} passed]\n")
    print("All analysis tests passed")
