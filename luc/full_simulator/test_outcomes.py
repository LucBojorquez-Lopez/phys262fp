"""
Tests for outcomes.py.   python test_outcomes.py   (or pytest)
Each outcome's ideal arrangement is built as a real 64x64 honeycomb configuration, measured
with observables.Observer, and classified; plus exact checks of the helpers.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import full_simulator as fs  # noqa: E402
import observables as ob  # noqa: E402
import outcomes as oc  # noqa: E402

G, P, E = fs.G, fs.P, fs.E
L = 64
N = L * L
LAT = fs.build_lattice(L, L)
OBS = ob.Observer(LAT)
IDX = np.arange(N)
EVEN = (IDX // L + IDX % L) % 2 == 0          # one sublattice of the honeycomb


def run_row(s, x_G, x_P, V_GP=0.0, V_PP=0.0, T=1.0):
    """A row as analyze_overnight.collect gives it, for a single configuration."""
    v = OBS(np.asarray(s, np.int8))
    return pd.Series({**v, "run_id": "synthetic", "x_G": x_G, "x_P": x_P, "V_GP": V_GP,
                      "V_PP": V_PP, "V_GG": -1.0, "T": T, "drift_z_energy": 0.0})


def place(region, n_sub, sub_species, rest_species, rng, sublattice=None):
    """Fill the sites of `region`: n_sub of them (chosen at random, from one sublattice if
    `sublattice` is a mask) get sub_species, the rest rest_species."""
    sites = IDX[region & sublattice] if sublattice is not None else IDX[region]
    chosen = rng.choice(sites, n_sub, replace=False)
    s = {i: rest_species for i in IDX[region]}
    for i in chosen:
        s[i] = sub_species
    return s


def build(parts):
    s = np.full(N, -1, np.int8)
    for d in parts:
        for i, sp in d.items():
            s[i] = sp
    assert (s >= 0).all()
    return s


def counts_ok(s, n_G, n_P):
    c = np.bincount(s, minlength=3)
    assert c[G] == n_G and c[P] == n_P, c


def test_helpers():
    # lowest possible A*_X: 0 like neighbours up to x = 1/2, then 3 (2x - 1) / x
    for x, low in [(0.2, -0.25), (1 / 3, -0.5), (0.4, -2 / 3), (0.5, -1.0), (0.6, -2 / 3)]:
        assert np.isclose(oc.lowest_a_star(x), low), (x, oc.lowest_a_star(x))
    # roles from real site counts (integers: nominally equal fractions differ by 1/N)
    for counts, want in [((1365, 1365, 1366), {"G": None, "P": None, "E": None}),
                         ((1638, 1638, 820), {"G": "M", "P": "M", "E": "m"}),
                         ((1638, 819, 1639), {"G": "M", "P": "m", "E": "M"}),
                         ((819, 1638, 1639), {"G": "m", "P": "M", "E": "M"})]:
        assert oc.roles(dict(zip("GPE", np.array(counts) / N))) == want, counts
    # exchange energies in the gauge V_GG = -1
    e = oc.exchange_energies(V_GP=-0.5, V_PP=1.0)
    assert e == {("G", "P"): -1.0, ("G", "E"): 1.0, ("P", "E"): -1.0}
    # A* is the x(1 - x)-weighted mean of the A*_X
    x = {"G": 0.4, "P": 0.2, "E": 0.4}
    assert np.isclose(oc.overall_a_star(x, {"G": 1, "P": 1, "E": 1}), 1.0)
    print("helpers: lowest A*_X, M/m roles from integer site counts, ε gauge, A* weighting")


def test_pair_contacts_exact():
    """rho from the A_X (pair_contacts) equals the directly counted contacts."""
    rng = np.random.default_rng(1)
    for counts in [(1365, 1365, 1366), (1638, 819, 1639)]:
        s = rng.permutation(np.repeat([G, P, E], counts)).astype(np.int8)
        r = run_row(s, counts[0] / N, counts[1] / N)
        x = {sp: r[f"frac_{sp}"] for sp in "GPE"}
        rho = oc.pair_contacts(x, {sp: r[f"agreement_{sp}"] for sp in "GPE"})
        code = {"G": G, "P": P, "E": E}
        a, b = LAT.bonds[:, 0], LAT.bonds[:, 1]
        for p, q in oc.PAIRS:
            n = np.sum((s[a] == code[p]) & (s[b] == code[q]) | (s[a] == code[q]) & (s[b] == code[p]))
            direct = n / N / (3 * x[p] * x[q])          # unlike bonds per site / random value
            assert np.isclose(rho[(p, q)], direct, atol=1e-12), (p, q, rho[(p, q)], direct)
    print("pair contacts: ρ from the A*_X vector equals the counted contacts to 1e-12")


def check(s, x_nom, kind, detail, key=None, tol=0.12):
    """Classify a configuration and compare with the expected outcome and ideal vector
    (tol=None: the outcome has no single ideal arrangement)."""
    row = oc.describe_run(run_row(s, *x_nom))
    assert row["kind"] == kind and row["detail"] == detail, (row["kind"], row["detail"])
    if key is not None:
        assert row["outcome"] == key, row["outcome"]
    assert not row["borderline"], detail
    if tol is None:
        assert np.isnan(row["dist_ideal"]), (detail, row["dist_ideal"])
    else:
        assert row["dist_ideal"] < tol, (detail, row["dist_ideal"])
    return row


def test_two_species():
    rng = np.random.default_rng(2)
    half = IDX < N // 2
    check(np.where(half, G, P), (0.5, 0.5), "separated", "G, P apart")
    r = check(np.where(EVEN, P, E), (0.0, 0.5), "alternating", "P·E alternate", tol=1e-9)
    assert np.isclose(r["A_star"], -1.0)
    check(rng.permutation(np.repeat([G, E], N // 2)), (0.5, 0.0), "mixed", "G+E mixed")
    print("two species: slab → separated, checkerboard → alternating (A* = −1 exactly), "
          "shuffle → mixed")


def test_three_species_1to1to1():
    rng = np.random.default_rng(3)
    nG, nP = 1365, 1365                                   # as in the runs (E gets 1366)
    x = (1 / 3, 1 / 3)
    # all apart: three slabs
    s = build([{i: G for i in IDX[:nG]}, {i: P for i in IDX[nG:nG + nP]},
               {i: E for i in IDX[nG + nP:]}])
    check(s, x, "all apart", "G, P, E apart", "all apart")
    # G·P compound (checkerboard) next to an E slab
    comp = IDX < nG + nP
    s = np.where(comp, np.where(EVEN, G, P), E)
    counts_ok(s, nG, nP)
    check(s, x, "compound+apart", "G·P compound, E apart", "a·b compound, c apart")
    # P+E mixed at random, G apart
    s = build([{i: G for i in IDX[:nG]}, place(IDX >= nG, nP, P, E, rng)])
    check(s, x, "mixed+apart", "P+E mixed, G apart", "a+b mixed, c apart")
    # G, E apart; P dissolved at random in both (same local fraction 1/3)
    top = IDX < N // 2
    s = build([place(top, 683, P, G, rng), place(~top, 682, P, E, rng)])
    counts_ok(s, nG, nP)
    check(s, x, "dissolved", "G, E apart, P dissolved in both", "a, b apart, c dissolved in both")
    # G, E apart; P between them: on one sublattice only, so P never touches P
    s = build([place(top, 683, P, G, rng, EVEN), place(~top, 682, P, E, rng, EVEN)])
    counts_ok(s, nG, nP)
    r = check(s, x, "between", "G, E apart, P between them", "a, b apart, c between them")
    assert np.isclose(r["A_star_P"], oc.lowest_a_star(r["x_P_run"]))   # lowest possible
    # random mixture
    s = rng.permutation(np.repeat([G, P, E], [nG, nP, N - nG - nP]))
    check(s, x, "random", "G+P+E mixed", "random mixture")
    print("1:1:1: all apart, compound + apart, mixed + apart, dissolved in both, between "
          "them and random arrangements are all recognised, each near its ideal vector")


def test_three_species_2to2to1():
    rng = np.random.default_rng(4)
    # minority P (819) dispersed in G (1638) on one sublattice; E (1639) apart
    region = IDX < 1638 + 819
    s = build([place(region, 819, P, G, rng, EVEN), {i: E for i in IDX[~region]}])
    counts_ok(s, 1638, 819)
    r = check(s, (0.4, 0.2), "dispersed+apart", "P dispersed in G, E apart",
              "m dispersed in M, M apart")
    assert np.isclose(r["A_star_P"], oc.lowest_a_star(r["x_P_run"]))   # never touches itself
    # the two majorities G, P (1638 each) form a compound; minority E (820) apart
    comp = IDX < 2 * 1638
    s = np.where(comp, np.where(EVEN, G, P), E)
    counts_ok(s, 1638, 1638)
    check(s, (0.4, 0.4), "compound+apart", "G·P compound, E apart", "M·M compound, m apart")
    # majorities G, E apart; minority P dissolved at random in both
    top = IDX < N // 2
    s = build([place(top, 410, P, G, rng), place(~top, 409, P, E, rng)])
    counts_ok(s, 1638, 819)
    check(s, (0.4, 0.2), "dissolved", "G, E apart, P dissolved in both",
          "M, M apart, m dissolved in both")
    print("2:2:1: minority dispersed in a majority, majority compound with the minority "
          "apart, minority dissolved in both: recognised with M / m roles")


def test_hub_with_ordered_end():
    """Hub outcomes whose end species is ordered too (HUB_END_ORDER, Luc 2026-12-07)."""
    rng = np.random.default_rng(5)
    # minority G (819) in a perfect G·P compound; the spare P (819) dispersed in E (1639) on
    # one sublattice: P touches G and E, G and E are apart, and G and P both avoid themselves
    comp = IDX < 1638                         # 819 sites of each sublattice
    s = build([{i: (G if EVEN[i] else P) for i in IDX[comp]}, place(~comp, 819, P, E, rng, EVEN)])
    counts_ok(s, 819, 1638)
    r = check(s, (0.2, 0.4), "compound+also", "G·P compound, P also in E",
              "m·M compound, M also in M")
    xg, xp, xe = (r[f"x_{sp}_run"] for sp in "GPE")       # ideal: A_G = A_P = 0,
    A_E = 3 - 3 * (xp - xg) / xe                          # A_E = 3 - 3 (x_P - x_G) / x_E
    want = {"G": -xg / (1 - xg), "P": -xp / (1 - xp), "E": (A_E / 3 - xe) / (1 - xe)}
    assert np.allclose([want["G"], want["P"], want["E"]], [-0.25, -2 / 3, 1 / 6], atol=1e-3)
    for sp, v in want.items():
        assert np.isclose(r[f"ideal_A_star_{sp}"], v), (sp, r[f"ideal_A_star_{sp}"])
    # the old rule (only the hub's order counts) calls the same configuration 'between'
    x = {sp: r[f"x_{sp}_run"] for sp in "GPE"}
    a_star = {sp: r[f"A_star_{sp}"] for sp in "GPE"}
    rho = {(p, q): r[f"rho_{p}{q}"] for p, q in oc.PAIRS}
    alt = {sp: r[f"alt_{sp}"] for sp in "GPE"}
    old = oc.classify(x, rho, alt, a_star, hub_end_order=False)
    assert (old["kind"], old["detail"]) == ("between", "E, G apart, P between them"), old
    # minority G dispersed in P (never touching itself) while P is not ordered and also mixes
    # with E; G and E apart. Built from the A*_X vector (A_X = 3 (x + A*_X (1 - x))).
    x = {"G": 0.2, "P": 0.4, "E": 0.4}
    a_star = {"G": -0.25, "P": -0.18, "E": 0.47}         # P score 0.27, rho_GE 0.27, rho_PE 0.66
    A = {sp: 3 * (x[sp] + a_star[sp] * (1 - x[sp])) for sp in x}
    rho = oc.pair_contacts(x, A)
    assert rho[("G", "E")] < oc.APART - 0.1 and min(rho[("G", "P")], rho[("P", "E")]) > oc.APART + 0.1
    o = oc.classify(x, rho, {}, a_star)
    assert (o["kind"], o["detail"], o["key"]) == (
        "dispersed+also", "G dispersed in P, P also in E", "m dispersed in M, M also in M"), o
    assert not oc.borderline(x, rho, {}, a_star, o)
    assert all(np.isnan(v) for v in oc.ideal_a_star(o["kind"], x, o["a"], o["b"], o["c"]).values())
    assert oc.classify(x, rho, {}, a_star, hub_end_order=False)["kind"] == "dissolved"
    print("hub with an ordered end: 'G·P compound, P also in E' (ideal vector exact) and "
          "'G dispersed in P, P also in E'; the old rule gives 'between' / 'dissolved'")


def test_borderline_and_criteria():
    """A pair right at the APART cut is borderline; the 'alternation' criterion still runs."""
    x = {"G": 0.5, "P": 0.5, "E": 0.0}
    rho = {("G", "P"): oc.APART + 0.02}
    a_star = {"G": 1 - rho[("G", "P")], "P": 1 - rho[("G", "P")]}
    o = oc.classify(x, rho, {"G": 0.0, "P": 0.0}, a_star)
    assert o["kind"] == "mixed" and oc.borderline(x, rho, {"G": 0.0, "P": 0.0}, a_star, o)
    far = {("G", "P"): 0.05}
    a_far = {"G": 0.95, "P": 0.95}
    o = oc.classify(x, far, {"G": 0.0, "P": 0.0}, a_far)
    assert o["kind"] == "separated" and not oc.borderline(x, far, {"G": 0, "P": 0}, a_far, o)
    # short-range alternation without long-range order: alternating by A*_X, mixed by the
    # long-range measure
    rho_alt, a_alt, alt = {("G", "P"): 1.7}, {"G": -0.7, "P": -0.7}, {"G": 0.2, "P": 0.2}
    assert oc.classify(x, rho_alt, alt, a_alt)["kind"] == "alternating"
    assert oc.classify(x, rho_alt, alt, a_alt, criterion="alternation")["kind"] == "mixed"
    print("borderline flag and the two order criteria behave as documented")


def test_prefer_longest():
    """A point run twice keeps its longer-equilibrated run; other points are untouched."""
    base = dict(x_G=1 / 3, x_P=1 / 3, V_GP=0.5, V_PP=-1.0, V_GG=-1.0)
    df = pd.DataFrame([
        {**base, "T": 0.15, "equil_sweeps": 15000, "run_id": "std"},
        {**base, "T": 0.15, "equil_sweeps": 45000, "run_id": "long"},
        {**base, "T": 0.3, "equil_sweeps": 15000, "run_id": "only"},
        {**base, "x_G": 0.4, "x_P": 0.4, "T": 0.15, "equil_sweeps": 15000, "run_id": "other comp"},
    ])
    kept = oc.prefer_longest(df)
    assert sorted(kept.run_id) == ["long", "only", "other comp"], kept.run_id.tolist()
    assert len(oc.prefer_longest(df.iloc[[0, 2, 3]])) == 3
    print("prefer_longest: the long run replaces the standard run at the same point only")


def test_where_fallback():
    """Ranges come from clear runs; with fewer than WHERE_MIN_CLEAR clear runs, from all runs,
    and the text says so."""
    def rows(Ts, border):
        return pd.DataFrame([{"kind": "separated", "sp_a": "G", "sp_b": "P", "sp_c": None,
                              "x_G_run": 0.5, "x_P_run": 0.5, "x_E_run": 0.0, "eps_GP": 1.0,
                              "eps_GE": 1.0, "eps_PE": 1.0, "T": T, "borderline": b}
                             for T, b in zip(Ts, border)])
    few = oc.where_lines(rows([0.2, 0.25, 0.5], [True, True, False]))     # 1 clear run
    assert few[0] == "ε/T +2.0 … +5.0" and "only 1 clear" in few[-1], few
    enough = oc.where_lines(rows([0.2, 0.25, 0.3, 0.5], [True, False, False, False]))
    assert enough == ["ε/T +2.0 … +4.0"], enough                         # clear runs only
    print("where_lines: clear runs, or all runs (said so) when fewer than",
          oc.WHERE_MIN_CLEAR, "are clear")


if __name__ == "__main__":
    for test in (test_helpers, test_pair_contacts_exact, test_two_species,
                 test_three_species_1to1to1, test_three_species_2to2to1,
                 test_hub_with_ordered_end, test_borderline_and_criteria,
                 test_prefer_longest, test_where_fallback):
        test()
        print(f"  [{test.__name__} passed]\n")
    print("All outcome tests passed")
