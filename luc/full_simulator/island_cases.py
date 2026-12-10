"""
Luc's four island cases (2026-12-09, Catalog Agent): canonical runs at G 45%, E 45%, P 10%.

    python island_cases.py OUT_DIR [--workers 4]           # run (resumable)
    python island_cases.py OUT_DIR --analyse               # classify + figures, after the runs

Luc's request (orderings of the bond energies V, and what each should show):
  1  Vgg ~ Vee < Vge,  Vpp ~ Vgp < Vpe   P diffusing inside the G islands
  2  Vgg ~ Vee < Vge,  Vpp < Vgp < Vpe   P islands inside the G islands
  3  Vgg ~ Vee < Vge,  Vpg < Vpp < Vpe   P alternating (with G) inside the G islands
  4  Vgg ~ Vee < Vge,  Vpp < Vpe < Vgp   P islands inside the E islands

At fixed amounts only the three exchange energies eps_ab = 2 V_ab - V_aa - V_bb matter
(the energy is the sum over unlike bonds of eps_ab / 2 plus a constant), so an ordering of
the six V's is not unique: adding f_a + f_b to every V_ab changes nothing. Each case is
therefore set by its eps's, chosen for the arrangement Luc described (my defaults, reversible):
  eps_GE = 1 in all four (the energy unit), so G and E separate below T_c = 0.3797.
  1  eps_GP = 0,  eps_PE = 1   P is a relabelled G: it mixes ideally into the G phase.
  2  eps_GP = 1,  eps_PE = 3   P separates from G, and G coats P|E (complete wetting needs
                               eps_PE >= eps_GP + eps_GE; margin 1, as in the onion runs, D-023).
  3  eps_GP = -1, eps_PE = 1   G-P contacts favoured, P stays out of E.
  4  eps_GP = 3,  eps_PE = 1   the mirror of case 2 (G <-> E): E coats P|G. Since x_G = x_E,
                               cases 2 and 4 must give the same statistics with G and E swapped.
In the engine's gauge (V_GG = -1, every bond touching E zero): V_PP = -eps_PE,
V_GP = (eps_GP - 1 - eps_PE) / 2. In the symmetric gauge V_GG = V_EE = -1/2, V_GE = 0 (plus a
P self-energy chosen per case) Luc's inequalities hold literally; see SYMMETRIC_GAUGE.

Expectation for case 3, stated before running: at 10% P and nearest-neighbour bonds, a P in an
alternating (checkerboard) patch has the same three G neighbours as an isolated P, so the
energy does not favour patches and entropy spreads the P's out. Expect P dispersed through the
G phase, rarely touching itself, with no alternating islands.

Protocol: the catalogue's long runs (refine_ranges.py canonical_long, D-022/D-023): 64 x 64
honeycomb, canonical, 50% local + 50% nonlocal swaps, 45 000 + 10 000 sweeps, energy every 20
sweeps, snapshot every 500. T = 0.2, 0.25, 0.3 (all below the G/E T_c = 0.38), 3 replicas.
"""
import argparse
import sys
from dataclasses import replace
from pathlib import Path

import full_simulator as fs
import sweep

X_G, X_P = 0.45, 0.10
TEMPERATURES = [0.2, 0.25, 0.3]
REPLICAS = 3

# case -> (eps_GP, eps_PE, Luc's ordering, what Luc wants to see); eps_GE = 1 throughout
CASES = {
    1: (0.0, 1.0, "Vpp ~ Vgp < Vpe", "P diffusing inside the G islands"),
    2: (1.0, 3.0, "Vpp < Vgp < Vpe", "P islands inside the G islands"),
    3: (-1.0, 1.0, "Vpg < Vpp < Vpe", "P alternating with G inside the G islands"),
    4: (3.0, 1.0, "Vpp < Vpe < Vgp", "P islands inside the E islands"),
}
# P self-energy f_P per case for the symmetric gauge (f_G = 1/4, f_E = -1/4); display only
F_P = {1: 0.25, 2: 1.0, 3: 0.25, 4: 0.0}


def engine_couplings(eps_GP, eps_PE):
    """(V_GP, V_PP) in the engine's gauge, V_GG = -1."""
    V_PP = -eps_PE
    return (eps_GP - 1.0 - eps_PE) / 2.0, V_PP


def symmetric_gauge(case):
    """All six V's after V_ab -> V_ab + f_a + f_b with f_G = 1/4, f_E = -1/4, f_P = F_P[case]."""
    V_GP, V_PP = engine_couplings(*CASES[case][:2])
    f = {"G": 0.25, "E": -0.25, "P": F_P[case]}
    V = {("G", "G"): -1.0, ("E", "E"): 0.0, ("G", "E"): 0.0,
         ("P", "P"): V_PP, ("G", "P"): V_GP, ("P", "E"): 0.0}
    return {a + b: v + f[a] + f[b] for (a, b), v in V.items()}


def jobs():
    base = fs.Params(ensemble="canonical", p_flip=0.0, p_local_swap=0.5, p_nonlocal_swap=0.5,
                     x_G=X_G, x_P=X_P, equil_sweeps=45000, measure_sweeps=10000,
                     sample_every=20, snapshot_every=500)
    out = []
    for case, (eps_GP, eps_PE, _, _) in CASES.items():
        V_GP, V_PP = engine_couplings(eps_GP, eps_PE)
        for T in TEMPERATURES:
            out.append(replace(base, V_GP=V_GP, V_PP=V_PP, T=T))
    return out


def case_of(V_GP, V_PP):
    for case, (eps_GP, eps_PE, _, _) in CASES.items():
        v = engine_couplings(eps_GP, eps_PE)
        if abs(v[0] - V_GP) < 1e-9 and abs(v[1] - V_PP) < 1e-9:
            return case
    return None


def _check():
    """The symmetric-gauge V's satisfy Luc's orderings and give back the chosen eps's."""
    for case, (eps_GP, eps_PE, _, _) in CASES.items():
        V = symmetric_gauge(case)
        assert V["GG"] == V["EE"] < V["GE"], case
        eps = lambda a, b: 2 * V[a + b] - V[a + a] - V[b + b]    # noqa: E731
        assert abs(eps("G", "E") - 1) < 1e-12 and abs(eps("G", "P") - eps_GP) < 1e-12
        assert abs(eps("P", "E") - eps_PE) < 1e-12
    V = {c: symmetric_gauge(c) for c in CASES}
    assert abs(V[1]["PP"] - V[1]["GP"]) < 1e-12 and V[1]["GP"] < V[1]["PE"]
    assert V[2]["PP"] < V[2]["GP"] < V[2]["PE"]
    assert V[3]["GP"] < V[3]["PP"] < V[3]["PE"]
    assert V[4]["PP"] < V[4]["PE"] < V[4]["GP"]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("out_dir")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--analyse", action="store_true")
    a = ap.parse_args()
    _check()
    if a.analyse:
        import island_analysis
        island_analysis.main(Path(a.out_dir))
        return
    sweep.run_sweep(jobs(), a.out_dir, replicas=REPLICAS, n_workers=a.workers)


if __name__ == "__main__":
    sys.exit(main())
