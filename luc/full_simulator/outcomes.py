"""
Outcome catalogue for the canonical runs (D-020): which arrangements occur, their A* and
(A*_G, A*_P, A*_E) vectors, and where in parameter space they occur.

    python outcomes.py OVERNIGHT_DIR EXTRA_DIR [--refine-dir REFINE_DIR] [--no-figures]

OVERNIGHT_DIR holds the overnight sweep (1:1 two-species and 1:1:1 compositions);
EXTRA_DIR the 2:2:1 runs of extra_compositions.py. Writes to EXTRA_DIR/analysis/, or with
REFINE_DIR (the finer grid and long low-T runs of refine_ranges.py) to REFINE_DIR/analysis/;
a point run twice keeps its longer-equilibrated run (PREFER_LONG).

Species are on the same footing. At fixed composition only the three exchange energies
    eps_ab = 2 V_ab - V_aa - V_bb
matter: the energy is the sum over unlike bonds of eps_ab / 2, plus a constant. Here
eps_GE = -V_GG = 1, eps_PE = -V_PP and eps_GP = 2 V_GP - V_GG - V_PP. eps > 0: the pair
separates; eps < 0: it alternates; on its own, a 1:1 pair orders below T_c = 0.3797 |eps|.

How a run is classified (snapshot averages over the measurement window; Luc's choices of
2026-12-07, D-020; every cut is a named constant):
  contact ratio  rho_ab = n(b|a) / x_b, how often a and b touch relative to a random
                 arrangement (1). With the composition, the per-species agreements A_X fix
                 every pair count (see pair_contacts), so rho comes from the A*_X vector.
                 A pair is "apart" when rho_ab < APART: it touches less than half as often
                 as at random. For a 1:1 pair this is exactly A* > 0.5.
  ordered        a species "ordered against itself" (alternating with, dispersed in, or
                 between other species): under ORDER_CRITERION = "self_avoid" (default) its
                 A*_X is at most SELF_AVOID times its lowest possible value, i.e. it rarely
                 touches itself; this is read off the A*_X vector, so every outcome is a
                 region of that vector. Under "alternation", the box-local alternation
                 measure of the maps is >= ALT (long-range sublattice order) instead.
The outcome follows from which pairs are apart and which species are ordered (classify):
separated / mixed / dispersed / alternating for two species; for three, the contact graph
(all apart; a pair mixed, dispersed or compound with the third apart; a hub dissolved in
or between two separated species, or, when one of those two is ordered as well
(HUB_END_ORDER), its compound with the hub or its dispersal in the hub, the hub also
spreading into the other; mixtures). Each outcome has an ideal A*_X vector
(ideal_a_star) where a single interface-free arrangement exists. A run is "borderline" when moving any cut by BORDER changes its outcome;
borderline runs are drawn lighter on the maps and avoided as gallery examples.
Where an outcome occurs is given as the observed ranges of eps/T in its own frame.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import analyze_overnight as an

SPECIES = ("G", "P", "E")
PAIRS = (("G", "P"), ("G", "E"), ("P", "E"))
APART = 0.5        # pair contact ratio below which a pair counts as apart (separated)
ALT = 0.5          # alternation measure from which a species counts as alternating
SELF_AVOID = 0.5   # a species avoids itself: A*_X <= SELF_AVOID * its lowest possible A*_X
ORDER_CRITERION = "self_avoid"   # what makes a species ordered against itself (alternating,
                  # dispersed, between): "self_avoid" (A*_X, short-range, read off the A*_X
                  # vector) or "alternation" (box-local alternation >= ALT, long-range)
BORDER = {"apart": 0.1, "alt_cut": 0.1, "self_avoid": 0.1}   # borderline test: cut +- this
ROLE_TOL = 0.01    # fractions this close count as equal when assigning M / m roles
HUB_END_ORDER = True   # hub outcomes (a, b apart, c touching both) also look at the two ends:
                   # when exactly one end is ordered, the outcome is named after its pair with
                   # the hub ('G·P compound, P also in E', 'G dispersed in P, P also in E');
                   # False: only the hub's order counts (between / dissolved). Luc, 2026-12-07
PREFER_LONG = True     # a parameter point also run with a longer equilibration (the long runs of
                       # refine_ranges.py) keeps only that run. Luc, 2026-12-08 (D-022)
WHERE_MIN_CLEAR = 3    # an outcome's ranges come from its clear (not borderline) runs; with fewer
                       # than this many, from all its runs, and the text says so (2026-12-08)
CASES = {          # composition case -> list of (x_G, x_P)
    "1:1": [(0.5, 0.5), (0.5, 0.0), (0.0, 0.5)],
    "1:1:1": [(1 / 3, 1 / 3)],
    "2:2:1": [(0.4, 0.4), (0.4, 0.2), (0.2, 0.4)],
}


# =============================================================================
# Energies, pair statistics, per-species alternation
# =============================================================================

def exchange_energies(V_GP, V_PP, V_GG=-1.0):
    """eps for each unlike pair, in the gauge V_GE = V_PE = V_EE = 0."""
    return {("G", "P"): 2 * V_GP - V_GG - V_PP, ("G", "E"): -V_GG, ("P", "E"): -V_PP}


def present_species(x):
    return [s for s in SPECIES if x[s] > 1e-9]


def pair_contacts(x, A):
    """Contact ratio rho_ab = n(b|a) / x_b for every pair of present species.
    x: {X: fraction}; A: {X: mean number of like neighbours (0..3)}. Each species' unlike
    contacts per site are U_X = x_X (3 - A_X) = sum over the other species of the bond
    density n_XY, so for three species n_ab = (U_a + U_b - U_c) / 2 and for two species
    n_ab = U_a. A random arrangement has n_ab = 3 x_a x_b, i.e. rho = 1."""
    present = present_species(x)
    U = {s: x[s] * (3 - A[s]) for s in present}
    rho = {}
    for a, b in PAIRS:
        if a not in present or b not in present:
            continue
        if len(present) == 2:
            n_ab = U[a]
        else:
            c = next(s for s in present if s not in (a, b))
            n_ab = (U[a] + U[b] - U[c]) / 2
        rho[(a, b)] = n_ab / (3 * x[a] * x[b])
    return rho


def lowest_a_star(x):
    """Lowest possible A*_X of a species at fraction x on a large honeycomb lattice: no like
    neighbours while x <= 1/2 (it fits on one sublattice), else the rest sits on the other
    sublattice with 3 like neighbours each, A_X = 3 (2x - 1) / x."""
    A = 0.0 if x <= 0.5 else 3 * (2 * x - 1) / x
    return (A / 3 - x) / (1 - x)


def species_alternation(r, s):
    """Box-local sublattice order of species s, relative to its shuffled baseline and its
    largest possible value min(1, 2x) (as analyze_overnight.alternation, per species)."""
    x = r[f"frac_{s}"]
    if not x >= an.MIN_FRACTION:
        return np.nan
    top, m, base = min(1.0, 2 * x), r[f"stag_box_{s}"], r[f"stag_box_rand_{s}"]
    if np.isfinite(m) and np.isfinite(base) and top - base > 0.05:
        return (m - base) / (top - base)
    return np.nan


# =============================================================================
# Classification
# =============================================================================

def roles(x, tol=ROLE_TOL):
    """Role of each present species: 'M' majority / 'm' minority when two species share the
    largest fraction and the third has less (2:2:1); otherwise None (all equivalent).
    Fractions are compared within tol: site counts are integers, so nominally equal
    fractions differ by up to 1/N (1638 vs 1639 sites at 2:2:1 on 64x64)."""
    present = present_species(x)
    if len(present) == 3:
        v = sorted(x[s] for s in present)
        if abs(v[1] - v[2]) < tol and v[0] < v[1] - tol:
            return {s: ("m" if abs(x[s] - v[0]) < tol else "M") for s in present}
    return {s: None for s in present}


# outcome kinds of three species: key template ({A}, {B}: the pair; {C}: the third species;
# for 'dispersed+apart', A is dispersed in B; for the hub kinds, A and B are the two species
# that are apart and C the hub touching both; for '…+also', A is the ordered end)
KEYS = {
    "all apart": "all apart",
    "mixed+apart": "{A}+{B} mixed, {C} apart",
    "dispersed+apart": "{A} dispersed in {B}, {C} apart",
    "compound+apart": "{A}·{B} compound, {C} apart",
    "dissolved": "{A}, {B} apart, {C} dissolved in both",
    "between": "{A}, {B} apart, {C} between them",
    "dispersed+also": "{A} dispersed in {C}, {C} also in {B}",
    "compound+also": "{A}·{C} compound, {C} also in {B}",
    "compound+dissolved": "{A}·{B} compound, {C} dissolved",
    "random": "random mixture",
    "one ordered": "mixture, {C} dispersed",
    "all ordered": "all avoid themselves",
}


def order_scores(x, alt, a_star, criterion=None):
    """How strongly each species is ordered against itself (alternating with, dispersed in or
    between other species): under 'self_avoid', A*_X / (lowest possible A*_X) (1: never
    touches itself, 0: random, < 0: clustered); under 'alternation', the box-local
    alternation measure."""
    criterion = criterion or ORDER_CRITERION
    if criterion == "self_avoid":
        return {s: a_star[s] / lowest_a_star(x[s]) for s in present_species(x)}
    return {s: alt.get(s, np.nan) for s in present_species(x)}


def classify(x, rho, alt, a_star, apart=APART, alt_cut=ALT, self_avoid=SELF_AVOID,
             criterion=None, hub_end_order=None):
    """Outcome of one run from its pair contacts and how ordered each species is.
    Returns dict(kind, key, detail, a, b, c, role_names): kind as in KEYS (two species:
    'separated', 'mixed', 'dispersed', 'alternating'); key species-agnostic (roles: M / m at
    2:2:1, else letters a, b, c by position); detail names the species; (a, b) the pair and c
    the third species (for the ideal vector).
    A species is "ordered" when its order score (order_scores) reaches the cut: self_avoid
    under ORDER_CRITERION 'self_avoid', alt_cut under 'alternation'. A pair in contact is
      a compound (alternating)  both ordered; for equal amounts, the mean score decides
      dispersed (a in b)        only a, the pair's clear minority, is ordered: every a is
                                surrounded by b
      mixed                     otherwise.
    Two species: 'separated' (apart), else the pair relation.
    Three species: the pairs that are not apart form a contact graph.
      no contact      'all apart'
      one contact     the pair relation, the third species apart from both
      two (a hub c touching a and b, which are apart from each other)
                      with HUB_END_ORDER, when exactly one end (a) is ordered: its relation
                      with the hub, 'compound+also' (a·c compound, the rest of c in b) or
                      'dispersed+also' (a dispersed in c, c also in b); otherwise
                      'between' when c is ordered (c sits between a and b, alternating with
                      them locally), else 'dissolved' (c dissolved in both phases)
      all three       'random' (none ordered), 'compound+dissolved' (two), 'one ordered',
                      'all ordered'."""
    criterion = criterion or ORDER_CRITERION
    hub_end_order = HUB_END_ORDER if hub_end_order is None else hub_end_order
    present = present_species(x)
    role = roles(x)
    score = order_scores(x, alt, a_star, criterion)
    cut = self_avoid if criterion == "self_avoid" else alt_cut
    ordered = {s: bool(score[s] >= cut) for s in present}
    touch = {p: rho[p] >= apart for p in rho}

    def relation(a, b):
        """('compound' | 'dispersed' | 'mixed', a, b); for 'dispersed', a is in b."""
        if abs(x[a] - x[b]) < ROLE_TOL:
            return ("compound" if np.nanmean([score[a], score[b]]) >= cut else "mixed"), a, b
        lo, hi = (a, b) if x[a] < x[b] else (b, a)
        if ordered[lo] and ordered[hi]:
            return "compound", a, b
        if ordered[lo]:
            return "dispersed", lo, hi
        return "mixed", a, b

    def out(kind, a=None, b=None, c=None):
        if kind not in ("dispersed+apart", "dispersed+also", "compound+also") \
                and a is not None and b is not None and role[a] == "m" and role[b] == "M":
            a, b = b, a                                  # majority first in the key
        names = {"A": role.get(a) or "a", "B": role.get(b) or "b", "C": role.get(c) or "c"}
        key = KEYS.get(kind, kind).format(**names)
        detail = KEYS.get(kind, kind).format(A=a, B=b, C=c)
        if kind == "random":
            detail = "+".join(present) + " mixed"
        elif kind == "all apart":
            detail = ", ".join(present) + " apart"
        return dict(kind=kind, key=key, detail=detail, a=a, b=b, c=c,
                    role_names=(names["A"], names["B"], names["C"]))

    if len(present) == 2:
        a, b = present
        if not touch[(a, b)]:
            return dict(kind="separated", key="separated", detail=f"{a}, {b} apart", a=a, b=b,
                        c=None)
        rel, a, b = relation(a, b)
        kind = {"compound": "alternating", "dispersed": "dispersed", "mixed": "mixed"}[rel]
        detail = {"alternating": f"{a}·{b} alternate", "dispersed": f"{a} dispersed in {b}",
                  "mixed": f"{a}+{b} mixed"}[kind]
        return dict(kind=kind, key=kind, detail=detail, a=a, b=b, c=None)
    edges = [p for p in touch if touch[p]]
    if not edges:
        return out("all apart")
    if len(edges) == 1:
        a, b = edges[0]
        c = next(s for s in present if s not in (a, b))
        rel, a, b = relation(a, b)
        return out({"compound": "compound+apart", "dispersed": "dispersed+apart",
                    "mixed": "mixed+apart"}[rel], a, b, c)
    if len(edges) == 2:
        c = next(s for s in present if all(s in p for p in edges))
        a, b = [s for s in present if s != c]
        if hub_end_order and ordered[a] != ordered[b]:
            end, other = (a, b) if ordered[a] else (b, a)
            rel, d1, _ = relation(end, c)
            if rel == "compound":
                return out("compound+also", end, other, c)
            if rel == "dispersed" and d1 == end:
                return out("dispersed+also", end, other, c)
        return out("between" if ordered[c] else "dissolved", a, b, c)
    ord_species = [s for s in present if ordered[s]]
    if not ord_species:
        return out("random")
    if len(ord_species) == 2:
        a, b = ord_species
        return out("compound+dissolved", a, b, next(s for s in present if s not in ord_species))
    if len(ord_species) == 1:
        return out("one ordered", c=ord_species[0])
    return out("all ordered")


def borderline(x, rho, alt, a_star, nominal):
    """True when moving any single cut (APART, ALT, SELF_AVOID) by BORDER changes the
    outcome (its species-specific detail)."""
    cuts = {"apart": APART, "alt_cut": ALT, "self_avoid": SELF_AVOID}
    for name, step in BORDER.items():
        for sign in (-1, 1):
            moved = dict(cuts, **{name: cuts[name] + sign * step})
            if classify(x, rho, alt, a_star, **moved)["detail"] != nominal["detail"]:
                return True
    return False


# =============================================================================
# Ideal arrangements
# =============================================================================

def ideal_a_star(kind, x, a=None, b=None, c=None):
    """A*_X of every present species for the perfect arrangement of an outcome (no
    interfaces), from its like-neighbour numbers A_X:
      all apart / separated   A_X = 3
      random / mixed          A_X = 3 x_X
      alternating (1:1)       A_X = 0
      a+b mixed, c apart      A_a = 3 x_a / (x_a + x_b), A_c = 3
      a·b compound, c apart   the 1:1 compound has no like contacts; an excess of a (or b)
                              forms its own domain: A_a = 3 max(0, x_a - x_b) / x_a, A_c = 3
      a dispersed in b (c apart)  every a surrounded by b (x_a < x_b): A_a = 0,
                              A_b = 3 (x_b - x_a) / x_b, A_c = 3. The same pair counts as an
                              a·b compound next to a domain of the excess b, so the same vector
      c dissolved in a and b  c at the same local fraction x_c in both phases, at random:
                              A_a = A_b = 3 (1 - x_c), A_c = 3 x_c
      c between a and b       as above, but c never touches itself (needs x_c <= 1/2):
                              A_a = A_b = 3 (1 - 2 x_c) / (1 - x_c), A_c = 0
      a·b compound, c dissolved   c at random on the compound's sites (x_a = x_b only):
                              A_a = A_b = 0, A_c = 3 x_c
      a·c compound, c also in b   a 1:1 compound with c; the spare c (x_c - x_a, needs
                              0 < x_c - x_a <= x_b) dispersed in b, never touching itself:
                              A_a = A_c = 0, A_b = 3 - 3 (x_c - x_a) / x_b
      a dispersed in c, c also in b   no single arrangement (how c splits between a's
                              region and b is free)
    Returns {X: A*_X} (nan where the outcome has no single ideal arrangement)."""
    present = present_species(x)
    nan = {s: np.nan for s in present}
    if kind in ("separated", "all apart"):
        A = {s: 3.0 for s in present}
    elif kind in ("mixed", "random"):
        A = {s: 3 * x[s] for s in present}
    elif kind == "alternating":
        if any(x[s] > 0.5 + 1e-9 for s in present):
            return nan
        A = {s: 0.0 for s in present}
    elif kind == "mixed+apart":
        A = {a: 3 * x[a] / (x[a] + x[b]), b: 3 * x[b] / (x[a] + x[b]), c: 3.0}
    elif kind == "compound+apart":
        A = {a: 3 * max(0.0, x[a] - x[b]) / x[a], b: 3 * max(0.0, x[b] - x[a]) / x[b], c: 3.0}
    elif kind in ("dispersed", "dispersed+apart"):
        A = {a: 0.0, b: 3 * (x[b] - x[a]) / x[b]}
        if c is not None:
            A[c] = 3.0
    elif kind == "dissolved":
        A = {a: 3 * (1 - x[c]), b: 3 * (1 - x[c]), c: 3 * x[c]}
    elif kind == "between":
        if x[c] > 0.5:
            return nan
        A = {a: 3 * (1 - 2 * x[c]) / (1 - x[c]), b: 3 * (1 - 2 * x[c]) / (1 - x[c]), c: 0.0}
    elif kind == "compound+dissolved":
        if abs(x[a] - x[b]) > ROLE_TOL:
            return nan
        A = {a: 0.0, b: 0.0, c: 3 * x[c]}
    elif kind == "compound+also":
        spare = x[c] - x[a]
        if not ROLE_TOL < spare <= x[b]:
            return nan
        A = {a: 0.0, c: 0.0, b: 3 - 3 * spare / x[b]}
    else:
        return nan
    return {s: (A[s] / 3 - x[s]) / (1 - x[s]) for s in present}


def overall_a_star(x, a_star_x):
    """A* from the A*_X: their mean weighted by x_X (1 - x_X)."""
    w = {s: x[s] * (1 - x[s]) for s in a_star_x}
    return sum(w[s] * a_star_x[s] for s in w) / sum(w.values())


# =============================================================================
# Data
# =============================================================================

def case_of(x_G, x_P):
    for case, comps in CASES.items():
        if any(abs(x_G - a) < 1e-6 and abs(x_P - b) < 1e-6 for a, b in comps):
            return case
    return None


def describe_run(r):
    """Outcome of one run (a row of analyze_overnight.collect) as a flat dict."""
    x = {s: r[f"frac_{s}"] for s in SPECIES}
    present = present_species(x)
    A = {s: r[f"agreement_{s}"] for s in present}
    a_star = {s: r[f"agreement_norm_{s}"] for s in present}
    rho = pair_contacts(x, A)
    alt = {s: species_alternation(r, s) for s in present}
    o = classify(x, rho, alt, a_star)
    score = order_scores(x, alt, a_star)
    ideal = ideal_a_star(o["kind"], x, o["a"], o["b"], o["c"])
    eps = exchange_energies(r.V_GP, r.V_PP, r.V_GG)
    row = dict(run_id=r.run_id, stage_dir=r.get("stage_dir", ""), case=case_of(r.x_G, r.x_P),
               x_G=r.x_G, x_P=r.x_P, T=r["T"],
               V_GP=r.V_GP, V_PP=r.V_PP, drift_z=r.drift_z_energy, A_star=r.agreement_norm,
               kind=o["kind"], outcome=o["key"], detail=o["detail"],
               borderline=borderline(x, rho, alt, a_star, o),
               sp_a=o["a"], sp_b=o["b"], sp_c=o["c"],
               role_names="".join(o.get("role_names", ("a", "b", ""))),
               ideal_A_star=overall_a_star(x, ideal) if all(np.isfinite(list(ideal.values())))
               else np.nan,
               dist_ideal=float(np.sqrt(sum((a_star[s] - ideal[s]) ** 2 for s in present))))
    for s in SPECIES:
        row[f"x_{s}_run"] = x[s]
        row[f"A_star_{s}"] = a_star.get(s, np.nan)
        row[f"ideal_A_star_{s}"] = ideal.get(s, np.nan)
        row[f"alt_{s}"] = alt.get(s, np.nan)
        row[f"order_{s}"] = score.get(s, np.nan)
    for (a, b) in PAIRS:
        row[f"rho_{a}{b}"] = rho.get((a, b), np.nan)
        row[f"eps_{a}{b}"] = eps[(a, b)]
    return row


def describe_runs(df):
    """One row per run of the three cases (see describe_run)."""
    keep = [case_of(xg, xp) is not None for xg, xp in zip(df.x_G, df.x_P)]
    return pd.DataFrame([describe_run(r) for _, r in df[keep].iterrows()])


def load(overnight_dir, extra_dir, refine_dir=None, prefer_long=None):
    """Every finished canonical run of the overnight sweep, the 2:2:1 runs and, if given, the
    refine_ranges.py runs (its canonical/ and canonical_long/ stages)."""
    stages = [(Path(d) / "canonical", Path(d) / "analysis" / "observables_canonical.csv")
              for d in (overnight_dir, extra_dir)]
    if refine_dir:
        stages += [(Path(refine_dir) / sub, Path(refine_dir) / "analysis" / f"observables_{sub}.csv")
                   for sub in ("canonical", "canonical_long")]
    frames = []
    for stage, cache in stages:
        if (stage / "runs").exists():
            frames.append(an.collect(stage, cache).assign(stage_dir=str(stage)))
    df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    return prefer_longest(df) if (PREFER_LONG if prefer_long is None else prefer_long) else df


POINT = ("x_G", "x_P", "V_GP", "V_PP", "V_GG", "T")    # what makes two runs the same point


def prefer_longest(df):
    """One run per parameter point: where a point was run more than once, the run with the
    longest equilibration (the long low-T runs of refine_ranges.py replace the standard ones)."""
    if df.empty or "equil_sweeps" not in df:
        return df
    key = df[[c for c in POINT if c in df]].round(6).astype(str).agg("|".join, axis=1)
    keep = (df.assign(_k=key).sort_values("equil_sweeps", ascending=False, kind="stable")
            .drop_duplicates("_k").index)
    return df.loc[sorted(keep)].reset_index(drop=True)


# =============================================================================
# Figures and catalogue
# =============================================================================

KIND_ORDER = ["separated", "mixed", "dispersed", "alternating",
              "all apart", "mixed+apart", "dispersed+apart", "compound+apart", "dissolved",
              "between", "dispersed+also", "compound+also", "compound+dissolved",
              "one ordered", "all ordered", "random"]
HUB_PAIR_KINDS = ("dispersed+also", "compound+also")   # hub kinds named after one end's pair
MAP_INK = {"present": "#4d4d4d", "borderline": "#bdbdbd", "absent": "#f2f2f2"}
OUTCOME_1TO1 = {"alternating": "#1757ac", "mixed": "#a6a6a6", "separated": "#c22b2b"}  # A* poles
EDGE_MARKER = {"G+P": "o", "G+E": "s", "P+E": "^"}
GALLERY_EXAMPLES = 3     # example runs per outcome in a gallery


def _sig(v, nd=2):
    if not np.isfinite(v):
        return "–"
    t = f"{v + 0.0:+.{nd}f}"
    return ("+" + t[1:] if float(t) == 0 else t).replace("-", "−")


def _num(v):
    """Short number with a real minus sign and no negative zero: -0.0 -> '0'."""
    return f"{v + 0.0:g}".replace("-", "−")


def ordered_keys(runs):
    kinds = runs.groupby("outcome").kind.first()
    return sorted(kinds.index, key=lambda k: (KIND_ORDER.index(kinds[k]), k))


def reduced_couplings(q):
    """eps/T of the outcome's pairs, in its own frame: {'ab': .., 'ac': .., 'bc': ..} with
    (a, b) the outcome's pair and c the third species (ac <= bc); for the hub kinds named
    after one end's pair (HUB_PAIR_KINDS: a the ordered end, b the other end, c the hub)
    {'ab', 'a-c', 'b-c'} unsorted; for outcomes without a distinguished pair,
    {'min': .., 'max': ..} over the present pairs."""
    present = [s for s in SPECIES if q[f"x_{s}_run"] > 1e-9]
    e = {frozenset(p): q[f"eps_{p[0]}{p[1]}"] / q["T"] for p in PAIRS
         if p[0] in present and p[1] in present}
    if q.kind in ("separated", "mixed", "dispersed", "alternating"):
        return {"ab": next(iter(e.values()))}
    if not isinstance(q.sp_c, str) or not isinstance(q.sp_a, str):
        return {"min": min(e.values()), "max": max(e.values())}
    e_ab = e[frozenset((q.sp_a, q.sp_b))]
    e_ac, e_bc = e[frozenset((q.sp_a, q.sp_c))], e[frozenset((q.sp_b, q.sp_c))]
    if q.kind in HUB_PAIR_KINDS:
        return {"ab": e_ab, "a-c": e_ac, "b-c": e_bc}
    ac, bc = sorted([e_ac, e_bc])
    return {"ab": e_ab, "ac": ac, "bc": bc}


def where_lines(g):
    """Observed ranges of eps/T in the outcome's frame, as lines of text: over its clear (not
    borderline) runs, or over all its runs when fewer than WHERE_MIN_CLEAR are clear (then a
    last line says so)."""
    clear = g[~g.borderline.astype(bool)]
    use = clear if len(clear) >= WHERE_MIN_CLEAR else g
    d = pd.DataFrame([reduced_couplings(q) for _, q in use.iterrows()])
    rng = lambda c: f"{_sig(d[c].min(), 1)} … {_sig(d[c].max(), 1)}"      # noqa: E731
    if "min" in d:
        lines = [f"lowest pair ε/T {rng('min')}", f"highest pair ε/T {rng('max')}"]
    elif "a-c" in d:
        lines = [f"the pair with the hub: ε/T {rng('a-c')}",
                 f"hub with the other: ε/T {rng('b-c')}",
                 f"the two that are apart: ε/T {rng('ab')}"]
    elif "ac" not in d:
        lines = [f"ε/T {rng('ab')}"]
    else:
        lines = [f"ε_ab/T {rng('ab')}", f"c with a or b: lower {rng('ac')}",
                 f"                higher {rng('bc')}"]
    if use is g and len(clear) < len(g):
        lines.append(f"(over all {len(g)} runs: only {len(clear)} clear)")
    return lines


def where_text(g):
    return "; ".join(line.strip() for line in where_lines(g))


def roles_of(q):
    """A run's species in the order its outcome's name reads them, (a, b, c) or for the
    HUB_PAIR_KINDS (a, c, b), and their labels (M / m at 2:2:1, else a, b, c). Outcomes
    without a distinguished pair (all apart, mixtures) list the species by role (M before m)
    and then species order, the ordered species of 'mixture, c dispersed' last; their labels
    are the roles (2:2:1) or the species names."""
    if isinstance(q.sp_a, str) and isinstance(q.sp_b, str):
        sp = [q.sp_a, q.sp_b] + ([q.sp_c] if isinstance(q.sp_c, str) else [])
        labels = list(q.role_names)[:len(sp)]
        if q.kind in HUB_PAIR_KINDS:
            sp, labels = [sp[0], sp[2], sp[1]], [labels[0], labels[2], labels[1]]
        return sp, labels
    r = roles({s: q[f"x_{s}_run"] for s in SPECIES})
    last = q.sp_c if isinstance(q.sp_c, str) else None
    sp = sorted([s for s in r if s != last], key=lambda s: (r[s] == "m", SPECIES.index(s)))
    sp += [last] if last else []
    return sp, [r[s] or s for s in sp]


def ideal_in_roles(g):
    """Ideal (A*_a, A*_b, A*_c) of an outcome, from its first run, and the labels (roles_of)."""
    q = g.iloc[0]
    sp, labels = roles_of(q)
    return [q[f"ideal_A_star_{s}"] for s in sp], labels


def measured_in_roles(g):
    """Mean measured (A*_a, A*_b, A*_c) and A* of an outcome's runs, in the order of
    roles_of, over the runs that are not borderline (all runs if every one is)."""
    use = g[~g.borderline] if (~g.borderline).any() else g
    vecs = np.array([[q[f"A_star_{s}"] for s in roles_of(q)[0]] for _, q in use.iterrows()],
                    float)
    return list(np.nanmean(vecs, axis=0)), float(use.A_star.mean())


def two_species_figure(runs, path):
    """1:1 runs of the three binary edges on one (eps, T) diagram: the outcome depends only on
    eps/T. Lines: exact T_c = 0.3797 |eps| and the exact A* = 0.5 crossing (T = 0.5035 eps)."""
    import matplotlib.pyplot as plt
    import plotting as pl
    d = runs[runs.drift_z.abs() <= an.DRIFT_Z].copy()
    d["edge"] = np.where(d.x_P_run < 1e-9, "G+E", np.where(d.x_G_run < 1e-9, "P+E", "G+P"))
    d["eps"] = [r[f"eps_{r.edge[0]}{r.edge[2]}"] for _, r in d.iterrows()]
    dodge = {"G+P": -0.09, "G+E": 0.0, "P+E": 0.09}
    with plt.rc_context(pl.STYLE):
        fig, ax = plt.subplots(figsize=(7.2, 4.6))
        e = np.linspace(-4.3, 4.3, 400)
        ax.plot(e, an.TC_PER_EPS * np.abs(e), color=pl.INK_2, lw=1, zorder=1)
        cross = 1 / 1.98614                      # exact A* = 0.5 crossing, eps/T = 1.986
        ax.plot(e, cross * np.abs(e), color=pl.INK_2, lw=1, ls=(0, (1, 1.5)), zorder=1)
        for o, col in OUTCOME_1TO1.items():
            for edge, m in EDGE_MARKER.items():
                s = d[(d.outcome == o) & (d.edge == edge)]
                ax.scatter(s.eps + dodge[edge], s["T"], marker=m, s=22, color=col,
                           edgecolors="white", linewidths=0.6, zorder=3)
        b = d[d.borderline]
        ax.scatter(b.eps + b.edge.map(dodge), b["T"], s=60, facecolors="none",
                   edgecolors=pl.INK, linewidths=0.6, zorder=2)
        ax.set_yscale("log")
        ax.set_xlabel("exchange energy of the pair, ε_ab = 2V_ab − V_aa − V_bb")
        ax.set_ylabel("T")
        ax.set_xlim(-4.4, 4.4)
        Ts = sorted(d["T"].unique())
        ax.set_yticks(Ts, [f"{t:g}" for t in Ts])
        ax.minorticks_off()
        ax.set_ylim(0.13, 2.3)
        from matplotlib.lines import Line2D
        h = [Line2D([], [], marker="o", ls="", color=c, markersize=6, label=o)
             for o, c in OUTCOME_1TO1.items()]
        h += [Line2D([], [], marker=m, ls="", color=pl.INK_2, markerfacecolor="none",
                     markersize=6, label=f"{edge} at 1:1") for edge, m in EDGE_MARKER.items()]
        h += [Line2D([], [], marker="o", ls="", markersize=9, markerfacecolor="none",
                     markeredgecolor=pl.INK, label="borderline"),
              Line2D([], [], color=pl.INK_2, lw=1, label="exact T_c = 0.38 |ε|"),
              Line2D([], [], color=pl.INK_2, lw=1, ls=(0, (1, 1.5)),
                     label="exact |A*| = 0.5: T = 0.50 |ε|")]
        ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3,
                  fontsize=7.5, handletextpad=0.3, columnspacing=1.2)
        ax.set_title("Two species at 1:1 (edges G+P, G+E, P+E): the outcome depends only on ε/T",
                     loc="left")
        fig.savefig(path, dpi=170)
        plt.close(fig)


def outcome_map(runs, path, title):
    """Where each outcome occurs at one composition: a row per outcome, a column per T; each
    panel is the V_GP x V_PP grid with that outcome's runs filled (borderline lighter). The
    letter names the species in role c (the one apart, dissolved or in between). Runs that
    had not reached a plateau (|drift z| > DRIFT_Z) are left out and shown in the last row."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    import plotting as pl
    vgp, vpp, Ts = (sorted(runs[c].unique()) for c in ("V_GP", "V_PP", "T"))
    ok = runs[runs.drift_z.abs() <= an.DRIFT_Z]
    keys = ordered_keys(ok) + ["not equilibrated (|z| > 3)"]
    cell, gx, gy, left, top, bottom = 0.15, 0.14, 0.32, 2.35, 0.95, 0.45
    pw, ph = len(vgp) * cell, len(vpp) * cell
    W = left + len(Ts) * (pw + gx) + 0.1
    H = top + len(keys) * (ph + gy) + bottom
    cmap = ListedColormap([MAP_INK["absent"], MAP_INK["borderline"], MAP_INK["present"]])
    with plt.rc_context(pl.STYLE):
        fig = plt.figure(figsize=(W, H))
        fig.text(0.1 / W, 1 - 0.12 / H, title, ha="left", va="top", fontsize=11)
        fig.text(0.1 / W, 1 - 0.42 / H,
                 "dark: the run has this outcome; light: borderline (a cut moved by its margin "
                 "changes it);\nletter: the species in role c (apart, dissolved, between, or "
                 "the hub that is 'also in' the other). ε_GE = 1, ε_PE = −V_PP, "
                 "ε_GP = 1 − V_PP + 2V_GP.",
                 ha="left", va="top", fontsize=7.5, color=pl.INK_2)
        for i, key in enumerate(keys):
            y0 = H - top - (i + 1) * (ph + gy) + gy
            if i == len(keys) - 1:
                g, n = runs[runs.drift_z.abs() > an.DRIFT_Z], None
            else:
                g = ok[ok.outcome == key]
                n = len(g)
            label = key if n is None else f"{key}\n{n} runs, {int(g.borderline.sum())} borderline"
            fig.text(0.1 / W, (y0 + ph / 2) / H, label, ha="left", va="center", fontsize=7.8,
                     linespacing=1.35)
            for j, T in enumerate(Ts):
                ax = fig.add_axes([(left + j * (pw + gx)) / W, y0 / H, pw / W, ph / H])
                M = np.zeros((len(vpp), len(vgp)))
                gt = g[np.isclose(g["T"], T)]
                for _, q in gt.iterrows():
                    ii, jj = vpp.index(q.V_PP), vgp.index(q.V_GP)
                    M[ii, jj] = 1 if (n is not None and q.borderline) else 2
                    letter = q.sp_c if (n is not None and isinstance(q.sp_c, str)) else ""
                    if letter:
                        ax.text(jj, ii, letter, ha="center", va="center", fontsize=5.2,
                                color="white" if M[ii, jj] == 2 else pl.INK)
                ax.pcolormesh(np.arange(len(vgp) + 1) - 0.5, np.arange(len(vpp) + 1) - 0.5, M,
                              cmap=cmap, vmin=0, vmax=2, edgecolors="white", linewidth=0.6)
                ax.set_xlim(-0.5, len(vgp) - 0.5)
                ax.set_ylim(-0.5, len(vpp) - 0.5)
                for sp in ax.spines.values():
                    sp.set_visible(False)
                ax.tick_params(length=0, labelsize=6, pad=1.5)
                ax.set_xticks([vgp.index(v) for v in vgp if v in (min(vgp), 0.0, max(vgp))],
                              [pl._fmt(v) for v in vgp if v in (min(vgp), 0.0, max(vgp))]
                              if i == len(keys) - 1 else [])
                ax.set_yticks([0, len(vpp) - 1], [pl._fmt(vpp[0]), pl._fmt(vpp[-1])] if j == 0 else [])
                if i == 0:
                    ax.set_title(f"T = {T:g}", fontsize=8, loc="center", pad=3)
                if j == 0 and i == len(keys) - 1:
                    ax.set_xlabel("V_GP", fontsize=6.5, labelpad=1)
                    ax.set_ylabel("V_PP", fontsize=6.5, labelpad=0)
        fig.savefig(path, dpi=170)
        plt.close(fig)


def gallery_picks(g, n=GALLERY_EXAMPLES):
    """Up to n example runs of one outcome: equilibrated and not borderline when possible,
    the best match to the ideal vector for each species assignment (detail), best first."""
    g = g[g.drift_z.abs() <= an.DRIFT_Z]
    pool = g[~g.borderline] if (~g.borderline).any() else g
    best = pool.sort_values(["dist_ideal", "run_id"], na_position="last").groupby("detail").head(1)
    return best.sort_values(["dist_ideal", "run_id"], na_position="last").head(n)


def energy_trace(ax, res, drift_z=None):
    """A run's energy per site against sweeps: dashed line at the end of equilibration, the
    measurement window shaded. The y range follows the trace after the first 10% of the
    sweeps, so the drop from the random start does not flatten the rest."""
    import plotting as pl
    from matplotlib.ticker import MaxNLocator
    sw = np.asarray(res["sample_sweeps"], float) / 1000
    e = np.asarray(res["energy"], float)
    eq = res["params"]["equil_sweeps"] / 1000
    tail = e[sw >= 0.1 * sw[-1]]
    lo, hi = float(tail.min()), float(tail.max())
    pad = 0.1 * (hi - lo) if hi > lo else 0.01
    ax.axvspan(eq, sw[-1], color=pl.GRID, lw=0)
    ax.plot(sw, e, lw=0.6, color=pl.INK)
    ax.axvline(eq, color=pl.INK_2, lw=0.5, ls=(0, (2, 2)))
    ax.set_xlim(0, sw[-1])
    ax.set_ylim(lo - pad, hi + pad)
    ax.set_xticks([0, eq, sw[-1]])
    ax.set_xticklabels([f"{v:g}k" if v else "0" for v in (0, eq, sw[-1])])
    ax.yaxis.set_major_locator(MaxNLocator(3))
    ax.tick_params(labelsize=5, length=1.5, pad=1, width=0.4)
    for s in ax.spines.values():
        s.set_linewidth(0.4)
        s.set_color(pl.AXIS)
    ax.set_ylabel("E/N", fontsize=5.5, labelpad=1)
    if drift_z is not None and np.isfinite(drift_z):
        ax.text(0.99, 0.94, f"drift z {drift_z:+.1f}", transform=ax.transAxes, ha="right",
                va="top", fontsize=5, color=pl.INK_2)


SNAP_ASPECT = 1.5 / (np.sqrt(3) / 2)   # height / width of a 64 x 64 box in the true geometry


def gallery(runs, path, title, subtitle, top=1.65):
    """One row per outcome: name, ideal A*_X vector and where it occurs (eps/T ranges), then
    up to GALLERY_EXAMPLES snapshots (final configuration) with their energy trace below and
    the measured A*, A*_X. top: height (inches) above the first row for the title, subtitle
    and colour legend."""
    import matplotlib.pyplot as plt
    import full_simulator as fs
    import plotting as pl
    ok = runs[runs.drift_z.abs() <= an.DRIFT_Z]
    keys = ordered_keys(ok)
    w, text_w, gx, text_h, title_h = 1.3, 3.0, 0.75, 0.95, 0.22     # gx: room for the example text
    aspect = SNAP_ASPECT if an.SNAPSHOT_STYLE == "triangles" else 1.0
    hs, tg, th, tl = w * aspect, 0.07, 0.48, 0.16    # snapshot, gap, energy trace, its labels
    W = 0.15 + text_w + GALLERY_EXAMPLES * (w + gx)
    row_h = title_h + hs + tg + th + tl + text_h
    H = top + len(keys) * row_h + 0.15
    with plt.rc_context(pl.STYLE):
        fig = plt.figure(figsize=(W, H))
        fig.text(0.12 / W, 1 - 0.12 / H, title, ha="left", va="top", fontsize=12)
        if subtitle:
            fig.text(0.12 / W, 1 - 0.45 / H, subtitle, ha="left", va="top", fontsize=7.4,
                     color=pl.INK_2, linespacing=1.4)
        for i, key in enumerate(keys):
            g = ok[ok.outcome == key]
            y_text = H - top - (i + 1) * row_h            # bottom of the row: the example text
            y_trace = y_text + text_h + tl
            y0 = y_trace + th + tg                          # bottom of the snapshots
            ideal, roles_ = ideal_in_roles(g)
            nb = int(g.borderline.sum())
            lines = [f"{len(g)} runs ({nb} borderline)" + ("  — all borderline" if nb == len(g)
                                                             else "")]
            lab = ", ".join(f"A*_{r}" for r in roles_)
            has_ideal = ideal is not None and all(np.isfinite(ideal))
            if has_ideal:
                lines += [f"ideal ({lab})", "  = (" + ", ".join(_sig(v) for v in ideal) + ")"
                          + f",  A* {_sig(g.iloc[0].ideal_A_star)}"]
            else:
                lines += ["ideal: no single arrangement"]
            mv, ma = measured_in_roles(g)
            lines += ["measured mean" + ("" if has_ideal else f" ({lab})")
                      + (", not borderline" if nb < len(g) else ""),
                      "  = (" + ", ".join(_sig(v) for v in mv) + f"),  A* {_sig(ma)}"]
            lines += ["where:"] + [f"  {line}" for line in where_lines(g)]
            fig.text(0.12 / W, (y0 + hs) / H, key, ha="left", va="top", fontsize=9.5)
            fig.text(0.12 / W, (y0 + hs - 0.22) / H, "\n".join(lines), ha="left", va="top",
                     fontsize=7.2, color=pl.INK_2, linespacing=1.4)
            for j, (_, q) in enumerate(gallery_picks(g).iterrows()):
                x = 0.15 + text_w + j * (w + gx)
                ax = fig.add_axes([x / W, y0 / H, w / W, hs / H])
                res = fs.load(Path(q.stage_dir) / "runs" / f"{q.run_id}.npz")
                an._state_image(ax, res["final_state"], res["params"]["n_rows"], res["params"]["n_cols"])
                ax.set_title(q.detail + ("  (borderline)" if q.borderline else ""),
                             fontsize=7.2, loc="left", pad=2)
                energy_trace(fig.add_axes([x / W, y_trace / H, w / W, th / H]), res, q.drift_z)
                vec = lambda pre: "(" + ", ".join(_sig(q[f"{pre}{s}"]) for s in SPECIES) + ")"  # noqa
                txt = [f"V_GP {_num(q.V_GP)}, V_PP {_num(q.V_PP)}, T {q['T']:g}",
                       f"ε: GP {_num(q.eps_GP)}, GE {_num(q.eps_GE)}, PE {_num(q.eps_PE)}",
                       f"A* {_sig(q.A_star)}  (ideal {_sig(q.ideal_A_star)})",
                       f"A*_(G,P,E) {vec('A_star_')}",
                       f"ideal         {vec('ideal_A_star_')}"]
                fig.text(x / W, (y_text + text_h - 0.02) / H, "\n".join(txt), ha="left", va="top",
                         fontsize=6.3, color=pl.INK, linespacing=1.3, family="DejaVu Sans Mono")
        handles = [plt.Line2D([], [], marker="s", ls="", markersize=7, markerfacecolor=pl.COLOR[st],
                              markeredgecolor=pl.AXIS if st == fs.E else "none", label=pl.LABEL[st])
                   for st in (fs.G, fs.P, fs.E)]
        fig.legend(handles=handles, loc="upper left",
                   bbox_to_anchor=(0.06 / W, 1 - (top - 0.28) / H),
                   frameon=False, fontsize=8, ncol=3, handletextpad=0.3)
        fig.savefig(path, dpi=150)
        plt.close(fig)


def catalogue_table(runs, case):
    """Markdown table of one case: outcome, ideal vector (role order), ideal A*, mean measured
    vector and A* (runs not borderline), runs, where (eps/T ranges), best example with its
    measured vector."""
    ok = runs[runs.drift_z.abs() <= an.DRIFT_Z]
    out = ["| outcome | ideal A*_X (in the order the name reads) | ideal A* | measured mean A*_X, A* "
           "| runs (borderline) | where (ε/T) | example: V_GP, V_PP, T → A*_(G,P,E) |",
           "|---|---|---|---|---|---|---|"]
    for key in ordered_keys(ok):
        g = ok[ok.outcome == key]
        ideal, roles_ = ideal_in_roles(g)
        iv = ("(" + ", ".join(_sig(v) for v in ideal) + ") for (" + ", ".join(roles_) + ")"
              if ideal is not None and all(np.isfinite(ideal)) else "–")
        mv, ma = measured_in_roles(g)
        ms = "(" + ", ".join(_sig(v) for v in mv) + f"), {_sig(ma)}"
        ex = gallery_picks(g, 1)
        exs = "–"
        if len(ex):
            q = ex.iloc[0]
            exs = (f"{q.detail}: {_num(q.V_GP)}, {_num(q.V_PP)}, {q['T']:g} → ("
                   + ", ".join(_sig(q[f'A_star_{s}']) for s in SPECIES) + ")")
        out.append(f"| {key} | {iv} | {_sig(g.iloc[0].ideal_A_star)} | {ms} | {len(g)} "
                   f"({int(g.borderline.sum())}) | {where_text(g)} | {exs} |")
    return "\n".join(out)




CRITERION_TEXT = {
    "self_avoid": "a species is ordered against itself (alternating, dispersed, between) when "
                  "A*_X ≤ {sa} × its lowest possible value",
    "alternation": "a species is ordered against itself (alternating, dispersed, between) when "
                   "its box-local alternation ≥ {alt}",
}
SUBTITLE = ("Canonical runs, 64×64 honeycomb. Species on the same footing: only the exchange "
            "energies ε_ab = 2V_ab − V_aa − V_bb matter\n(ε_GE = 1, ε_PE = −V_PP, "
            "ε_GP = 1 − V_PP + 2V_GP). A pair is apart when its contact ratio ρ_ab < {apart};\n"
            "{criterion}. Ideal vectors: perfect arrangement, no interfaces.\n"
            "Examples: equilibrated, not borderline when possible, closest to the ideal vector; "
            "numbers are run means.\nSnapshots: final configuration in the true honeycomb "
            "geometry, one triangle per site (neighbours share an edge; periodic box 55 × 96 "
            "bond lengths).\nBelow each: energy per site during the run (dashed line: end of "
            "equilibration; shaded: measurement).\nWhere: ranges of ε/T over the runs that are "
            "not borderline.")
MINORITY_221 = {"E": (0.4, 0.4), "P": (0.4, 0.2), "G": (0.2, 0.4)}


def _slug(key):
    """File-name form of an outcome key (ASCII; ·, + and spaces become '-', ', ' '_')."""
    t = key.replace(", ", "_").replace("·", "-").replace("+", "-").replace(" ", "-")
    return "".join(ch for ch in t if ch.isalnum() or ch in "-_")


def gallery_rows(runs, outdir, tag, case_title):
    """Each gallery row as its own figure, outdir/<tag>_<nn>_<slug>.png (nn: the row's place
    in the case's gallery), for documents that show one outcome at a time. Returns
    {key: file name}."""
    ok = runs[runs.drift_z.abs() <= an.DRIFT_Z]
    outdir.mkdir(exist_ok=True)
    names = {}
    for i, key in enumerate(ordered_keys(ok)):
        names[key] = f"{tag}_{i + 1:02d}_{_slug(key)}.png"
        gallery(runs[runs.outcome == key], outdir / names[key], f"{case_title}: {key}", "",
                top=0.72)
    return names


def make_figures(runs, out):
    crit = CRITERION_TEXT[ORDER_CRITERION].format(sa=SELF_AVOID, alt=ALT)
    sub = SUBTITLE.format(apart=APART, criterion=crit)
    one = runs[runs.case == "1:1"]
    if len(one):
        two_species_figure(one, out / "two_species_eps_T.png")
        gallery(one, out / "gallery_1to1.png", "Outcomes: two species at 1:1 (edges G+P, G+E, P+E)", sub)
        gallery_rows(one, out / "rows", "1to1", "Two species at 1:1")
    three = runs[runs.case == "1:1:1"]
    if len(three):
        outcome_map(three, out / "map_1to1to1.png", "Where each outcome occurs: three species at 1:1:1")
        gallery(three, out / "gallery_1to1to1.png", "Outcomes: three species at 1:1:1 (roles a, b, c)", sub)
        gallery_rows(three, out / "rows", "1to1to1", "1:1:1")
    for m, (xg, xp) in MINORITY_221.items():
        s = runs[np.isclose(runs.x_G, xg) & np.isclose(runs.x_P, xp)]
        if len(s):
            outcome_map(s, out / f"map_2to2to1_minority_{m}.png",
                        f"Where each outcome occurs: 2:2:1 with {m} the minority (x = 0.2)")
    s = runs[runs.case == "2:2:1"]
    if len(s):
        gallery(s, out / "gallery_2to2to1.png",
                "Outcomes: three species at 2:2:1 (M: majority, x = 0.4; m: minority, x = 0.2)", sub)
        gallery_rows(s, out / "rows", "2to2to1", "2:2:1 (M: x = 0.4, m: x = 0.2)")
    md = ["# Outcome catalogue (generated by outcomes.py)", ""]
    for case in CASES:
        c = runs[runs.case == case]
        if len(c):
            md += [f"## {case}", "", catalogue_table(c, case), ""]
    (out / "catalogue.md").write_text("\n".join(md))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("overnight_dir")
    ap.add_argument("extra_dir")
    ap.add_argument("--refine-dir", default=None,
                    help="also the runs of refine_ranges.py; output then goes to REFINE_DIR/analysis/")
    ap.add_argument("--no-figures", action="store_true")
    args = ap.parse_args()
    out = Path(args.refine_dir or args.extra_dir) / "analysis"
    out.mkdir(parents=True, exist_ok=True)
    runs = describe_runs(load(args.overnight_dir, args.extra_dir, args.refine_dir))
    runs.to_csv(out / "outcomes.csv", index=False)
    ok = runs[runs.drift_z.abs() <= an.DRIFT_Z]
    for case, g in ok.groupby("case", sort=False):
        print(f"\n== {case}: {len(g)} equilibrated runs ({int(g.borderline.sum())} borderline)")
        print(g.groupby("outcome").borderline.agg(runs="size", borderline="sum")
              .sort_values("runs", ascending=False).to_string())
    if not args.no_figures:
        (out / "outcomes").mkdir(exist_ok=True)
        make_figures(runs, out / "outcomes")


if __name__ == "__main__":
    main()
