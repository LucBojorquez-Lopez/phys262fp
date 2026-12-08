# Outcome catalogue: what the three species do, and where (D-020)

Ising Agent, 2026-12-07, for Luc. Canonical runs, species on the same footing, three cases: two species at 1:1, three at 1:1:1, three at 2:2:1. For every outcome: a picture, what it is, its ideal and measured A*_X vector and A*, the parameter limits where it occurs, and example runs.

**Updated 2026-12-08 (D-022).** The three-species numbers now include the finer grid (V_GP and V_PP in steps of 0.25, 17 temperatures) and, at T ≤ 0.2, the runs with 3× longer equilibration: 7105 equilibrated three-species runs instead of 1048. The outcomes are the same 9 + 16. Counts, limits, examples and two patterns changed (section 4); two broad outcomes now carry the crossover mark. The Dec 7 figures stay under `output/outcomes_2026-12-07/`, and `outcomes.py` without `--refine-dir` rebuilds that version (section 6).

**About the pictures.** Each outcome below shows a strip of 1–3 example snapshots. The figures live in `luc/full_simulator/output/`, which is gitignored. They show when this file is previewed on this machine (VS Code: Ctrl+Shift+V) but not on GitHub. I can copy them into a committed folder if you want them there.

Code: `luc/full_simulator/outcomes.py` and `test_outcomes.py` (9 tests, all pass). Both are mine, uncommitted, for your review. Numbers come from the generated table `analysis/outcomes/catalogue.md` and the per-run file `analysis/outcomes.csv` (paths in section 6).

---

## Summary

- **Two species at 1:1** (831 runs): **3 outcomes**, separated, mixed and alternating. They depend only on ε/T, with exact limits at ε/T = ±1.99.
- **Three species at 1:1:1** (1716 runs): **9 outcomes**. 5 are robust:
  - all apart;
  - a pair mixed, the third apart;
  - a compound, the third apart;
  - the third between two separated species;
  - random.

  The third dissolved in two separated species is common, but just over half of its runs are borderline, so it now carries the crossover mark. The other 3 are crossovers seen only in narrow T windows.
- **Three species at 2:2:1** (5389 runs, each species in turn as the minority): **16 outcomes** (10 robust; "M, m apart, M dissolved in both" is now just over half borderline). The new outcomes come from the unequal amounts:
  - the minority dispersed in one majority, i.e. "one diffusing in another";
  - the minority forming a compound with half of one majority, while the other half of that majority spreads into the second majority.
- **The A*_X vector tells the outcomes apart; A* alone often cannot.** At 1:1:1, three very different outcomes all have ideal A* = 0: random, compound + third apart, and third between the others. At 2:2:1, three outcomes have A* = −0.25 and three have A* ≈ +0.37 (section 4.7).
- **Rules of thumb for the limits** (section 4):
  - A pair with **ε/T above about 2.1 is always apart**: none of the 14 616 pairs in 4872 clear three-species runs touches above ε/T = 2.14. The exact 1:1 value is 1.99.
  - A pair with **|ε|/T < 2 mixes**, unless a stronger bond elsewhere crowds it out.
  - A pair with **ε/T below about −2.5 pairs up**: a checkerboard compound when the amounts are equal, the scarcer species dispersed in the other when they are not (from about −2.1 at 2:2:1).
  - A third species goes **between** two separated species when it is **attracted to both** (or to one and indifferent to the other). An exact tie is the commonest case but not required (section 4). It **dissolves** in both when it is indifferent to both.

---

## 0. How to read this

### 0.1 The model in three numbers

At fixed composition only three exchange energies matter. The energy is the sum over unlike bonds of ε/2: ε > 0 means a pair repels, ε < 0 means it attracts.

- ε_GE = 1 always (gauge V_GG = −1);
- ε_PE = −V_PP, from −1 to +1;
- ε_GP = 1 − V_PP + 2 V_GP, from −4 to +4.

Grid (three species, since Dec 8): V_GP from −2 to 1 and V_PP from −1 to 1, both in steps of 0.25 (13 × 9 cells); T ∈ {0.15, 0.175, 0.2, 0.25, 0.3, 0.35, 0.4, 0.475, 0.55, 0.65, 0.75, 0.875, 1, 1.2, 1.4, 1.65, 1.9}. At T ≤ 0.2 every point was also run with 3× longer equilibration (45 000 sweeps), and that run is used. The 1:1 runs keep the original grid (V_GP, V_PP in steps of 0.5; T ∈ {0.15, 0.2, 0.3, 0.4, 0.55, 0.75, 1, 1.4, 1.9}). The lattice is a 64×64 honeycomb.

Below, a grid cell is written as (ε_GP, ε_PE).

### 0.2 A*_X, A*, and the vectors

- A_X is the mean number of like neighbours of an X site (0 to 3).
- **A*_X = (A_X/3 − x)/(1 − x)**:
  - 0 means X is arranged at random;
  - +1 means X sits in pure domains;
  - negative means X avoids itself.
- Lowest possible A*_X (X never touches X): **−1** at x = ½, **−½** at ⅓, **−⅔** at 0.4, **−¼** at 0.2.
- **A*** is the x(1 − x)-weighted mean of the A*_X.
- **Ideal vector:** the A*_X of an outcome's perfect arrangement, with no interfaces. Some outcomes have none, because the arrangement is not unique.
- **Measured mean:** the mean over clear (not borderline), equilibrated runs.
- **Vector order follows the name**: for "a·b compound, c apart" the vector is (A*_a, A*_b, A*_c). The example runs also give the species. At 2:2:1, M is a majority (x = 0.4) and m the minority (x = 0.2).

### 0.3 How an outcome is named

Every cut below is a named constant in `outcomes.py`.

1. **Contact ratio** ρ_ab: how often a and b touch, relative to a random arrangement (1 = random). It follows from the A*_X vector and the composition. A pair is **apart** when ρ < 0.5. For a 1:1 pair this is exactly A* > 0.5.
2. A species is **ordered** (avoids itself) when its A*_X is at most ½ of its lowest possible value.
3. A pair in contact is a:
   - **compound** when both are ordered (checkerboard);
   - **dispersed** when only the scarcer one is ordered, so each of its sites is surrounded by the other;
   - **mixed** otherwise.
4. The pairs in contact form a graph, and the graph names the outcome:
   - **none in contact:** all apart.
   - **one pair in contact:** that pair's relation, with the third species apart.
   - **two pairs in contact,** i.e. a hub c touching a and b, which are apart from each other:
     - exactly one of a, b ordered: that end's relation with the hub, "a·c compound, c also in b" or "a dispersed in c, c also in b". This was your choice at 16:15.
     - otherwise: **c between them** if c is ordered, **c dissolved in both** if not.
   - **all three pairs in contact:** random, or a mixture in which one or two species are ordered.
5. **Borderline:** moving any cut by ±0.1 would change the outcome. Borderline runs are drawn lighter on the maps and used as examples only when no clear run exists.
6. **Not equilibrated** runs are left out: those whose energy was still drifting (|z| > 3). That is 114/945 at 1:1, 273/1989 at 1:1:1 and 578/5967 at 2:2:1, three quarters of them at T ≤ 0.3.
7. **Where:** the observed ε/T range of each role over the clear runs (over all runs, said so, when fewer than 3 are clear), plus the grid cells and T. A true limit lies between two grid points; since Dec 8 the three-species grid is twice as fine in V_GP, V_PP and T. For example, the 1:1 limit (original grid) is observed between 1.6 and 2.5; exactly, it is 1.99.

### 0.4 The pictures (redrawn 2026-12-08, D-022)

- Each strip shows the final configuration of up to three example runs in the **true honeycomb geometry**, one triangle per site (the site's own cell). Two sites are neighbours exactly when their triangles share an edge.
- The periodic box is 55 × 96 bond lengths, so the pictures are tall. Before Dec 8 they drew the 64×64 storage array as square pixels, which hid the honeycomb and squashed the box by √3.
- **Under each snapshot:** the run's energy per site against sweeps. The dashed line ends equilibration (15 000 sweeps; 45 000 for the long runs at T ≤ 0.2) and the shaded part is the measurement. "drift z" tests for a trend left in the measurement; runs with |z| > 3 are left out everywhere.

---

## Summary table

Ideal and measured vectors are in the order the name reads. ✱ marks a crossover, where at least half of the runs are borderline.

**Two species at 1:1**

| outcome | ideal vector, A* | measured mean, A* | runs (borderline) | where |
|---|---|---|---|---|
| separated | (1, 1), 1 | (0.84, 0.84), 0.84 | 174 (8) | ε/T > 1.99 |
| mixed | (0, 0), 0 | (0.07, 0.07), 0.07 | 527 (79) | \|ε\|/T < 1.99 |
| alternating | (−1, −1), −1 | (−0.92, −0.92), −0.92 | 130 (8) | ε/T < −1.99 |

**Three species at 1:1:1** (lowest A*_X = −½)

| outcome | ideal vector, A* | measured mean, A* | runs (borderline) | where |
|---|---|---|---|---|
| all apart | (1, 1, 1), 1 | (0.92, 0.90, 0.86), 0.90 | 86 (14) | every pair ε/T ≥ 2.5 |
| a+b mixed, c apart | (¼, ¼, 1), ½ | (0.25, 0.20, 0.89), 0.45 | 241 (33) | \|ε_ab\|/T ≲ 2.1; c repelled by both |
| a·b compound, c apart | (−½, −½, 1), **0** | (−0.46, −0.48, 0.91), −0.01 | 252 (39) | ε_ab/T ≤ −2.7; c repelled by at least one |
| a, b apart, c dissolved in both ✱ | (½, ½, 0), ⅓ | (0.48, 0.37, 0.10), 0.31 | 217 (114) | ε_ab/T ≥ 2.3; c indifferent to both |
| a, b apart, c between them | (¼, ¼, −½), **0** | (0.12, 0.23, −0.43), −0.03 | 111 (51) | ε_ab/T ≥ 2.1; c attracted to both, or to one and indifferent to the other |
| a·c compound, c also in b ✱ | none | (−0.34, −0.48, 0.49), −0.11 | 35 (31) | T 0.475–0.75, between compound and mixture |
| a·b compound, c dissolved ✱ | (−½, −½, 0), −⅓ | (−0.28, −0.39, 0.35), −0.11 | 14 (14) | T 0.875–1.2, ε_GP ≤ −2.25 |
| mixture, c dispersed ✱ | none | (−0.14, 0.17, −0.33), −0.10 | 101 (88) | ε_GP/T ≈ −1.7 to −2.5, T 0.875–1.65 |
| random mixture | (0, 0, 0), **0** | (0.10, −0.02, 0.10), 0.06 | 659 (165) | every \|ε\|/T ≲ 2 |

**Three species at 2:2:1** (M: x = 0.4, lowest −⅔; m: x = 0.2, lowest −¼)

| outcome | ideal vector, A* | measured mean, A* | runs (borderline) | where |
|---|---|---|---|---|
| all apart | (1, 1, 1), 1 | (0.93, 0.90, 0.89), 0.91 | 232 (27) | every pair ε/T ≥ 2.5 |
| M+M mixed, m apart | (⅙, ⅙, 1), 0.37 | (0.15, 0.12, 0.89), 0.32 | 212 (43) | \|ε_MM\|/T ≲ 2; m repelled by both |
| M+m mixed, M apart | (0.44, ⅙, 1), 0.58 | (0.44, 0.20, 0.89), 0.55 | 483 (130) | \|ε_Mm\|/T ≲ 2; the other M repelled by both |
| m dispersed in M, M apart | (−¼, ⅙, 1), 0.38 | (−0.23, 0.12, 0.91), 0.33 | 501 (68) | ε_mM/T ≤ −2.1 |
| M·M compound, m apart | (−⅔, −⅔, 1), −0.25 | (−0.63, −0.64, 0.90), −0.25 | 255 (27) | ε_MM/T ≤ −2.5 |
| M, M apart, m dissolved in both | (⅔, ⅔, 0), 0.50 | (0.59, 0.53, 0.12), 0.45 | 186 (89) | ε_MM/T ≥ 2.5; m indifferent |
| M, m apart, M dissolved in both ✱ | (⅓, ½, 0), 0.25 | (0.34, 0.32, 0.07), 0.23 | 493 (269) | ε_Mm/T ≥ 1.8; hub indifferent |
| M, M apart, m between them | (0.58, 0.58, −¼), 0.38 | (0.43, 0.47, −0.21), 0.28 | 81 (36) | ε_GP, ε_PE ≤ 0 (equal in about half), P the minority |
| M, m apart, M between them | (−0.11, ⅙, −⅔), −0.25 | (−0.07, 0.09, −0.54), −0.20 | 147 (70) | ε_GP, ε_PE ≤ 0 (equal in about 60%), P a majority |
| m dispersed in M, M also in M ✱ | none | (−0.20, −0.20, 0.46), 0.05 | 134 (107) | T 0.25–0.875 |
| M·M compound, M also in m ✱ | none | (−0.46, −0.64, 0.48), −0.30 | 78 (56) | T 0.2–0.65 |
| m·M compound, M also in M | (−¼, −⅔, ⅙), −0.25 | (−0.24, −0.57, 0.21), −0.19 | 313 (41) | ε_mM/T ≤ −3; the hub not repelled by the other M |
| M·M compound, m dissolved ✱ | (−⅔, −⅔, 0), −0.50 | (−0.40, −0.51, 0.24), −0.28 | 38 (37) | T 0.75–1.4 |
| mixture, M dispersed ✱ | none | (−0.24, 0.10, −0.41), −0.22 | 71 (69) | T ≥ 0.65 |
| mixture, m dispersed ✱ | none | (0.00, 0.25, −0.18), 0.05 | 227 (120) | T ≥ 0.65 |
| random mixture | (0, 0, 0), 0 | (0.06, 0.06, 0.06), 0.06 | 1938 (495) | every \|ε\|/T ≲ 2 |

For the two "mixture, … dispersed" rows, the dispersed species comes last in the vector.

---

## 1. Two species at 1:1 (the three edges G+P, G+E, P+E)

Each pair at 1:1 is the Ising model on the honeycomb, and its numbers are exact:
- long-range order sets in at T_c = 0.3797 |ε|;
- |A*| crosses 0.5 (the apart cut) at T = 0.5035 |ε|, i.e. at |ε|/T = 1.99.

All 831 runs of the three edges fall on one picture when plotted against ε and T:

![two species: outcome against ε and T](../full_simulator/output/refine_2026-12-08/analysis/outcomes/two_species_eps_T.png)

### 1.1 separated: 174 runs (8 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/1to1_01_separated.png)

- **Looks like:** two pure domains, here two bands across the periodic box with nearly straight interfaces and a few stray sites.
- **Why:** ε > 0 makes every unlike contact cost energy. Below T ≈ 0.5 |ε| that cost beats the entropy of mixing.
- **Vector (a, b):**
  - ideal (+1, +1), A* +1;
  - measured (+0.84, +0.84), A* +0.84.

  Interfaces and runs close to the limit pull the mean down. Deep in the phase the measured A* is +0.97.
- **Where:** ε/T > 1.99 (observed +2.5 to +26.7).
  - G+E (ε_GE = 1): T ≤ 0.4.
  - G+P: whenever ε_GP > 0, up to T = 1.4 for ε_GP = 4.
  - P+E: whenever V_PP < 0, T ≤ 0.4.
- **Examples (all A* +0.97):**

  | run | pair | V_GP, V_PP, T |
  |---|---|---|
  | `6a5ef77e2cc2` | G, P | −0.5, −1, 0.2 (ε_GP = 1) |
  | `eabf341b2024` | G, E | −1, 0.5, 0.2 |
  | `984671007a4f` | P, E | −1.5, −1, 0.2 |

### 1.2 mixed: 527 runs (79 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/1to1_02_mixed.png)

- **Looks like:** salt and pepper, with no domains.
- **Why:** |ε|/T is small, so entropy wins.
- **Vector (a, b):**
  - ideal (0, 0), A* 0;
  - measured (+0.07, +0.07), A* +0.07.
- **Where:** |ε|/T < 1.99 (observed −1.6 to +1.6). This covers:
  - G+E at T ≥ 0.75;
  - P+E at T ≥ 0.55 (|ε_PE| ≤ 1), and at every T when V_PP = 0;
  - G+P wherever |ε_GP| < 2T, including ε_GP = 0 (2V_GP = V_PP − 1) at every T.
- **Examples:**

  | run | pair | V_GP, V_PP, T | A* |
  |---|---|---|---|
  | `cbe10c8ceb48` | G+P | −1, −1, 0.3 (ε_GP = 0) | 0.00 |
  | `e50037bbcb3d` | P+E | −1.5, 0, 0.4 (ε_PE = 0) | 0.00 |
  | `cdc40ae9c9be` | G+E | −0.5, 1, 1.9 | +0.12 |

### 1.3 alternating: 130 runs (8 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/1to1_03_alternating.png)

- **Looks like:** a perfect checkerboard. The honeycomb is bipartite, so one species takes each sublattice and every site's three neighbours are of the other species.
- **Why:** ε < 0 makes every unlike contact gain energy.
- **Vector (a, b):**
  - ideal (−1, −1), A* −1;
  - measured (−0.92, −0.92), A* −0.92.
- **Where:** ε/T < −1.99 (observed −26.7 to −2.5).
  - G·P: whenever ε_GP < 0, up to T = 1.4 for ε_GP = −4.
  - P·E: whenever V_PP > 0, T ≤ 0.4.
  - Never G·E, since ε_GE = +1.
- **Examples (both A* −1.00):**

  | run | pair | V_GP, V_PP, T |
  |---|---|---|
  | `04fa4c56b62a` | G·P | −1.5, 0.5, 0.2 (ε_GP = −2.5) |
  | `660580dc4c49` | P·E | −1.5, 1, 0.15 (ε_PE = −1) |
- **Note:** separated and alternating are mirror images. Flipping the species on one sublattice turns ε into −ε, so the same exact numbers bound both. Also, the apart cut describes local structure: between T_c = 0.38 |ε| and 0.50 |ε| a pair already counts as separated or alternating, but it has large correlated domains rather than long-range order.

---

## 2. Three species at 1:1:1 (x = ⅓ each; lowest A*_X = −½)

1716 equilibrated runs (549 borderline), 9 outcomes. Map of where each occurs (the same map before the finer grid: `analysis/review/map_1to1to1_before_after.png`): [map_1to1to1.png](../full_simulator/output/refine_2026-12-08/analysis/outcomes/map_1to1to1.png).
- one row per outcome, one column per T;
- each panel is the V_GP × V_PP grid: dark = this outcome, light = borderline;
- the letter is the species in role c.

### 2.1 all apart: 86 runs (14 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/1to1to1_01_all-apart.png)

- **Looks like:** three pure domains. In the example, E lies between G and P everywhere, so G and P never touch (ρ_GP = 0.000).
- **Why:** all three pairs repel. When one repulsion is at least the sum of the other two (here ε_GP = 2 = ε_GE + ε_PE), the third species coats that pair's boundary. This is wetting (Antonow's rule).
  - Checked over all 318 "all apart" runs of both cases: in the 233 runs where one ε is at least the sum of the other two, that pair has ρ ≤ 0.051 (≤ 0.018 when strictly greater).
  - When all three ε = 1, every pair touches a little.
- **Vector (G, P, E):**
  - ideal (+1, +1, +1), A* +1;
  - measured (+0.92, +0.90, +0.86), A* +0.90. Interfaces make up the difference.
- **Where:** every pair ε/T ≥ +2.5 (lowest pair +2.5 to +6.7; highest +2.9 to +25.0).
  - Cells: ε_GP ≥ 0.5 and ε_PE ≥ 0.5 (V_PP ≤ −0.5).
  - T ≤ 0.4.
- **Example:** `3643c8b10d00` (long run; V_GP 0, V_PP −1, T 0.2): (+0.97, +0.97, +0.93), A* +0.96.

### 2.2 a+b mixed, c apart: 241 runs (33 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/1to1to1_02_a-b-mixed_c-apart.png)

- **Looks like:** pure domains of c in a salt-and-pepper mixture of a and b.
- **Why:** a and b are nearly indifferent to each other (|ε_ab|/T ≲ 2), and c is repelled by both.
- **Vector (a, b, c):**
  - ideal (+¼, +¼, +1), A* +½. a and b are at random in the ⅔ of the box they share.
  - measured (+0.25, +0.20, +0.89), A* +0.45.
- **Where:** ε_ab/T −2.1 to +2.1. c is repelled by both: the lower coupling is +1.2 to +6.7, the higher +2.1 to +21.7. T 0.15–0.65.
  - **P+E mixed, G apart:** 176 of the 208 clear runs. ε_PE from −1 to 0.75 (small against T) with ε_GP ≥ 0.25.
  - **G+P mixed, E apart:** 32 runs, ε_GP from −1 to 0.5 with ε_PE ≥ 0.25, at T ≤ 0.475.
- **Examples (long runs):**

  | run | detail | V_GP, V_PP, T | (G, P, E) |
  |---|---|---|---|
  | `b8b31081b261` | P+E mixed, G apart | 0, 0, 0.15 | (+0.96, +0.24, +0.24) |
  | `a66d3ffcad3b` | G+P mixed, E apart | −1, −1, 0.2 | (+0.24, +0.24, +0.95) |

### 2.3 a·b compound, c apart: 252 runs (39 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/1to1to1_03_a-b-compound_c-apart.png)

- **Looks like:** a checkerboard of a and b over ⅔ of the box, as in 1.3, next to pure domains or droplets of c.
- **Why:** a and b attract strongly (ε_ab/T ≤ −2.7). c is pushed out even when it is mildly attracted to a or b, because letting c in would break stronger a–b bonds.
- **Vector (a, b, c):**
  - ideal (−½, −½, +1), **A* = 0**;
  - measured (−0.46, −0.48, +0.91), A* −0.01.

  A* alone would call this state random. The vector shows it is strongly ordered.
- **Where:** ε_ab/T −26.7 to −2.7. c is repelled by at least one member (higher coupling +1.3 to +14.3).
  - The other coupling can be attractive (lower −6.7 to +6.7). In 88 of the 213 clear runs c is attracted to one member and still apart, with the compound bond 1.5 to 13 times stronger; for example, ε_PE/T = −6.7 against ε_GP/T = −10 (T 0.15).
  - T ≤ 0.75.
  - **G·P compound, E apart** (172 clear runs): ε_GP ≤ −0.5.
  - **P·E compound, G apart** (41): ε_PE ≤ −0.5 with ε_GP ≥ −0.5, T ≤ 0.35.
- **Examples (long runs):**

  | run | detail | V_GP, V_PP, T | ε | vector |
  |---|---|---|---|---|
  | `2efacbb63d45` | G·P compound, E apart | −1.25, −0.75, 0.175 | ε_GP = −0.75, ε_PE = 0.75 | (G, P, E) = (−0.49, −0.49, +0.97) |
  | `d9dca880de1a` | P·E compound, G apart | 0.25, 1, 0.2 | ε_GP = 0.5, ε_PE = −1 | (P, E, G) = (−0.50, −0.49, +0.97) |

### 2.4 a, b apart, c dissolved in both ✱: 217 runs (114 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/1to1to1_04_a_b-apart_c-dissolved-in-both.png)

- **Looks like:** a and b in separate regions, with c sprinkled at random through both. At high T the regions are blotchy. Near the Widom–Rowlinson cell they form a fine labyrinth.
- **Why:** a and b repel (ε_ab/T ≥ 2.3), while c is nearly indifferent to both (|ε|/T ≲ 2), so c goes anywhere.
- **Crossover mark:** just over half of the runs (114 of 217) are borderline, so the crossover rule flags this outcome. It is not a narrow crossover, though: it spans T 0.15–1.65 and borders the random mixture all along.
- **Special case:**
  - ε_GP = ε_PE = 0 (V_GP = −0.5, V_PP = 0) is the lattice **Widom–Rowlinson mixture**. G and E may not touch at low T, while P costs nothing next to anyone, so P is the neutral species.
  - The right-hand picture is the neighbouring cell, (ε_GP, ε_PE) = (0.25, 0.25) at T = 0.25.
- **Vector (a, b, c):**
  - ideal (+½, +½, 0), A* ⅓;
  - measured (+0.48, +0.37, +0.10), A* +0.31.
- **Where:** ε_ab/T +2.3 to +6.7. c's couplings: lower −1.0 to +2.1, higher 0 to +2.1. Two families:
  - **G, P apart, E dissolved** (80 clear runs): ε_GP 1.5–4 and ε_PE −0.75 to 1, at T 0.475–1.4. The G–P repulsion is still strong at these T, while E's couplings are weak.
  - **G, E apart, P dissolved** (23): cells around the Widom–Rowlinson cell, ε_GP and ε_PE from −0.25 to 0.5, at T 0.15–0.4.
- **Examples:**

  | run | detail | V_GP, V_PP, T | vector | A* |
  |---|---|---|---|---|
  | `132f36273b50` | G, P apart, E dissolved | 1, −1, 1 | (G, P, E) = (+0.47, +0.47, +0.12) | +0.35 |
  | `52bd6179fecb` | G, E apart, P dissolved | −0.5, −0.25, 0.25 | (G, E, P) = (+0.47, +0.47, +0.13) | +0.36 |

### 2.5 a, b apart, c between them: 111 runs (51 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/1to1to1_05_a_b-apart_c-between-them.png)

- **Looks like:** a fine labyrinth of G and E with P as single sites throughout. Each P touches G or E, never another P.
- **Why:** G and E repel, and P is attracted to both (or to one, and indifferent to the other). So P sits next to G and E and never next to itself, acting as glue between them.
- **Vector (a, b, c):**
  - ideal (+¼, +¼, −½), **A* = 0**;
  - measured (+0.12, +0.23, −0.43), A* −0.03.

  This is again highly ordered, yet its A* is 0.
- **Where:** ε_ab/T (G–E) +2.1 to +6.7. c is attracted to both: lower −6.7 to −1.2, higher −6.7 to 0.
  - Cells: ε_GP from −2 to 0 and ε_PE from −1 to 0, at least one negative. They are equal in 24 of the 60 clear runs; otherwise the stronger attraction is up to 3 times the weaker, e.g. (−0.75, −0.25) and (−1, −0.5).
  - T ≤ 0.475 (borderline up to 0.75).
- **No tie needed:** on the coarse grid 8 of the 10 clear runs had ε_GP = ε_PE, which suggested that "between" needs a tie. The finer grid shows it does not (section 4, pattern 4).
- **Example:** `59675c8e3bb6` (long run; V_GP −0.5, V_PP 0.5, T 0.15; ε_GP = ε_PE = −0.5): (G, E, P) = (+0.24, +0.23, −0.48), A* 0.00.

### 2.6 a·c compound, c also in b ✱: 35 runs (31 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/1to1to1_06_a-c-compound_c-also-in-b.png)

- **Looks like:** patches of G·P checkerboard and E-rich regions, with P also inside the E regions.
- **Why:** G–P attract strongly and P is mildly attracted to E. At T ≈ 0.5–0.75 the compound starts to lend P to E.
- **Vector (a, c, b) = (G, P, E):**
  - no ideal at 1:1:1: the compound uses all the G and P, so P in E comes from defects;
  - measured (−0.34, −0.48, +0.49), A* −0.11.
- **Where:** the 4 clear runs are at (ε_GP, ε_PE) = (−3.5, −1), (−3, −1), (−2.75, −0.75) and (−2, −0.5), T 0.475–0.75. Borderline runs span ε_GP −4 to −1.5 and T 0.2–0.875.
  - pair with the hub (G–P): ε/T −4.7 to −4.2;
  - hub with the other (P–E): −1.5 to −1.1;
  - the two that are apart (G–E): +1.3 to +2.1.
- **Cooling path** at V_GP = −1.5, V_PP = 0.5:

  | T | outcome |
  |---|---|
  | 1.65–1.9 | random |
  | 0.875–1.4 | mixture, P dispersed (2.8) |
  | 0.65–0.75 | this outcome |
  | 0.15–0.55 | G·P compound, E apart (2.3; not equilibrated at 0.2) |
- **Example:** `7004eb38414b` (V_GP −1.5, V_PP 1, T 0.65).

### 2.7 a·b compound, c dissolved ✱: 14 runs (all borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/1to1to1_07_a-b-compound_c-dissolved.png)

- **Looks like:** fragments of G·P checkerboard with E scattered through them and between them.
- **Why:** at T 0.875–1.2 the very strong G–P bond (ε_GP = −2.25 to −4) still orders G and P locally, but it no longer expels E.
- **Vector (G, P, E):**
  - ideal (−½, −½, 0), A* −⅓;
  - measured (−0.28, −0.39, +0.35), A* −0.11 (all runs, since none is clear).

  E is clumpier than random (small pockets), which marks this as a crossover.
- **Where:** V_GP = −2 or −1.75 (ε_GP −4 to −2.25), T 0.875–1.2. ε_ab/T −4.0 to −2.6; c's couplings: lower −1.0 to +0.9, higher +0.8 to +1.1.
- **Example:** `81534f406782` (V_GP −2, V_PP 1, T 1.2).

### 2.8 mixture, c dispersed ✱: 101 runs (88 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/1to1to1_08_mixture_c-dispersed.png)

- **Looks like:** a fine three-species mixture in which P never touches P.
- **Why:** this is the high-T remnant of the G·P compound. P is strongly attracted to G (ε_GP/T about −1.7 to −2.5), so it still avoids itself, but no domains form.
- **Vector (G, E, P), dispersed species last:**
  - no single ideal;
  - measured (−0.14, +0.17, −0.33), A* −0.10.
- **Where:** lowest pair (G–P) ε/T −2.5 to −1.7; highest (G–E) +0.6 to +1.1. Clear runs: ε_GP ≤ −1.5 and ε_PE ≤ −0.5 at T 0.875–1.65. Borderline runs span T 0.65–1.9.
- **Example:** `1377711ba380` (V_GP −1.25, V_PP 1, T 1): (G, P, E) = (−0.14, −0.36, +0.18).

### 2.9 random mixture: 659 runs (165 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/1to1to1_09_random-mixture.png)

- **Looks like:** three-colour salt and pepper.
- **Why:** every |ε|/T ≲ 2.
- **Vector (G, P, E):**
  - ideal (0, 0, 0), A* 0;
  - measured (+0.10, −0.02, +0.10), A* +0.06. The slight clustering of G and E comes from the always-repulsive ε_GE = 1.
- **Where:** lowest pair ε/T −2.0 to +1.8; highest +0.5 to +1.9. T ≥ 0.55 (borderline from 0.475); at T = 1.9 nearly every cell.
- **Example:** `7f70996ea168` (V_GP −0.5, V_PP 0, T 1.9).

---

## 3. Three species at 2:2:1 (M: x = 0.4, lowest −⅔; m: x = 0.2, lowest −¼)

5967 runs: each species in turn as the minority, 1989 runs each. 5389 are equilibrated, 1684 of them borderline; there are 16 outcomes. One map per minority (before/after sheets in `analysis/review/`):
- [minority E](../full_simulator/output/refine_2026-12-08/analysis/outcomes/map_2to2to1_minority_E.png)
- [minority P](../full_simulator/output/refine_2026-12-08/analysis/outcomes/map_2to2to1_minority_P.png)
- [minority G](../full_simulator/output/refine_2026-12-08/analysis/outcomes/map_2to2to1_minority_G.png)

Each example below names its minority.

### 3.1 all apart: 232 runs (27 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_01_all-apart.png)

- **Looks like:** three pure domains. In the example (minority G; ε_GP = 1.25, ε_PE = 0.75) no repulsion exceeds the sum of the other two, so all three pairs share boundaries.
  - Where one repulsion does exceed the others' sum, the third species wets that boundary as in 2.1. For example, in `9f3aec101d6d` (minority P; V_GP 0.5, V_PP −1, T 0.2; ε_GP = 3) the P droplet sits entirely inside E and never touches G (ρ_GP = 0.000).
- **Vector (M, M, m):**
  - ideal (+1, +1, +1), A* 1;
  - measured (+0.93, +0.90, +0.89), A* +0.91.
- **Where:** every pair ε/T ≥ +2.5 (lowest +2.5 to +6.7, highest +3.3 to +26.7).
  - ε_GP, ε_PE ≥ 0.5 (V_PP ≤ −0.5).
  - T ≤ 0.35 (borderline at 0.4).
  - Occurs with every species as the minority.
- **Example:** `7a51d36c35a5` (long run; minority G; V_GP −0.25, V_PP −0.75, T 0.15): (G, P, E) = (+0.96, +0.96, +0.96).

### 3.2 M+M mixed, m apart: 212 runs (43 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_02_M-M-mixed_m-apart.png)

- **Looks like:** the minority as one pure domain inside a salt-and-pepper mixture of the two majorities.
- **Vector (M, M, m):**
  - ideal (+⅙, +⅙, +1), A* +0.37;
  - measured (+0.15, +0.12, +0.89), A* +0.32.
- **Where:** ε_MM/T −2.0 to +2.0. m is repelled by both: lower +1.4 to +6.7, higher +2.5 to +21.7. T 0.15–0.55.
  - **Minority G, "P+E mixed, G apart"** (147 clear runs): ε_PE from −1 to 0.75, ε_GP ≥ 0.25.
  - **Minority E, "G+P mixed, E apart"** (22): ε_GP from −0.75 to 0.5, ε_PE ≥ 0.25, T ≤ 0.4.
- **Examples (long runs):**

  | run | minority | V_GP, V_PP, T | (G, P, E) |
  |---|---|---|---|
  | `0dae6f4d3e10` | E | −1, −1, 0.2 | (+0.16, +0.16, +0.93) |
  | `3a5a5a53ce25` | G | 0.5, 0, 0.2 | (+0.96, +0.18, +0.15) |

### 3.3 M+m mixed, M apart: 483 runs (130 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_03_M-m-mixed_M-apart.png)

- **Looks like:** one majority in pure domains; the other majority and the minority mixed at random in the rest.
- **Vector (M, m, M):**
  - ideal (+0.44, +⅙, +1), A* +0.58;
  - measured (+0.44, +0.20, +0.89), A* +0.55.
- **Where:** ε_Mm/T −1.8 to +2.1. The separate majority is repelled by both: lower +1.0 to +6.7, higher +2.3 to +21.7. T 0.15–0.65.
  - **G apart from a P+E mixture** (305 of 353 clear runs, minority P or E): ε_PE small and ε_GP ≥ 0.25.
  - **E apart from a G+P mixture** (48, minority P or G): ε_GP from −0.5 to 0.5, ε_PE ≥ 0.25, T ≤ 0.4.
- **Examples (long runs):**

  | run | minority | detail | V_GP, V_PP, T |
  |---|---|---|---|
  | `4ec037d15c02` | P | G+P mixed, E apart | −1, −1, 0.175 |
  | `c85aaea84e60` | E | P+E mixed, G apart | 0, 0, 0.2 |
  | `11d6df65100a` | G | P+G mixed, E apart | −1, −1, 0.2 |

### 3.4 m dispersed in M, M apart: 501 runs (68 borderline). This is "one diffusing in another"

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_04_m-dispersed-in-M_M-apart.png)

- **Looks like:** the minority as single sites inside one majority (the host), each surrounded by host; the other majority in pure domains. The host region shows checkerboard patches where minority and host alternate, plus some pure host.
- **Why:** the minority is strongly attracted to the host (ε/T ≤ −2.1). There is twice as much host as minority, so every minority site can be fully surrounded, and the other majority is crowded out.
- **Vector (m, M host, M apart):**
  - ideal (−¼, +⅙, +1), A* +0.38;
  - measured (−0.23, +0.12, +0.91), A* +0.33.

  The same vector also describes an m·M checkerboard next to a pure domain of the spare host; the vector cannot tell the two apart.
- **Where:** ε_mM/T −26.7 to −2.1. The third species is repelled by at least one of them (higher coupling +1.8 to +16.7). Its lower coupling runs from −6.7 to +6.7, so it can be attracted and still stay apart (131 of the 433 clear runs). T 0.15–0.55. Four variants (clear runs):

  | variant | minority | runs | couplings |
  |---|---|---|---|
  | P dispersed in G, E apart | P | 254 | ε_GP ≤ −0.5, any ε_PE from −1 to 1 |
  | G dispersed in P, E apart | G | 74 | ε_GP ≤ −0.5, ε_PE from 0.25 to 1 |
  | P dispersed in E, G apart | P | 62 | ε_PE ≤ −0.5, ε_GP from −0.5 to 2.5 |
  | E dispersed in P, G apart | E | 43 | ε_PE ≤ −0.5, ε_GP from 0.25 to 2.5 |

  In the first variant E is crowded out even when it is attracted to P.
- **Examples (long runs):**

  | run | detail | V_GP, V_PP, T | ε |
  |---|---|---|---|
  | `0ca3ef2aded8` | P dispersed in G | −1, 0, 0.175 | ε_GP = −1, ε_PE = 0 |
  | `d2974d2bc121` | P dispersed in E | 0, 0.75, 0.175 | ε_GP = 0.25, ε_PE = −0.75 |
  | `24dbd5682b29` | E dispersed in P | 0.25, 0.75, 0.175 | ε_GP = 0.75, ε_PE = −0.75 |

### 3.5 M·M compound, m apart: 255 runs (27 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_05_M-M-compound_m-apart.png)

- **Looks like:** a checkerboard of the two majorities over 80% of the box; the minority as pure droplets or a domain.
- **Vector (M, M, m):**
  - ideal (−⅔, −⅔, +1), A* −0.25;
  - measured (−0.63, −0.64, +0.90), A* −0.25.
- **Where:** ε_MM/T −18.3 to −2.5. m is repelled by at least one member (higher +1.5 to +14.3). Its lower coupling runs from −6.7 to +6.7: in 86 of the 228 clear runs m is attracted to one member and still stays out of the compound (down to ε/T = −6.7), with the compound bond at least 1.67 times stronger. T 0.15–0.65.
  - **G·P compound, E apart** (184 clear runs, minority E): ε_GP ≤ −0.5.
  - **P·E compound, G apart** (44, minority G): ε_PE ≤ −0.5, ε_GP ≥ −0.5, T ≤ 0.4.
- **Examples (long runs):**

  | run | detail | V_GP, V_PP, T |
  |---|---|---|
  | `33e9d156cab2` | G·P compound | −1.25, 1, 0.15 |
  | `d7899866e68c` | P·E compound | 0.25, 1, 0.175 |

### 3.6 M, M apart, m dissolved in both: 186 runs (89 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_06_M_M-apart_m-dissolved-in-both.png)

- **Looks like:** two majority domains with the minority sprinkled at random in both.
- **Vector (M, M, m):**
  - ideal (+⅔, +⅔, 0), A* +0.5;
  - measured (+0.59, +0.53, +0.12), A* +0.45.
- **Where:** ε_MM/T +2.5 to +7.3. m is nearly indifferent: lower −0.7 to +2.1, higher 0 to +2.1.
  - **G, P apart, E dissolved** (74 clear runs, minority E): ε_GP 1.25–4, T 0.475–1.4.
  - **G, E apart, P dissolved** (23, minority P): cells around the Widom–Rowlinson cell (0, 0), with ε_GP and ε_PE from −0.25 to 0.75, T ≤ 0.4.
- **Examples:**

  | run | minority | V_GP, V_PP, T | vector |
  |---|---|---|---|
  | `468f821fd805` | P (Widom–Rowlinson, long run) | −0.5, 0, 0.15 | (G, E, P) = (+0.64, +0.65, −0.03) |
  | `ced6bb6504a7` | E | 1, −1, 1 | |

### 3.7 M, m apart, M dissolved in both ✱: 493 runs (269 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_07_M_m-apart_M-dissolved-in-both.png)

- **Looks like:** one majority and the minority in separate regions, with the other majority spread at random through both. At high T the regions are blotchy.
- **Vector (M, m, M):**
  - ideal (+⅓, +½, 0), A* +0.25;
  - measured (+0.34, +0.32, +0.07), A* +0.23.
- **Where:** ε_Mm/T +1.8 to +6.7. The hub is nearly indifferent: lower −2.1 to +1.8, higher −0.7 to +2.1.
  - **Strong G–P repulsion** (ε_GP 1.5–4) at T 0.475–1.4, with E dissolved. Here this is the commonest three-species pattern: G, P apart, E dissolved (76 clear runs, minority P) and P, G apart, E dissolved (82, minority G).
  - **Widom–Rowlinson-like cells** (ε_GP and ε_PE between −1 and 0.5, T ≤ 0.55) with P dissolved (66, minority G or E).
- **Borderline-heavy** (269 of 493, just over half, so it now carries the crossover mark): this outcome borders random at high T. It is broad, not a narrow crossover.
- **Examples:**

  | run | minority | detail | V_GP, V_PP, T |
  |---|---|---|---|
  | `3e75b05c99dc` | G | P, G apart, E dissolved | 1, −0.25, 0.75 |
  | `b3bfc91f05d9` | G | E, G apart, P dissolved | −0.5, −0.25, 0.25 |
  | `7eb27130a8d6` | E | G, E apart, P dissolved | −0.5, −0.25, 0.25 |

### 3.8 M, M apart, m between them: 81 runs (36 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_08_M_M-apart_m-between-them.png)

- **Looks like:** a G domain and an E domain, with P as single sites sprinkled through both and never touching another P.
- **Why:** P is attracted to both G and E (both couplings ≤ 0; equal in 24 of the 45 clear runs), while G and E repel.
- **Vector (M, M, m) = (G, E, P):**
  - ideal (+0.58, +0.58, −¼), A* +0.38;
  - measured (+0.43, +0.47, −0.21), A* +0.28.
- **Where:** ε_GE/T +2.5 to +6.7, and P is attracted to both (lower −5.7 to −0.8, higher −5.7 to 0). Cells with ε_GP and ε_PE from −1.5 to 0, T ≤ 0.4. Occurs only with P as the minority.
- **About the name:** "between" here means P is the only species touching both G and E. In the picture, P is dispersed through both phases rather than lining their boundary. "m dispersed in both" might read better; it is your call.
- **Example:** `387f70172bb1` (long run; V_GP −0.5, V_PP 0.5, T 0.15): (G, E, P) = (+0.57, +0.58, −0.24).

### 3.9 M, m apart, M between them: 147 runs (70 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_09_M_m-apart_M-between-them.png)

- **Looks like:** P on one sublattice almost perfectly. G and E share the other sublattice in small separate patches and never touch each other. This is the **P-sublattice phase** from the Dec 4 report.
- **Why:** these are the same cells as 3.8 (P attracted to both G and E), but P is now a majority (0.4). That is enough P to fill 80% of one sublattice, so every G and every E is surrounded by P. Here "between" fits well.
- **Vector (M, m, M hub)**, e.g. (E, G, P):
  - ideal (−0.11, +⅙, −⅔), A* −0.25;
  - measured (−0.07, +0.09, −0.54), A* −0.20.
- **Where:** G–E ε/T +1.5 to +6.7; the hub with both, −6.7 to −1.4 (the weaker can be 0). Cells with ε_GP and ε_PE from −1.5 to 0 (equal in 47 of the 77 clear runs), T ≤ 0.65. Occurs with G or E as the minority.
- **Examples (long runs):**

  | run | minority | detail | V_GP, V_PP, T | (G, P, E) |
  |---|---|---|---|---|
  | `601e663fd6ec` | E | G, E apart, P between | −0.5, 0.75, 0.175 | (−0.05, −0.66, +0.03) |
  | `33aaa4604c88` | G | E, G apart, P between | −0.5, 0.75, 0.2 | (+0.03, −0.65, −0.05) |

### 3.10 m dispersed in M, M also in M ✱: 134 runs (107 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_10_m-dispersed-in-M_M-also-in-M.png)

- **Looks like:** small G·P checkerboard islands and strands of P in an E background (left, minority G). With minority E (right), E is dispersed in P, and P also spreads into the G domains.
- **Why:** the minority G is strongly attracted to P (ε_GP −0.75 to −2.75) and dispersed in it. P is indifferent or mildly repelled by E (ε_PE 0 to 0.75), so at T 0.25–0.875 P also wanders into E.
- **Vector (m, M hub, M) = (G, P, E):**
  - no single ideal: how P splits between G's neighbourhood and E is free;
  - measured (−0.20, −0.20, +0.46), A* +0.05.
- **Where:**
  - pair with the hub: ε/T −9.2 to −2.3;
  - hub with the other: 0 to +1.2;
  - the two that are apart (G–E): +1.1 to +4.0.

  Clear runs: 26 with minority G at ε_GP from −2.75 to −0.75 and ε_PE from 0 to 0.75, T 0.25–0.875, plus one with minority E (E dispersed in P, P also in G) at (0.25, −0.75), T 0.25. On cooling it becomes 3.4.
- **Examples:** `0e576c64a98f` (minority G; V_GP −2, V_PP −0.5, T 0.75) and `b80966cb5438` (minority E; V_GP 0, V_PP 0.75, T 0.25).

### 3.11 M·M compound, M also in m ✱: 78 runs (56 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_11_M-M-compound_M-also-in-m.png)

- **Looks like:** a G·P checkerboard with small E pockets, and P (plus stray G) in and around the pockets (left, minority E). With minority G (right), an E·P checkerboard holds G pockets, and P also sits inside them.
- **Why:** the minority E is attracted to P (ε_PE −0.25 to −1), but P is more attracted to G (ε_GP −0.75 to −3). At T 0.2–0.65 E is no longer fully expelled.
- **Vector (G, P, E):**
  - no single ideal: there is no spare P, since the compound uses all of it;
  - measured (−0.46, −0.64, +0.48), A* −0.30.
- **Where:**
  - pair with the hub: ε/T −7.5 to −3.2;
  - hub with the other: −5.0 to 0;
  - the two that are apart: +1.5 to +5.0.

  Clear runs: 21 with minority E (ε_GP −3 to −0.75, ε_PE −1 to −0.25), T 0.2–0.65, and one with minority G (E·P compound, P also in G) at (−0.5, −1), T 0.2.
- **Cooling path** at V_GP = −1.5, V_PP = 1 (minority E):

  | T | outcome |
  |---|---|
  | 1.9 | random |
  | 1.2–1.65 | mixture, P dispersed (3.14) |
  | 0.875–1.0 | G·P compound, E dissolved (3.13) |
  | 0.55–0.75 | this outcome |
  | 0.2–0.475 | G·P compound, E apart (3.5; not equilibrated at 0.25–0.35 and below 0.2) |
- **Examples (long runs):** `1316e88a23cd` (minority E; V_GP −0.75, V_PP 1, T 0.2) and `74df0eea8d07` (minority G; V_GP −0.25, V_PP 1, T 0.2).

### 3.12 m·M compound, M also in M: 313 runs (41 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_12_m-M-compound_M-also-in-M.png)

- **Looks like:** the minority pairs with half of one majority in checkerboard patches, and the other half of that majority spreads into the second majority.
  - With ε_PE < 0 (left picture), the spare P sits on the same sublattice as the compound's P. P never touches P anywhere, so P-sublattice order covers the whole box; E fills the rest.
  - With minority E (right picture, ε_GP = −0.5), E pairs with P, and the spare P is dispersed in G.
- **Why:** G (0.2) is strongly attracted to P (ε_GP ≤ −0.75) and uses 0.2 of P's 0.4. The spare P goes where it is next most welcome:
  - dispersed in E if ε_PE < 0;
  - at random in E if ε_PE = 0.

  G and E never touch.
- **Vector (m, M hub, M) = (G, P, E):**
  - ideal (−¼, −⅔, +⅙), A* −0.25;
  - measured (−0.24, −0.57, +0.21), A* −0.19.

  `2258689e4830` (the long run in the cell of the old example) matches the ideal to two decimals.
- **Where:**
  - pair with the hub: ε/T −26.7 to −3.0;
  - hub with the other: −6.7 to 0;
  - the two that are apart (G–E): +0.8 to +6.7.

  By minority:
  - **minority G** (260 clear runs): ε_GP ≤ −0.75 and ε_PE ≤ 0, T 0.15–1.2;
  - **minority E** (12): "E·P compound, P also in G" at ε_PE = −0.75 or −1 with ε_GP from −0.5 to 0, T ≤ 0.3.
- **Examples (long runs):**

  | run | minority | V_GP, V_PP, T | vector |
  |---|---|---|---|
  | `2258689e4830` | G | −1.5, 1, 0.15 | (−0.25, −0.67, +0.17) |
  | `691d858cc6f0` | E | −0.25, 1, 0.15 | (E, P, G) = (−0.25, −0.66, +0.17) |

### 3.13 M·M compound, m dissolved ✱: 38 runs (37 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_13_M-M-compound_m-dissolved.png)

- **Looks like:** G·P checkerboard fragments with E scattered in small pockets.
- **Vector (G, P, E):**
  - ideal (−⅔, −⅔, 0), A* −0.5;
  - measured (−0.40, −0.51, +0.24), A* −0.28. E is clumpier than random.
- **Where:** ε_MM/T −3.8 to −2.3; m's couplings: lower −1.1 to +1.3, higher +0.7 to +1.3 (over all 38 runs, since only 1 is clear). Minority E, V_GP from −2 to −1.5, T 0.75–1.4. It lies between 3.11 or 3.5 (colder) and the mixtures (hotter).
- **Example:** `44f8654054c7` (V_GP −2, V_PP 0.5, T 1.2), the only clear run.

### 3.14 mixture, M dispersed ✱: 71 runs (69 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_14_mixture_M-dispersed.png)

- **Looks like:** a fine three-species mixture in which P, a majority, avoids itself.
- **Vector (G, E, P) = (M, m, M dispersed):**
  - no ideal;
  - measured (−0.24, +0.10, −0.41), A* −0.22.
- **Where:** G–P ε/T −2.9 to −1.3, G–E +0.5 to +1.5 (over all 71 runs, since only 2 are clear). The clear runs are at V_GP −1.5 and −1.25 with V_PP 1, T 1.2–1.4 (minority E); borderline runs span T 0.65–1.9 with minority E or G. It is the high-T remnant of the G·P compound.
- **Example:** `8a25de096dae` (V_GP −1.25, V_PP 1, T 1.2).

### 3.15 mixture, m dispersed ✱: 227 runs (120 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_15_mixture_m-dispersed.png)

- **Looks like:** a fine mixture of G and E with the minority P as single sites, never touching another P.
- **Why:** this is the high-T remnant of 3.4 (P dispersed in G). P still avoids itself, but G and E no longer separate.
- **Vector (G, E, P), dispersed species last:**
  - no ideal;
  - measured (+0.00, +0.25, −0.18), A* +0.05.
- **Where:** lowest pair (G–P) ε/T −4.0 to −1.0; highest +0.5 to +1.5. Minority P, ε_GP from −4 to −0.5 and ε_PE from −1 to 0.5, T 0.65–1.9.
- **Example:** `025462efdcf5` (V_GP −1.5, V_PP 0.5, T 1).

### 3.16 random mixture: 1938 runs (495 borderline)

![](../full_simulator/output/refine_2026-12-08/analysis/outcomes/rows/2to2to1_16_random-mixture.png)

- **Vector (M, M, m):**
  - ideal (0, 0, 0);
  - measured (+0.06, +0.06, +0.06), A* +0.06.
- **Where:** lowest pair ε/T −1.8 to +1.8; highest +0.5 to +2.1. T ≥ 0.475, plus borderline runs at T 0.4.
- **Example:** `7e967e97222e` (minority E; V_GP −0.5, V_PP 0, T 1.9).

---

## 4. Patterns across the cases (the limits, as physics)

1. **A repulsion stronger than about 2T always separates.**
   - No pair in contact has ε/T above 2.14: 0 exceptions among the 14 616 pairs of the 4872 clear three-species runs. On the coarse grid the bound was 2.0; the new temperatures (T = 0.35 with ε = 0.75) found touching pairs up to 2.14.
   - This is close to the exact 1:1 value (1.99): with a third species present the limit is the same within the grid's resolution, or slightly higher.
2. **An attraction does not guarantee contact.** A species is crowded out when its partner is bound more strongly to someone else.
   - 305 attracting pairs are found apart in clear runs (88 at 1:1:1, 217 at 2:2:1), down to ε/T = −6.7 in both cases. All of them are next to a compound or a dispersion whose bond is 1.5–13 times stronger.
   - In other words, the third species responds to the compound's cohesion, not just to its own coupling.
3. **The strongest attraction pairs first; the leftover goes where it is next most welcome.**
   - Equal amounts form a 1:1 checkerboard compound.
   - Unequal amounts disperse the scarcer species in the other.
   - At 2:2:1 the spare majority is dispersed in the third species if ε < 0, sits at random in it if ε = 0, and is apart if ε > 0 (3.4, 3.12).
4. **"Between" needs attraction to both, not a tie.** A third species sits between two separated ones only when it is attracted to both, or to one and indifferent to the other: true of all 182 clear "between" runs.
   - On the coarse grid 30 of 32 such runs had ε_ac = ε_bc exactly, which looked like a tie rule. On the finer grid only 95 of 182 do (24/60 at 1:1:1; 24/45 and 47/77 in 3.8 and 3.9); the stronger attraction can be up to 3 times the weaker (25 runs at (−0.75, −0.25)), rarely 5 times.
   - With a much stronger attraction to one side, the third species pairs with that side instead (2.6, 3.12).
5. **Indifference dissolves.** A species with |ε|/T ≲ 2 towards two mutually repelling species spreads at random through both. The pure case, ε_GP = ε_PE = 0, is the lattice Widom–Rowlinson mixture.
6. **Wetting.** When one repulsion is at least the sum of the other two, that pair never touches (ρ ≤ 0.051 in all 233 such runs) and the third species coats their boundary.
7. **A* alone is degenerate; the vector is not.** Outcomes that share an ideal A*:

   | ideal A* | 1:1:1 | 2:2:1 |
   |---|---|---|
   | 0 | random; a·b compound, c apart; a, b apart, c between them | random |
   | −0.25 | | M·M compound, m apart; M, m apart, M between them; m·M compound, M also in M |
   | ≈ +0.37 | | M+M mixed, m apart (0.37); m dispersed in M, M apart (0.38); M, M apart, m between them (0.38) |

8. **Cooling paths connect the outcomes.**
   - A typical attractive cell goes random, then a mixture with one species dispersed, then a short crossover, then a compound with the third apart (2.6, 3.11).
   - A typical repulsive cell goes random, then one species dissolved in two separated ones, then all apart.
   - The ✱ rows are mostly the short crossovers along these paths. They are kept as rows (your Q4), but should be read as transitions, not phases.
   - Two ✱ rows are different: the "dissolved in both" outcomes 2.4 and 3.7 are broad, but just over half of their runs are borderline because they border the random mixture.

---

## 5. Caveats

- **Finite size.** On a 64×64 box, interfaces lower |A*_X| below the ideal for every outcome with domains: measured ≈ 0.86–0.93 where the ideal is 1.
- **Local, not long-range.** The cuts describe short-range structure. For a 1:1 pair, "apart" starts at T = 0.50 |ε|, but long-range order starts only at T_c = 0.38 |ε|.
- **Cuts are conventions.** Both cuts sit at 0.5 (ρ for apart; the self-avoid score for ordered). The borderline flag marks every run whose name depends on them within ±0.1.
- **Grid.** Limits are bracketed by grid points. Since Dec 8 the three-species grid is twice as fine (steps of 0.25 in V_GP and V_PP, 17 temperatures); the 1:1 runs keep the coarse grid.
- **Low T.** Runs still drifting are excluded (three quarters of them at T ≤ 0.3). At T ≤ 0.2 the long runs (45 000 equilibration sweeps) halve the losses; still, at T = 0.15, 45 / 39 / 96 runs are excluded in the three cases. Long and standard runs agree on the outcome at 99.6% of the points where both are equilibrated.
- **Ideal vectors** exist only where one interface-free arrangement does. For the crossovers and the two "mixture, … dispersed" rows the arrangement is not unique, so only the measured mean is given.

## 6. Files and how to regenerate

Since Dec 8 the figures and tables live under `luc/full_simulator/output/refine_2026-12-08/analysis/` (gitignored); the Dec 7 versions stay under `output/outcomes_2026-12-07/analysis/`:
- `outcomes.csv`: one row per run, with outcome, detail, borderline flag, the A*_X vector, ρ, ε and drift;
- `outcomes/catalogue.md`: the generated tables behind this document;
- `outcomes/gallery_1to1.png`, `gallery_1to1to1.png`, `gallery_2to2to1.png`: all outcome rows of a case in one figure;
- `outcomes/rows/`: the 28 per-outcome strips used above;
- `outcomes/map_1to1to1.png`, `map_2to2to1_minority_{E,P,G}.png`: where each outcome occurs;
- `outcomes/two_species_eps_T.png`: the 1:1 collapse;
- `review/map_*_before_after.png`: each map before and after the finer grid; `equilibration_check.png`: drift of the new runs and the effect of the long runs;
- `output/outcomes_2026-12-07/analysis/outcomes/review/`: the figures behind your decisions:
  - `review_questions.png`: Q1–Q4;
  - `review_hub_substructures.png`: the hub split.

To regenerate (about 75 s, 1 thread), with R = `luc/full_simulator`:
```
python3 -c "import sys; sys.path.insert(0, R); sys.argv=['outcomes.py', R+'/output/overnight_2026-12-04', R+'/output/outcomes_2026-12-07', '--refine-dir', R+'/output/refine_2026-12-08']; import outcomes; outcomes.main()"
```
Without `--refine-dir` it rebuilds the Dec 7 version. The 2:2:1 runs come from `extra_compositions.py` (945 runs, Dec 7); the 1:1 and 1:1:1 runs from the Dec 4 overnight sweep; the finer grid and the long low-T runs from `refine_ranges.py` (8100 runs, Dec 8).

## 7. Open questions and offers (none done unasked)

1. **Name of "c between them" when c is scarce** (2.5, 3.8). The pictures show c dispersed through both phases, not lining their boundary. Rename to "c dispersed in both"? With P as a majority (3.9) "between" fits well. It is a one-line change in `KEYS`.
2. **Figures on GitHub:** copy `rows/`, the maps and the galleries into a committed folder (for example `luc/figures/outcomes_2026-12-07/`) and point this document there?
3. Earlier offers, still open:
   - an overview figure of order type per (V_GP, V_PP) at low T;
   - renaming one of the two ε notations;
   - a T scan at the borderline P-sublattice cell;
   - a finite-size check (32×32, 128×128).
