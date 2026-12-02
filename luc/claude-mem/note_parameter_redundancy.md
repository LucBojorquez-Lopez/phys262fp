# Which energy parameters actually matter

**Model:** every site is in one of three states, **G** (Gag), **P** (Gag-Pol) or **E** (empty), on a 2D honeycomb lattice with **periodic** boundaries.
**Origin:** written by the Ising Agent on 2026-12-02; Luc agreed with the reasoning the same day. Every number below was computed and checked by script.

## Summary

- The model has 10 parameters: 6 bond energies, 3 site energies and the temperature T.
- Only **5 combinations of them change the physics**, in both the grand canonical and the canonical ensemble.
- Grand canonical count: 10 parameters − 3 bond/site trade-offs ("f-shifts") − 1 constant energy offset − 1 choice of energy unit = **5**.
- Recommended convention (grand canonical):
  - set V_GE = V_PE = V_EE = 0 and h_E = 0;
  - use |V_GG| = 1 as the energy unit;
  - vary **V_GP, V_PP, h_G, h_P and T**.
- Canonical ensemble: the site energies drop out. Use the same bond convention and vary **V_GP, V_PP, the two compositions and T**.

---

## 1. Parameters and energy

A **bond** is a pair of neighbouring sites. On a periodic honeycomb every site has exactly **3 neighbours**, so N sites have 3N/2 bonds.

- **Bond energies (6 numbers):** V_GG, V_GP, V_GE, V_PP, V_PE, V_EE. V_GE is the energy of a bond with a Gag at one end and an empty site at the other. V_GP = V_PG, and so on.
- **Site energies (3 numbers):** h_G, h_P, h_E, the energy a site pays for being in that state. In the grand canonical ensemble these act as (minus) chemical potentials.

The total energy is the sum of every bond's V plus every site's h. In terms of counts:

> H = B_GG·V_GG + B_GP·V_GP + B_GE·V_GE + B_PP·V_PP + B_PE·V_PE + B_EE·V_EE + N_G·h_G + N_P·h_P + N_E·h_E

Here B_GE is the number of G–E bonds in the configuration, N_G is the number of G sites, and so on.

## 2. The counts are tied together

Every G site is the end of exactly 3 bonds. Count the bond-ends that sit on G sites: a G–G bond contributes 2, a G–P or G–E bond contributes 1. So for **every** configuration:

> 2·B_GG + B_GP + B_GE = 3·N_G
> B_GP + 2·B_PP + B_PE = 3·N_P
> B_GE + B_PE + 2·B_EE = 3·N_E

A Gag's three neighbours have to be *something*: if it has fewer empty neighbours, it necessarily has more protein neighbours.

**Check.** One configuration on a 36-site periodic honeycomb (54 bonds) has N_G = 18, N_P = 4, N_E = 14. Its bond counts are GG = 13, GP = 5, GE = 23, PP = 0, PE = 7, EE = 6.
- G: 2·13 + 5 + 23 = 54 = 3·18
- P: 5 + 0 + 7 = 12 = 3·4
- E: 23 + 7 + 2·6 = 42 = 3·14

## 3. The do-nothing transformations ("f-shifts")

Pick any three numbers, one per state: **f_G, f_P, f_E**. Then change the parameters as follows:

| Parameter | New value |
|---|---|
| V_GG | V_GG + 2f_G |
| V_GP | V_GP + f_G + f_P |
| V_GE | V_GE + f_G + f_E |
| V_PP | V_PP + 2f_P |
| V_PE | V_PE + f_P + f_E |
| V_EE | V_EE + 2f_E |
| h_G | h_G − 3f_G |
| h_P | h_P − 3f_P |
| h_E | h_E − 3f_E |

The rule: every bond is shifted by the f-values of its two end states, and every site is shifted by −3 × its own f-value. The 3 is the number of neighbours.

**Why nothing changes.** Think of two ledgers, one for bonds and one for sites. Take any G site:
- each of its 3 bonds gains f_G on its behalf, so the bond ledger gains 3f_G;
- its site energy loses 3f_G on the site ledger.

The net change is zero, site by site, so H is identical for every configuration. Formally, the change in H is

> f_G·(2B_GG + B_GP + B_GE − 3N_G) + f_P·(…) + f_E·(…),

and each bracket vanishes by section 2.

Identical H for every configuration means identical Boltzmann weights e^(−H/T). The probabilities, averages and phase diagram are all the same: it is the same model written differently. This is sometimes called a "gauge" freedom.

There are **three** independent f-shifts: f = (1,0,0), (0,1,0) and (0,0,1).

## 4. Counting

| Do-nothing direction | Why | How many |
|---|---|---|
| f-shifts | Section 3 | 3 |
| Constant offset: add the same c to h_G, h_P, h_E | Every configuration's H shifts by N·c, so probabilities are unchanged | 1 |
| Energy unit: (all energies, T) → λ·(all energies, T) with λ > 0 | Only H/T enters e^(−H/T) | 1 |

- **Grand canonical:** 10 − 5 = **5 parameters that matter.**
- **Canonical:** N_G, N_P and N_E are fixed, so N_G·h_G + N_P·h_P + N_E·h_E is a constant and the h's never matter. The f-shifts then move H by a constant too. That leaves 6 bond energies − 3 = 3 combinations, plus 2 compositions, plus T, minus the unit: **5 parameters that matter.**

## 5. The combinations that matter

These are the quantities that no f-shift or constant offset can change. Each is the energy of a rearrangement in which every site keeps exactly 3 contacts.

- **Effective attraction between proteins a and b** (a, b ∈ {G, P}, so three numbers: GG, GP, PP):
  > ε_ab = −(V_ab + V_EE − V_aE − V_bE)

  This is the energy released when the contacts "a–E and b–E" are re-paired into "a–b and E–E".
- **Effective chemical potential of protein a** (two numbers: G, P):
  > μ_a = −[h_a − h_E + 3(V_aE − V_EE)]

  This is minus the cost of turning an empty site surrounded by empties into an a. The site energy goes from h_E to h_a, and its 3 E–E bonds become a–E bonds.

## 6. Recommended convention, and converting any parameter set to it

**Not every set of entries can be set to zero.** The three f-shifts can zero three entries only if their f-coefficients are independent. Some sets that look reasonable but **cannot** be zeroed in general:
- (V_GG, V_GP, V_PP): no f_E appears in any of them;
- (V_GG, V_GE, V_EE);
- (V_PP, V_PE, V_EE);
- any set containing both V_GG and h_G, since both are moved only by f_G.

Choosing such a set silently restricts the model.

**Convention that always works:**
- V_GE = V_PE = V_EE = 0, using the three f-shifts;
- h_E = 0, using the constant offset.

This is the same convention Jeremy's `abv_mc.py` uses: bonds touching a vacancy cost zero. From any parameter set, the standard values are:

> V_GG = −ε_GG,  V_GP = −ε_GP,  V_PP = −ε_PP,  V_GE = V_PE = V_EE = 0,  h_G = −μ_G,  h_P = −μ_P,  h_E = 0

with ε and μ computed by the formulas in section 5. The converted H differs from the original only by a constant (N_bonds·V_EE + N·h_E).

**Unit.** Divide all energies *and* T by |ε_GG|. This makes ε_GG = ±1; the sign is physics and can't be scaled away, because λ > 0. The energy unit can only fix the *size* of a nonzero parameter: it sets one entry to ±1, never to 0, since setting a parameter to 0 changes the physics. If a sweep needs ε_GG to pass through 0, use a different unit, or set T = 1 and vary all 5 energies.

**Free knobs in this convention:**
- grand canonical: V_GP, V_PP, h_G, h_P and T;
- canonical: V_GP, V_PP, x_G, x_P and T.

**Worked conversion** (the "set 1" parameters from example 2 below):
- Original: V_GG = −1, V_GP = −0.4, V_PP = −0.7, V_GE = +0.5, V_PE = +0.2, V_EE = +0.1; h_G = +0.3, h_P = 1, h_E = 0.
- Invariants: ε_GG = 1.9, ε_GP = 1.0, ε_PP = 1.0; μ_G = −1.5, μ_P = −1.3.
- Standard form: V_GG = −1.9, V_GP = −1.0, V_PP = −1.0, all E-bonds 0; h_G = +1.5, h_P = +1.3, h_E = 0. Over 3000 random configurations, H − H_standard = +5.4 every time.
- In units of ε_GG: ε_GP = ε_PP = 0.526, μ_G = −0.789, μ_P = −0.684, and T → T/1.9.

## 7. Examples

**Example 1: Irenka's `main.py` numbers.** Apply f = (−0.5, −0.5, 0):

| | V_GG | V_GP | V_PP | V_GE | V_PE | V_EE | h_G | h_P | h_E |
|---|---|---|---|---|---|---|---|---|---|
| Original | −1 | −1 | −1 | +0.5 | +0.5 | 0 | 0 | 0 | 0 |
| Shifted | −2 | −2 | −2 | 0 | 0 | 0 | +1.5 | +1.5 | 0 |

On the configuration from section 2:
- original H = −1·(13 + 5 + 0) + 0.5·(23 + 7) = **−3**;
- shifted H = −2·18 + 1.5·22 = **−3**.

The two parameter sets agree on every configuration. So "attraction −1 plus an edge penalty of 0.5" is the same model as "attraction −2, no edge penalty, and 1.5 per protein". In the canonical ensemble the per-protein term is a constant and drops out entirely. **On a periodic lattice the edge penalty is not a separate physical knob.**

**Example 2: identical physics with no G–G attraction.** Set 2 is set 1 with f = (0.5, 0, 0). Both satisfy h_E = 0 and h_P = 1:

| | V_GG | V_GP | V_PP | V_GE | V_PE | V_EE | h_G | h_P | h_E |
|---|---|---|---|---|---|---|---|---|---|
| Set 1 | −1 | −0.4 | −0.7 | +0.5 | +0.2 | +0.1 | +0.3 | 1 | 0 |
| Set 2 | 0 | +0.1 | −0.7 | +1.0 | +0.2 | +0.1 | −1.2 | 1 | 0 |

Set 2 has V_GG = 0, yet over 5000 random configurations the two energies agree to 1e-14. Both have ε_GG = 1.9. Gags still clump in set 2 because each Gag–empty contact costs +1, and with exactly 3 neighbours per site, "avoid empty sites" means the same thing as "stick to other proteins". The lesson: **individual V entries mean nothing on their own; only ε and μ do.**

## 8. When this stops being true

Everything here relies on **every site having exactly 3 neighbours**.
- **Periodic honeycomb:** true, so the redundancy is exact.
- **Open boundaries** (e.g. `latticemodel.py` as it stands): edge sites have 2 neighbours and corners 1. The section 2 identities fail at the edges, and entries such as the edge penalty then have real surface effects.
- **Square lattice** (e.g. `abv_mc.py`): every "3" in this note becomes 4.
