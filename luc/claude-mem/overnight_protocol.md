# Overnight protocol: first map of the phase boundaries

**Status: RUNNING since 2026-12-04 01:33 EST.**
- **What was approved:** Luc approved a 64×64 lattice, 3 grand canonical starts, the full observable list, and the window 01:30–08:30 on 14 workers.
- **Coupling ranges:** wider than the draft below, because Luc wants exploratory ranges.
- **The grid actually running** (`overnight.py`, D-016):
  - V_GP ∈ {−2, −1.5, −1, −0.5, 0, 0.5, 1}; V_PP ∈ {−1, −0.5, 0, 0.5, 1}.
  - Canonical: T ∈ {0.15, 0.2, 0.3, 0.4, 0.55, 0.75, 1.0, 1.4, 1.9}, 25 compositions.
  - Grand canonical: T ∈ {0.25, 0.45, 0.8, 1.4}; h_G, h_P ∈ {−1.5, −0.375, 0.75, 1.875, 3.0}; starts dilute, G-rich, P-rich.
  - Size: 18 375 runs in 4 coarse-first passes.
- **Observables:** computed afterwards from snapshots saved every 500 sweeps.

The original draft follows, for reference.

## Goal
A first, coarse map of where the system phase separates or orders, across the 5 parameters, in both ensembles. Precision comes later; the aim is a complete coarse picture plus a list of regions worth refining.

## Fixed settings
- **Lattice:** 64×64 periodic honeycomb [?]. V_GG = −1 is the energy unit.
- **Moves.** These are for equilibrium only, so non-local swaps are allowed.
  - Canonical: local swaps 0.5 + non-local swaps 0.5. In the pilot, local swaps alone had not equilibrated after 30 000 sweeps at T = 0.25, while the mix plateaued within about 15 000.
  - Grand canonical: flips 0.4 + local 0.3 + non-local 0.3.
- **Run length:**
  - Canonical: 15 000 equilibration + 10 000 measurement sweeps.
  - Grand canonical: 10 000 + 10 000.
- **Recording:** a sample every 20 sweeps; a snapshot every 5 000 sweeps.
- **New observables**, to implement and test before the night:
  - Luc's agreement score: raw, normalized against random mixing, and per species.
  - Structure factor at the longest wavelength, S(k_min)/N, per species.
  - Sublattice (staggered) order per species.
  - Largest-cluster fraction per species.
  - An equilibration flag: does the mean drift between the last two quarters of the run?

## Stage A: canonical (about 2 h)
| Parameter | Values | Count |
|---|---|---|
| V_GP | −1.5, −1, −0.5, 0, +0.5 [?] | 5 |
| V_PP | −1, −0.5, 0, +0.5 [?]. V_PP < −1 is equivalent to one of these by swapping the labels G and P and rescaling. | 4 |
| (x_G, x_P) | ternary grid with step 1/6, binary edges included, pure corners excluded | 25 |
| T | 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.3 | 10 |

Total: **5 000 runs**.

## Stage B: grand canonical (about 3–3.5 h)
| Parameter | Values | Count |
|---|---|---|
| V_GP, V_PP | the same 20 pairs as stage A | 20 |
| h_G, h_P | 0.5 to 2.5 in 7 steps each. For a single protein species, coexistence sits at h = 1.5·ε. | 49 |
| T | 0.2, 0.3, 0.45, 0.6, 0.9 | 5 |
| Starts | dilute (x_G = x_P = 0.02) and dense (x_G = x_P = 0.47). Where the two disagree, the point is at coexistence. [? a third, P-rich start costs ×1.5] | 2 |

Total: **9 800 runs**.

## Running it safely
- **Order:** coarse subsets first (every other temperature, then fill in). A night that stops early still leaves complete coarse maps.
- **Launch:** detached (`nohup`), with a log file. The sweep is resumable, and a deadline stops new runs at a set hour [?: start and end time].
- **Laptop:** plugged in, with Windows sleep disabled; WSL is suspended when Windows sleeps.
- **Output:** `luc/full_simulator/output/overnight_<date>/`, which git ignores. Roughly 1 GB.
- **Time:** about 5.5–6 h of compute at the measured 77 M attempted moves/s (13 workers), plus margin for heat throttling and the new observables.

## Morning analysis
- **Validation:** check the transition temperatures on the binary edges against the exact honeycomb values, T_c = 0.380·|ε|, with ε = ε_GG (G–E edge), ε_PP (P–E edge), or ε_GG + ε_PP − 2ε_GP (G–P edge).
- **Canonical map:** the temperature T_b(x_G, x_P) below which each composition separates or orders, drawn as small multiples. Each panel is a ternary triangle; panels are arranged by (V_GP, V_PP).
- **Grand canonical maps:** density maps over (h_G, h_P), with the bands where the two starts disagree marked. The cross-check: GC densities should never fall inside a canonical coexistence region.
- **Flagged runs:** the list of runs that never reached a plateau, as candidates for a second night (refinement, larger lattice, replicas).
