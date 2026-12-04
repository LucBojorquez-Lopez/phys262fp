# Overnight run, 2026-12-04: report for Luc

**Status: almost final.** The last pass, B1 (grand canonical at T = 0.45 and 1.4), is running in day mode (paused 14:00–15:21 while Luc moved the machine), ETA about 17:30. Only its section is still marked (pending).

All figures are in `luc/full_simulator/output/overnight_2026-12-04/analysis/` (git-ignored). The paths below are relative to that folder.

## Short version
- **Runs**
  - **Canonical: complete.** 7875 runs: 35 couplings × 25 compositions × 9 temperatures.
  - **Grand canonical:** T = 0.25 and 0.8 complete; T = 0.45 and 1.4 running.
  - **Interruptions:** two WSL restarts (about 03:29, and 10:20–10:39), not our code. Each time the run resumed where it stopped; no data was lost.
- **The simulator reproduces the exact solution.** On the binary edges at 50:50 the model is exactly the honeycomb Ising model, and your A* is exactly its nearest-neighbour correlation, known in closed form.
  - Above 1.2 T_c the measured A* matches the exact value to ≤ 0.009, in all 37 cases.
  - Figure: `validation_binary_edges.png`.
- **What the 0.5 threshold means.** A* ≥ 0.5 marks strong short-range order. On the binary edges it holds up to **1.33 T_c** (exact), so A*-based onsets sit about 30% above the true transition there. The box-local alternation measure crosses 0.5 at about 1.0–1.1 T_c.
- **Your agreement score has one blind spot** (found in the snapshots). It counts G–P contacts as disagreement, so it under-reads phase separation when a phase is itself a mixture. A dense G+P slab next to an empty one gives A* = 0.3–0.6.
  - I added "segregation of at least one species" (max over species of the per-species score) as a complementary map. A* stays the main one.
- **Physics, first look** (canonical onset maps; grand canonical phase maps):
  - **Segregation**
    - For V_PP < 0, it appears almost everywhere in the composition triangle.
    - For V_PP ≥ 0 it is confined to the G-rich side, unless G and P repel (V_GP ≥ 0).
    - Onset temperatures grow with the relevant |ε|, highest for G/P demixing at V_GP = 1.
  - **Alternation**
    - G/P alternation (an "alternating compound") appears for V_GP ≤ −1 around x_G ≈ x_P. It persists up to about 2/3 vacancies, coexisting with an empty phase.
    - P/E alternation appears for V_PP > 0 on the P–E side. What it becomes inside the triangle (checked in the snapshots at V_PP = 1 at 15:31; it corrects my overnight guess):
      - **V_GP ≥ 0:** a G condensate coexisting with the P/E-alternating phase.
      - **V_GP ≤ −0.5:** a **P-sublattice phase**: P on one sublattice, G and E sharing the other. It is clean at x_P = 1/2.
      - The boundary at V_GP = −0.5 is exact at T = 0. There, a G next to three P has the same energy as a G inside a G domain (3V_GP = 1.5V_GG).
  - **Grand canonical field-plane maps** at T = 0.25 and 0.8 show the same phases: pure G, P and E, the compound, and mixtures.
    - First-order lines show up as hysteresis between starts.
    - Every feature I could check against exact two-species limits agrees.

## What ran
- **Lattice and units:** 64×64 honeycomb (4096 sites, periodic). V_GG = −1 is the unit; gauge V_xE = 0, h_E = 0 (D-008).
- **Couplings:** V_GP ∈ {−2, −1.5, −1, −0.5, 0, 0.5, 1}, V_PP ∈ {−1, −0.5, 0, 0.5, 1}.
- **Canonical** (passes A0 + A1):
  - 25 compositions (ternary grid, step 1/6, no corners);
  - T ∈ {0.15, 0.2, 0.3, 0.4, 0.55, 0.75, 1.0, 1.4, 1.9};
  - 15k equilibration + 10k measurement sweeps; local + non-local swaps.
- **Grand canonical** (passes B0 + B1):
  - (h_G, h_P) ∈ {−1.5, −0.375, 0.75, 1.875, 3}²;
  - T ∈ {0.25, 0.8} + {0.45, 1.4};
  - 3 starts (dilute, G-rich, P-rich); 10k + 10k sweeps; flips + swaps.
- **Observables** come from 20 snapshots per run in the measurement window (D-018).
- **Timeline:**
  - A0: 01:33–03:07 (14 workers).
  - B0: 03:07 until the machine stopped at about 03:29. Resumed 09:44–10:14 (14 workers), then from 10:41 in day mode (8 workers); done 11:39.
  - A1: 11:39–13:34.
  - B1: 13:34–14:00, then again from 15:21; ETA about 17:30.

## Validation against the exact solution
- **The mapping:** on a binary edge at 50:50 the model is a zero-field honeycomb Ising model with J = ε/4.
  - ε_GE = 1, ε_PE = −V_PP, ε_GP = 1 − V_PP + 2V_GP.
  - T_c = 0.3797 |ε|.
  - A* equals the Ising nearest-neighbour correlation u(K), K = |ε|/(4T), known exactly. I evaluated u(K) from the exact free energy and checked it against u(T_c) = 4/(3√3) and the high- and low-T series (`analyze_overnight.honeycomb_nn_corr`, tested).
- **Results**, all 9 temperatures (`validation_binary_edges.csv`; 37 cases with ε ≠ 0, plus 4 with ε = 0):
  - **Above 1.2 T_c:** |A*_measured − A*_exact| ≤ 0.0086 everywhere; mean deviations between −0.0045 and +0.0009.
  - **The 0.5 crossing:** the observed crossing matches the exact one interpolated on the same T grid, with no bias (mean difference +0.0001, largest 0.019).
    - The interpolation itself is off from the true crossing by at most 6%.
    - That was 16% with 5 temperatures; finer grids would help.
  - **Alternation measure:** crosses 0.5 at 1.02–1.14 T_c.
  - **Below T_c:** the canonical segregation runs sit a little under the curve, as expected: fixed composition forces interfaces, and the coldest runs freeze into domains.
  - **ε = 0** (ideal mixing): |A*| ≈ 0.002.
- **Equilibration** (canonical): share of runs drifting (|z| > 3 between the two halves of the measurement window):

  | T | 0.15 | 0.2 | 0.3 | 0.4 | 0.55 | 0.75 | 1.0 | 1.4 | 1.9 |
  |---|---|---|---|---|---|---|---|---|---|
  | drifting | 42% | 31% | 13% | 8% | 4% | 1.9% | 0.9% | 1.1% | 0.1% |

  - At high T the z values follow the no-drift distribution, so the flag is calibrated.
  - **T ≤ 0.2 is largely not equilibrated** (arrested coarsening, frozen domains): treat it as a lower bound on order.
  - Grand canonical runs are much better: 1.4% drift overall.

## Canonical results (complete)
- **Figures:**
  - `canonical_agreement_T<T>.png`: A* at each of the 9 temperatures;
  - onset maps `canonical_onset_seg.png` (A* ≥ 0.5), `canonical_onset_segsp.png` (some species segregates) and `canonical_onset_alt.png` (alternation);
  - `mosaics/`: final configurations for 5 representative couplings × 9 temperatures.
- **Where order appears somewhere on the T grid**, out of 875 (coupling, composition) points:

  | Criterion | Points |
  |---|---|
  | A* criterion | 431 |
  | Species segregation | 617 |
  | Alternation | 123 |

- **Binary edges:** as theory says.
  - G–E always demixes.
  - P–E demixes for V_PP < 0 and alternates for V_PP > 0.
  - G–P demixes for ε_GP > 0 and alternates for ε_GP < 0.
- **Interior** (species-segregation and alternation maps, plus mosaics):
  - **V_PP < 0:** phase separation over the whole triangle. With strongly attractive V_GP (≤ −1.5) the dense phase is the alternating GP compound, coexisting with an empty phase.
  - **V_PP ≥ 0 and V_GP ≤ −0.5:**
    - Segregation only on the G-rich side: G condenses and expels E.
    - The P-rich side alternates P/E (V_PP > 0) or mixes ideally (V_PP = 0).
    - G/P alternation occupies the x_G ≈ x_P region.
  - **V_GP ≥ 0:** G/P repulsion adds G/P demixing. Segregation then covers most of the triangle except near the P–E edge when V_PP ≥ 0.
  - Mosaics for these cases: `mosaics/mosaic_VGP-1_VPP-1_T0.3.png` (dense G+P vs empty) and `mosaics/mosaic_VGP-1.5_VPP-1_T0.3.png` (compound + vacancy droplets).
- **What the alternating phase at V_PP = 1 is**, checked 15:31 on the 10 interior compositions at T = 0.3 and 0.4.
  - Measured from the snapshots:
    - the neighbour composition n(b|a), the share of a's neighbours that are b;
    - the share of each species on the locally P-rich sublattice (8×8 boxes), against a shuffled baseline.
  - Script `check_vpp1_structure.py` in the scratch dir.
  - **V_GP ≥ 0:** G condenses on its own: n(G|G) ≈ 0.9–0.98, no sublattice preference. The rest alternates P/E: n(E|P) ≈ 0.95, and at x_P = x_E, 97% of P is on one sublattice and 97% of E on the other. This is two-phase coexistence.
  - **V_GP = −0.5:** at x_P = 1/2, P fills one sublattice (93–99%), and G and E share the other (G's neighbours are 98–99% P). At lower x_P this P-sublattice phase coexists with G-rich clusters (n(G|G) = 0.3–0.8).
  - **V_GP ≤ −1:** the GP compound. When x_P = 1/2 > x_G, E fills the G-sublattice sites that G cannot: the same P-sublattice structure. With extra vacancies, the compound coexists with an empty phase (n(E|E) ≈ 0.95).
  - **Interpretation:**
    - The P-sublattice phase connects the GP compound (replace G by E on the second sublattice) with the P/E-alternating phase (replace E by G).
    - G joins it rather than condensing when 3V_GP ≤ 1.5V_GG, i.e. V_GP ≤ −0.5. At −0.5 the two are degenerate in energy, and entropy favours the mixed phase.
    - When the P sublattice is full, G and E on the other sublattice do not interact (they only touch P), so they mix exactly at random.

## Grand canonical results
- **Data:**
  - T = 0.25 and 0.8 complete (pass B0), 875 points × 3 starts each.
  - T = 0.45 and 1.4: **(pending B1, ETA about 17:30)**.
  - Equilibration: 73 of 5250 runs drift (1.4%).
- **Figure:** `grand_canonical_phases_T<T>.png`, with phase letters per (h_G, h_P) cell (D-018 item 14). Table: `grand_canonical_points.csv`.
- **T = 0.25: a phase map in the field plane.** Every feature I could check against an exact limit agrees:
  - **Pure phases.** Pure G (top-left), P (bottom-right) and empty (top-right) hold the corners. The G/E boundary falls between h_G = 0.75 and 1.875, around the G lattice-gas symmetric point h_G = −z·V_GG/2 = 1.5.
  - **Alternating GP compound** ("a") along the diagonal:
    - it takes almost the whole plane at V_GP = −2;
    - it forms a band at V_GP = −1.5;
    - at V_GP = −1 it appears only for V_PP ≥ 0. At V_PP = −1, G and P are interchangeable, so they mix randomly.
  - **Empty lattice vs compound at V_GP = −2:** the starts disagree ("E/a") exactly where their T = 0 grand potentials are equal, at h_G = h_P = 3.
  - **First-order G/P demixing** (V_GP ≥ −0.5, V_PP < 0): hysteresis frames along the diagonal.
  - **P/E alternation at V_PP = 1** is centred on h_P = −1.5 = −z·V_PP/2, the symmetric point. At V_PP = 0.5 (T_c = 0.19 < 0.25) there is only short-range alternation, as expected.
  - **The "s" cells at V_PP = −0.5** sit at h_P = 0.75, the P–E symmetric point, where T = 1.32 T_c. They flag strong near-critical correlations, not true coexistence: the same 1.33 T_c calibration effect.
- **T = 0.8: mostly disordered mixtures** (544 of 875 points). The first-order lines are nearly gone: 6 hysteresis points vs 31 at T = 0.25. Every feature matches the exact G–P edge T_c = 0.38·|1 − V_PP + 2V_GP|:
  - **Long-range G/P alternation ("a") only where T_c > 0.8:**
    - V_GP = −2 with V_PP ≥ −0.5 (T_c ≥ 0.95);
    - V_GP = −1.5 with V_PP ≥ 0.5.
    - Not at V_GP = −2, V_PP = −1, nor at V_GP = −1.5, V_PP = 0 (both T_c = 0.76): short-range only.
  - **G/P hysteresis (first-order demixing) only where T_c > 0.8:** V_GP = 0.5 and 1 at V_PP = −1 (T_c = 1.14 and 1.52).
  - **V_GP = 0, V_PP = −1** sits just above its critical point (T_c = 0.76). It shows near-critical "s" cells instead.
  - **G/E boundary:** above its critical point (0.38) it is a smooth crossover.

## Caveats
- **One system size** (64×64) and a coarse T grid; onsets are interpolated linearly.
- **T ≤ 0.2 canonical runs** are largely out of equilibrium (above).
- **A*-based onsets are short-range-order onsets**, about 1.33 T_c on the binary edges.
  - `--threshold 0.7698` (the exact value at T_c) puts them at T_c there; tables and figures go to `analysis/threshold_0.7698/`. Tested on the 5-temperature data; re-run it to include all 9.
  - Inside the triangle no threshold is exact.
- **The grand canonical field grid is coarse** (steps of 1.125 in h), so first-order lines are only bracketed, not located.

## Design decisions made overnight (all reversible; details in `decision_board.md`)
- **D-015:** at most 14 of 16 threads (yours).
- **D-016:** the grid, the pass order (coarse first), and computing observables afterwards from snapshots.
- **D-017:** post-compaction hook in `.claude/settings.local.json`.
- **D-018: analysis conventions**, each a named constant or option in `analyze_overnight.py`:
  - **Items 1–3:** measurement window; normalized A*; structure-factor normalization.
  - **Item 4:** box-local alternation measure, because frozen antiphase domains defeat the global one.
  - **Items 5–7:** threshold 0.5; drift flag |z| > 3; hysteresis spread 0.1.
  - **Items 9–10:** mosaic rendering and default couplings.
  - **Items 11–12:** validation against the exact solution; `--threshold` option.
  - **Item 13:** the species-segregation criterion.
  - **Item 14:** the grand canonical phase-letter figure, with pure-phase cut-off 0.95.
- **D-019:** day-mode resume, 8 workers, deadline 18:00 (the deadline was my choice).

## Files for you to review (all uncommitted)
- `luc/full_simulator/sweep.py` + `test_sweep.py`: deadline option, default 14 workers (small diff).
- `luc/full_simulator/overnight.py`: the launcher (new).
- `luc/full_simulator/observables.py` + `test_observables.py`: snapshot observables (new; 5 tests).
- `luc/full_simulator/analyze_overnight.py` + `test_analyze_overnight.py`: analysis, exact validation and figures (new; 6 tests).
- `luc/claude-mem/`: boards, protocol, compaction board, hook script, this report.

## Suggested next steps
1. **Choose the threshold convention:** 0.5 (strong short-range order, robust inside the triangle) or 0.77 (calibrated to T_c on the edges).
2. **Finite-size check** on a few interesting couplings: repeat at 32×32 and 128×128 to see whether onsets move. Binder cumulants would locate true transitions inside the triangle.
3. **Low-T equilibration:** canonical runs at T ≤ 0.2 need longer runs or better moves (e.g. parallel tempering). Alternatively, lean on the grand canonical ensemble there, where flips equilibrate well.
4. **Zoom in** where it gets interesting:
   - the melting of the GP compound and its coexistence with vacancies (V_GP ≤ −1.5);
   - the interior P/E-alternating phase for V_PP > 0;
   - where G/P demixing meets G/E separation (possible tricritical behaviour).
5. **For long runs on this WSL setup:** keep a WSL session open (VS Code or a terminal) and stop the PC from sleeping. The two interruptions were most likely WSL shutting down.
6. **Kinetics** (D-012): still open, waiting on your thoughts.
