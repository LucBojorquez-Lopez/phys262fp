# Overnight run, 2026-12-04: report for Luc

**Status: final.** All four passes finished at 17:32: 18 375 runs, every one ok, 0 errors. The grand canonical analysis now covers all four temperatures (updated 17:50).

All figures are in `luc/full_simulator/output/overnight_2026-12-04/analysis/` (git-ignored). The paths below are relative to that folder.

**Dec 7 addition:** the outcome gallery you asked for (D-020) is a separate document in this folder, [`outcome_catalogue_2026-12-07.md`](outcome_catalogue_2026-12-07.md). For every outcome at 1:1, 1:1:1 and 2:2:1 it gives pictures, the ideal and measured A*_X vectors, and the ε/T limits.

## Short version
- **Runs**
  - **Canonical: complete.** 7875 runs: 35 couplings × 25 compositions × 9 temperatures.
  - **Grand canonical: complete.** 10 500 runs: 35 couplings × 25 field pairs × 4 temperatures × 3 starts.
  - **Interruptions:**
    - the WSL VM went down at about 03:29 (not our code); the run resumed at 09:44;
    - the VM restarted again between 10:20 and 10:39, while the run was already stopped (it ended at the 10:14 deadline of the half-hour resume);
    - two pauses at your request (14:00–15:21 and 16:50–17:02).

    Each time the run resumed where it stopped; no data was lost.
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
  - **Grand canonical field-plane maps** at T = 0.25, 0.45, 0.8 and 1.4 show the same phases: pure G, P and E, the compound, and mixtures.
    - First-order lines show up as hysteresis between starts.
    - Order fades with T as the exact limits say:
      - hysteresis cells: 31 → 17 → 6 → 0;
      - alternating cells: 190 → 147 → 83 → 7;
      - disordered mixtures: 95 → 224 → 544 → 830 of 875.
    - At T = 1.4 alternation survives only at V_GP = −2, V_PP = 1, the one coupling whose exact G–P T_c (1.52) is above 1.4. There is no hysteresis at 1.4.
    - Every feature I could check against exact two-species limits agrees. One cell at T = 0.45 is borderline; it is the P-sublattice phase (see "T = 0.45" below).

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
  - B1: 13:34–14:00, 15:21–16:50 and 17:02–17:32 (8 workers; paused twice at your request). Done 17:32.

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
  - Grand canonical runs are much better: 1.3% drift overall (137 of 10 500).

## Canonical results (complete)
- **Figures:**
  - `canonical_agreement_T<T>.png`: A* at each of the 9 temperatures;
  - onset maps `canonical_onset_seg.png` (A* ≥ 0.5), `canonical_onset_segsp.png` (some species segregates) and `canonical_onset_alt.png` (alternation);
  - `mosaics/`: final configurations for 5 representative couplings × 9 temperatures.
  - `gallery_agreement.png` and `gallery_species_segregation.png` (added 16:43): example snapshots at a range of A* and max_X A*_X values. The runs are picked automatically, the closest to each value among equilibrated runs at T ≥ 0.2. Made by `analyze_overnight.galleries` since Dec 7 (it was a scratch script). Exact ties now go to the best-equilibrated run, which changed one panel (bottom-left of the per-species gallery).
  - Since Dec 7 every map triangle has small G, P, E letters at its corners.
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
  - All four temperatures are complete: T = 0.25 and 0.8 (pass B0) and T = 0.45 and 1.4 (pass B1), each 875 points × 3 starts.
  - Equilibration: 137 of 10 500 runs drift (1.3%). By T: 44, 43, 29 and 21 runs.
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
- **T = 0.45: between the two.** 294 pure-G, 109 empty and 86 pure-P points, 141 alternating, 224 mixtures; 17 hysteresis points. Checked against the exact edge T_c's (script `check_gc_vs_exact.py` in the scratch dir):
  - **Long-range G/P alternation exactly where the G–P T_c > 0.45:**
    - V_GP = −2 at every V_PP;
    - V_GP = −1.5 for V_PP ≥ −0.5;
    - V_GP = −1 for V_PP ≥ 0.5.
    - None where T_c < 0.45, including the three couplings with T_c = 0.38: (V_GP, V_PP) = (−1.5, −1), (−1, 0) and (−0.5, 1). The one exception is the borderline cell below.
    - No long-range P/E alternation any more: its T_c is at most 0.38 (at V_PP = 1). At T = 0.25 it was there; at 0.45 only short-range alternation is left (the blue unlabelled cells at low h_P for V_PP > 0).
  - **Hysteresis (17 points), all where a first-order line is expected:**
    - **G/P demixing** on the diagonal h_G = h_P at V_PP = −1, for V_GP = 0, 0.5 and 1 (9 points; T_c = 0.76–1.52).
    - **G/P demixing at V_GP = 1, V_PP = −0.5 and 0**, at (h_G, h_P) = (−0.375, −1.5).
      - In the dense limit the G/P line is h_P − h_G = −1.5 (1 + V_PP). For these V_PP it falls between grid points, 0.375 from this cell.
      - At V_GP = 1 (the strongest G–P repulsion, T_c = 1.14–1.33) the wrong phase is still metastable there, so one or two starts stay in it.
      - At V_GP = 0 and 0.5 the starts agree, and the switch from G to P falls on the correct side of the line.
    - **Empty lattice vs compound** at V_GP = −2, h_G = h_P = 3, for all 5 V_PP. This is the same degeneracy as at T = 0.25, so the line survives at 0.45.
    - **G vs P/E mixture** at V_GP = 1, V_PP = 1, (h_G, h_P) = (0.75, −1.5) (G/P T_c = 0.76).
    - No G/E or P/E hysteresis: those critical points are all at or below 0.38.
  - **"s" cells at V_GP = −0.5, V_PP = −1** on the diagonal (A* ≈ 0.55). That is T = 1.18 T_c of this G/P edge, so these are near-critical correlations, the same signature as the "s" cells at T = 0.25 and 0.8.
  - **The borderline cell** ("a/m", no hysteresis) is (V_GP, V_PP) = (−0.5, 1), (h_G, h_P) = (1.875, −1.5).
    - The composition is x_P = 0.50, x_G = 0.13, x_E = 0.37: the **P-sublattice phase** from the canonical runs (P on one sublattice, G and E sharing the other).
    - The three starts agree on the composition and on A* (−0.45), but the box-local alternation measure is 0.49–0.53, right at the 0.5 threshold. At the same point it is 1.00 at T = 0.25 and 0.10 at T = 0.8.
    - On the binary edges this measure crosses 0.5 at 1.02–1.14 T_c. That suggests T_c ≈ 0.39–0.44 here, at or slightly above the P–E edge value (0.38).
    - **Plausible reason.** Both pure edges have ε = −1 here (P/G and P/E), but a G/E mix on the second sublattice alternates more strongly than either.
      - The G–P attraction that favours alternation scales with the G share f of the second sublattice.
      - The competing G–G attraction scales with f².
      - Averaging the couplings over a random G/E mix gives |ε_eff| = 1 + f − f² ≈ 1.2 at the measured f = 0.27, so T_c ≈ 0.45, in the same range.
      - This is a crude estimate; checking it would take a T scan at this point.
- **T = 1.4: almost everything is a disordered mixture** (830 of 875 points). No hysteresis anywhere.
  - **The only alternation** is at V_GP = −2, V_PP = 1, the only coupling whose G–P T_c (1.52) is above 1.4.
    - It covers 7 cells, all where P is cheap: h_P = −1.5 with h_G ≥ −0.375, and h_P = −0.375 with h_G ≥ 0.75.
    - Vacancies stay at 1–10% there.
  - **No hysteresis at V_GP = 1, V_PP = −1** either, although its G–P T_c is 1.52 (T = 0.92 T_c).
    - Along the diagonal there is one near-critical "s" cell (A* = 0.58, h = −1.5) and one "s/m" cell (h = −0.375), then mixtures.
    - Most likely the vacancies (7% and 16% in those two cells) pull the effective T_c below 1.4.
  - **Pure phases:** 25 pure-G points, all at h_G = −1.5 with V_GP ≥ 0, and 5 pure-P points. Nothing is pure E: the emptiest point (h_G = h_P = 3) still has 19% of sites occupied.

## Caveats
- **One system size** (64×64) and a coarse T grid; onsets are interpolated linearly.
- **T ≤ 0.2 canonical runs** are largely out of equilibrium (above).
- **A*-based onsets are short-range-order onsets**, about 1.33 T_c on the binary edges.
  - `--threshold 0.7698` (the exact value at T_c) puts them at T_c there; tables and figures go to `analysis/threshold_0.7698/` (re-run with all 9 temperatures on Dec 7):
    - all 37 two-species cases cross on the grid, at 0.95–1.04 T_c (mean 0.98);
    - against the exact curve read on the same T grid: alternating cases unbiased (+0.2% of T_c), separating cases 2.3% low, from the interfaces a fixed composition forces;
    - with this threshold the alternation measure, which is not the Ising correlation, crosses at 0.87–0.99 T_c, just below T_c (at 0.5 it is 1.02–1.14 T_c);
    - points ordered somewhere on the grid, at 0.7698 vs 0.5: A* criterion 405 vs 431, species segregation 605 vs 617, alternation 99 vs 123.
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
  - **Item 15 (Dec 7):** figure touch-ups (corner letters, validation wording), the galleries moved into the analysis, deterministic tie-breaks.
- **D-019:** day-mode resume, 8 workers, deadline 18:00 (the deadline was my choice). The run finished at 17:32, so the deadline never cut anything off.

## Files for you to review
You committed everything up to Dec 4, 18:07 (commit a57af04). Changed since then (Dec 7), uncommitted:
- `luc/full_simulator/analyze_overnight.py` + `test_analyze_overnight.py`: the touch-ups (D-018 item 15); now 7 tests, all passing.
- `luc/full_simulator/extra_compositions.py` (new): the launcher of the 945 canonical runs at 2:2:1 (D-020).
- `luc/full_simulator/outcomes.py` + `test_outcomes.py` (new): the outcome classifier, ideal vectors, galleries and maps (D-020); 7 tests, all passing.
- `luc/claude-mem/`: boards, this report, and **`outcome_catalogue_2026-12-07.md`**. The catalogue is the outcome gallery you asked for on Dec 7: every outcome at 1:1, 1:1:1 and 2:2:1 with pictures, A*_X vectors and limits.

Already committed (Dec 4), for reference:
- `luc/full_simulator/sweep.py` + `test_sweep.py`: deadline option, default 14 workers (small diff).
- `luc/full_simulator/overnight.py`: the launcher (new).
- `luc/full_simulator/observables.py` + `test_observables.py`: snapshot observables (new; 5 tests).
- `luc/full_simulator/analyze_overnight.py` + `test_analyze_overnight.py`: analysis, exact validation and figures (new).

## Suggested next steps
1. **Choose the threshold convention:** 0.5 (strong short-range order, robust inside the triangle) or 0.77 (calibrated to T_c on the edges).
2. **Finite-size check** on a few interesting couplings: repeat at 32×32 and 128×128 to see whether onsets move. Binder cumulants would locate true transitions inside the triangle.
3. **Low-T equilibration:** canonical runs at T ≤ 0.2 need longer runs or better moves (e.g. parallel tempering). Alternatively, lean on the grand canonical ensemble there, where flips equilibrate well.
4. **Zoom in** where it gets interesting:
   - the melting of the GP compound and its coexistence with vacancies (V_GP ≤ −1.5);
   - the interior P/E-alternating phase for V_PP > 0, and the P-sublattice phase (V_PP = 1, V_GP ≤ −0.5): its T_c, which the borderline cell at T = 0.45 puts at or slightly above the P–E edge value;
   - where G/P demixing meets G/E separation (possible tricritical behaviour).
5. **For long runs on this WSL setup:**
   - PC sleep is not what killed the runs. During your move the WSL VM was frozen for about 26 min and came back intact.
   - The 03:29 stop was a real VM shutdown, most likely a Windows restart (Windows Update often restarts around 3 AM, outside active hours) or WSL shutting down after its last session closed. Windows Update history or Event Viewer around 03:29 would tell.
   - So, for overnight runs:
     - set Windows "active hours" to cover the run (or pause updates);
     - keep a WSL session open (VS Code or a terminal);
     - keep the PC awake, so the run keeps going rather than freezing.
6. **Kinetics** (D-012): still open, waiting on your thoughts.
