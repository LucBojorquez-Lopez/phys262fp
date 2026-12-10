# Decision board

Decisions we made and why, for reference. Newest at the top.
Each entry records who decided. "Ising Agent (default)" means I picked a sensible default that Luc can overturn.

---

## D-028: Budding demonstration
- **Date:** 2026-12-08, 20:30 to 21:35
- **Luc:** added five papers and proposed modelling budding — curvature accumulating per G-G bond until closure, with a membrane bending penalty (kappa). Asked what I think, how to do it, and what is genuinely new.
- **Luc's choices (AskUserQuestion):** triangular lattice (z = 6); per-cluster parametric model; grand canonical with the species ratio held near 1:20; **scope = demonstration only** (no parameter scans).
- **Corrections I made to the proposal, with reasons** (all in `paper_notes_2026-12-08.md`):
  - solid angle is **per site, not per bond** — the angle a patch subtends is exactly its area over R^2; a bond count undercounts precisely at the rim, which is the part that matters;
  - the Helfrich energy of a cap held at its preferred radius is **linear in area**, so kappa only shifts the chemical potential and **cannot by itself make a barrier** (for a closed shell it is 8*pi*kappa, independent of radius). A quadratic cost belongs to the *mismatch* between adopted and preferred curvature, which this tier does not model. So kappa does not appear in the demonstration at all, deliberately;
  - the barrier is **entirely in the rim**, whose length peaks at half coverage — and the rim is exactly what our wetting rule already characterises, so the flat catalogue feeds straight in;
  - **closure at 4*pi contradicts the data** (reported coverage 40-67% with a permanent gap, bracketing the hemisphere), so arrest should be a result, not a stopping rule;
  - fission is a change of topology and is outside any flat-lattice model; said so rather than fudged.
- **Code (mine, uncommitted):**
  - `full_simulator.py`: `lattice="triangular"` (6 neighbours, 3N bonds, hexagonal cells), `LATTICES` map recording which lattices are bipartite. **The even-distance-swap guard now fires only for bipartite lattices** — the triangular lattice contains triangles, so that restriction does not apply to it; this was a real correctness issue.
  - `test_full_simulator.py`: `test_triangular_geometry` and `test_triangular_exact_canonical` (4x4 triangular vs exact enumeration over 240 240 arrangements, all three move mixes, worst |z| = 0.72; also checks the bipartite guard both ways). All five suites pass: 17 / 7 / 5 / 7 / 9.
  - `budding_demo.py` and `budding_figure.py` (new). Constants at the top of the demo; caveats listed at the bottom of it.
- **Results** (`output/budding_demo_2026-12-08/`, 6000 sweeps, one seed): 47 buds released against a control that condenses into one blob filling the box (5.9 shells); release coverage mean 0.56; **P depleted 16x in the buds** (0.003 vs 0.048 imposed). Panel (c) shows the critical size moving into the reported 40-67% band as the driving force falls.
- **Status:** DONE and shown to Luc. Not a scan, not averaged, single seed.

## D-027: Local swaps only (our engine, square lattice)
- **Date:** 2026-12-08, 19:5x to 19:44
- **Luc:** "Can we run it with ours, at 100% local swapping?"
- **My defaults (Ising Agent; reversible):**
  - "it" taken as the run just compared, i.e. our engine on the square lattice at the 80 points of D-024 (offer the honeycomb too);
  - p_local_swap 1.0 (nearest neighbours, swap_d 1..1), p_nonlocal_swap 0; otherwise as D-026 (45 000 + 10 000 sweeps, 64×64, 14 workers);
  - `jeremy_case.py --p-local` (new option; the default keeps the 50/50 runs' ids, checked).
- **Expectation:** same equilibrium (the exact 4×4 test already covers local-only moves), much slower coarsening (diffusion), so more drifting runs and more interface at T 0.335.
- **Status:** ran 19:44–19:48, 80/80 ok; comparison in `output/our_square_local_2026-12-08/comparison/` (`traces_three_move_sets.png`, `ternary_square_local_T*.png`, `energy_local_vs_mixed.png`).
- **Result:** same states but far slower coarsening.
  - Drift |z| > 3: 22/40 at T 0.335 and 14/40 at T 0.5 (vs 1 and 3 for 50/50).
  - Dense/empty boundary per site: 2.7× (T 0.335) and 1.5× (T 0.5) that of 50/50.
  - Energy higher at 36/40 and 35/40 points (median +0.039 and +0.026 per site, up to +0.26 on the P–E edge, where P blocks freeze); never meaningfully lower.
  - Traces: 50/50 and Jeremy's settle in about 2 000 sweeps; local-only is still falling at 55 000.
  - Pictures: labyrinths and small droplets. Near the vacancy corner every small P droplet carries a G coat.

## D-026: A square-lattice option in our engine, to check it against Jeremy's
- **Date:** 2026-12-08, 19:30 to 19:50
- **Luc (19:3x):** "I wanted to run it using our simulation, at those parameters, just to make sure that ours and Jeremy's agrees". Then: "the honeycomb from before, that was run using our engine, right?" Yes: every honeycomb run used `full_simulator.py`; only D-025 used Jeremy's engine.
- **Code changes (mine; uncommitted, for Luc's review; reversible):**
  - `full_simulator.py`: `Params.lattice = "honeycomb"` (or `"square"`); `build_lattice(n_rows, n_cols, kind)`, with the honeycomb branch unchanged and a new `_build_square` (neighbours (r±1, c), (r, c±1); bonds to the next row and the next column). The three neighbour loops in the numba kernels (`delta_flip`, `delta_swap`, `_bfs`) go over `nbr.shape[1]` instead of 3. `validate()` checks the lattice name and requires n_cols ≥ 4 on the square lattice. Docstring updated;
  - `sweep.py`: `_identity()` leaves `lattice` out of run ids and seeds while it is `"honeycomb"`, so every earlier run keeps its id and seed. `lattice` is a text column in `load_summary`, and summaries written before the field read as honeycomb;
  - `observables.py`: `run_observables` builds the run's own lattice (missing field = honeycomb). `analyze_overnight.py` is unchanged and stays honeycomb-only (its gallery layout assumes the honeycomb);
  - `jeremy_case.py --lattice square`.
- **Tests:**
  - new: `test_square_geometry`, `test_square_energy_changes`, `test_square_exact_canonical` (4×4 square vs exact enumeration, including V_GP −1.25 / V_PP −2 at T 0.5), `test_ids_unchanged_by_lattice_field`, `test_old_summary_without_lattice_column`;
  - all suites pass from scratch: full_simulator 15, sweep 7, observables 5, analyze_overnight 7, outcomes 9. The first sweep run failed on `load_summary` with the new text column; fixed.
- **Checks:**
  - an existing honeycomb run (ef5e12fdc478) re-runs bit-identical (energy, final state, snapshots) with the same id;
  - the honeycomb job ids of `jeremy_case.py` equal the 80 files on disk;
  - exact enumeration, 4×4 square, 4 G / 4 P / 8 E, T 0.5, your couplings: exact ⟨E⟩ −15.414. Jeremy's engine gives −15.423 ± 0.011 and −15.413 ± 0.009; ours gives −15.410 ± 0.009 (nonlocal only) and −15.423 ± 0.015 (50/50). All |z| < 1.
- **Runs:** our engine, square lattice, the 80 points of D-024 (`output/our_square_case_2026-12-08/`, 14 workers): FINISHED 19:35–19:39, 80/80 ok. Comparison script `$SCR/square_case/compare_engines.py`; outputs in `comparison/`.
- **Result: the engines agree.**
  - Energy per site (last 10 000 sweeps): median |Δ| 0.0004 at both T, median Δ about 0; every point on y = x; better than 0.001 without vacancies.
  - The largest gaps (up to 0.015) come from different stripe/droplet shapes, checked in pictures; neither engine is lower more often.
  - Same measures: P–G mixing 0.54 vs 0.53 (T 0.335) and 0.74 vs 0.74 (T 0.5); G skin 2.06 vs 2.07 and 1.81 vs 1.82.
  - Same nested states: E bubbles lined with G in P liquid; at x_E 0.78 a P droplet coated by G in vacancy (Jeremy's A-in-B onion), found by both engines.

## D-025: The same case on the square lattice
- **Date:** 2026-12-08, 19:18 to 19:26
- **Luc:** "can we run both of those temperatures and same interaction energies, but on the square lattice?"
- **My defaults (Ising Agent; each reversible, constants at the top of `luc/full_simulator/square_case.py`):**
  - **engine:** Jeremy's `jeremy/abv_mc.py`, imported and run unmodified (`run_simulation`). Our simulator is honeycomb-only: its numba kernels loop over 3 neighbours, and a lattice field in Params would change every run id and seed. Changing committed core code for this did not seem worth it. Nothing is written into `jeremy/`: numba cache in scratch, no bytecode; checked with git status;
  - **mapping:** his A = P (eAA 2), B = G (eBB 1), vacancy = E, eAB 1.25; T needs no conversion. Checked by recomputing his final energies with our couplings: they match exactly, with all three species present;
  - **matched to our honeycomb runs:** same 40 compositions and T 0.5 / 0.335; L 64 (4096 sites; Jeremy uses 128); 55 000 sweeps, with the drift test on the last 10 000 and energy kept every 20 sweeps;
  - **the one difference:** his moves are nonlocal swaps only. Ours are 50/50 local/nonlocal; same equilibrium, different speed;
  - 14 workers, nice 10; output `output/square_case_2026-12-08/`.
- **Status:** rehearsal passed (Jeremy's `test_delta_U`, counts, energies); launched 19:26, FINISHED 19:33, 80/80. Luc then said he meant OUR engine on the square lattice (D-026). This run is kept as the reference half of that comparison.

## D-024: Jeremy's ABv case on our honeycomb
- **Date:** 2026-12-08, 19:00 to 19:15
- **Luc:** asked for "the images for the cases ran of T ~ 0.5, VGG = -1, VPP = -2, VPG ~ -1.25, everything else with empty is 0; at different densities". These are Jeremy's square-lattice scans, and the only stored images use V_GP = −1 (run log, 19:00). I offered honeycomb runs; **Luc: "Yes, run both temperatures on our honeycomb"**, then **"launch it on 14 workers"**.
- **My defaults (Ising Agent; each reversible, constants at the top of `luc/full_simulator/jeremy_case.py`):**
  - V_GG −1, V_PP −2, V_GP −1.25, couplings with E zero. Jeremy's A = our P, B = G, vacancy = E;
  - Jeremy's 40 compositions (checked identical to `abv_ternary.all_compositions()`);
  - T 0.5 as given, and 0.335, the same fraction of T_c: the honeycomb T_c is 0.669 × the square-lattice one;
  - our standard 64×64 honeycomb and the long protocol (45 000 + 10 000 sweeps, 50/50 local/nonlocal swaps). Jeremy used L 128, nonlocal swaps only, 25 000 sweeps;
  - output `output/jeremy_case_2026-12-08/`; figures by `$SCR/jeremy_case/analyse_jeremy_case.py`.
- **Status:** launched 19:11 on 6 workers. At Luc's request I stopped it at 19:13 after 12 runs (finished runs are kept) and relaunched the remaining 68 on 14 workers: FINISHED 19:16:33, 80/80 ok. Results in the run log (Dec 8, 19:16–19:30); figures `output/jeremy_case_2026-12-08/analysis/ternary_T0.5.png` and `ternary_T0.335.png`.

## D-023: Onion runs at unequal amounts
- **Date:** 2026-12-08, 17:00 to 17:15
- **Luc:** asked whether the "wetting type" was reproduced, meaning one species entirely inside a second, with that pair inside the third. The nesting check found 2 closed onions and 99 striped ones (D-022, run log). I offered runs at unequal amounts; **Luc: "Yes, set them up!"**
- **My defaults (Ising Agent; each reversible, constants at the top of `luc/full_simulator/onion_runs.py`):**
  - core P, shell E, matrix G. E coats G|P when ε_GP ≥ ε_GE + ε_PE, which in this gauge means V_GP ≥ 0;
  - amounts (x_G, x_P): (0.85, 0.05), i.e. P 5%, E 10%, G 85%, so core + shell is 15%, below the ~18% round-vs-stripe estimate; and (0.75, 0.05), i.e. E 20%, so core + shell is 25%, above it (a test of that estimate);
  - V_PP = −1, so ε_GE = ε_PE = 1. V_GP = 0.5, 0, −0.5, so ε_GP = 3, 2, 1: complete wetting, the Antonow equality, partial wetting (the control);
  - T 0.15 and 0.25;
  - protocol of the long runs: 45 000 + 10 000 sweeps, 50/50 local/nonlocal swaps, 64×64;
  - 12 runs on 6 workers at nice 10; output `output/onion_2026-12-08/`. Analysis and figure in `$SCR/onion_runs/analyse_onion_runs.py`, using the nesting test `$SCR/hex/onion.py`.
- **Status:** ran 17:10:39–17:11:38 (59 s), 12/12 ok. Among the 7 runs that pass the drift test, every complete-wetting run is a closed onion (4/4) and no control is (0/3); details in the run log. The 25% runs stayed round (no stripe), so the ~18% round-vs-stripe estimate is only an equilibrium bound; the stronger reason for the rarity at 1:1:1 and 2:2:1 is that core + shell fill at least 60% of the box there, too wide for a round island.

## D-022: Snapshots in the true honeycomb geometry, energy traces, and a finer grid of runs
- **Date:** 2026-12-08, 00:00 to 00:35
- **Luc's questions and choices:**
  - "the lattice is square, no?" No: honeycomb in brick-wall storage; the pictures drew it as square pixels. Luc: "It would be nice to redraw the snapshots as hexagons." I showed four styles (`review/snapshot_styles.png`); **Luc chose the triangles ("it looks the cleanest")**: one triangle per site, each site's own cell, so shared edges are exactly the bonds.
  - "next to every pattern if we could show the energy trace": yes, every run saved its energy every 20 sweeps.
  - Overnight runs: **"Dense grid + long low-T"**, and "You may use 14 cores!".
- **My defaults (Ising Agent; each reversible):**
  - `refine_ranges.py` (new): V_GP and V_PP in steps of 0.25 (117 cells), the 9 old T plus 8 between them (0.175, 0.25, 0.35, 0.475, 0.65, 0.875, 1.2, 1.65), compositions 1:1:1 and 2:2:1 (1:1 left out: solved exactly); old points skipped; same protocol as before. Then the long phase: T 0.15, 0.175, 0.2 at every cell and composition with 45 000 equilibration sweeps, in `canonical_long/`. Output `output/refine_2026-12-08/`; deadline 08:30.
  - Drawing: a style switch in `analyze_overnight._state_image` (triangles by default; "squares" restores the old drawing); pictures keep main.py's orientation (array rows along x), so they are tall: the box is 55.4 × 96 bond lengths.
- **Refine analysis (Luc, Dec 8 10:1x–10:2x):** step 1 (equilibration) done; step 2 approved with the rule **where a point has a long run, use it** (`PREFER_LONG = True` in `$SCR/refine/step2_classify.py`; reversible). Classification itself unchanged (outcomes.py as is); outputs in `output/refine_2026-12-08/analysis/`; catalogue not touched until Luc has seen before/after.
- **Step 3 (Luc, Dec 8 ~11:00, "go ahead with step 3"):** catalogue and dashboard now use the combined data (Dec 4 + Dec 7 + Dec 8, long run preferred). My defaults (reversible): `outcomes.WHERE_MIN_CLEAR = 3` (an outcome's ranges use all its runs, with a note, when fewer than 3 are clear); catalogue patterns reworded where the data no longer supported them (4: "between" needs attraction to both, not a tie; 1: bound 2.14 not 2.0; 8: two broad ✱ rows); crossover ✱ kept as the mechanical rule (now on 2.4 and 3.7 too) with a note that they are broad. Dec 7 outputs kept under `output/outcomes_2026-12-07/`.
- **Nesting check (Luc's question, Dec 8 16:xx; my defaults, constants at the top of `$SCR/hex/onion.py`):** a core is a closed cluster of 30+ sites with 90%+ of its unlike bonds on one species; the shell is every cluster of that species touching it; the region (core + shell + what they enclose) must be 90%+ shell outside the core, and 90%+ of its outgoing bonds must end on a third-species domain. Closed vs stripe is judged on the whole region, not the shell cluster, because one-site wetting layers on the honeycomb are not bond-connected. Result: 2 closed onions, 99 droplets in a band (run log, Dec 8 15:40–16:45).
- **Status:** sweep FINISHED 04:24, all 8100 runs ok. **Drawing and traces DONE 00:58**: galleries and strips (outcomes.py, analyze_overnight.py), dashboard (47 snapshots, traces file, trace chart per snapshot), catalogue section 0.4. Report figures of Dec 4 will use triangles when analyze_overnight is next run.

## D-021: The outcome catalogue as a dashboard page
- **Date:** 2026-12-07, 18:15 to 18:34
- **Request (Luc, 18:15):** "Can you put the outcome catalog on a dashboard page?"
- **What I did:** created a private dashboard page (a Claude artifact of the "Data" type; still empty, visible only to Luc) and wrote an export script in the scratchpad (`dash/export_dashboard.py`, never run). My design defaults are in `dashboard_build_2026-12-07.md`. Paused at 18:30 for compaction (Luc).
- **Luc, 18:34:** "Actually, can you just point me to the figures directly". I took this to mean no dashboard, stopped, and gave him direct links to the figures in `luc/full_simulator/output/outcomes_2026-12-07/analysis/outcomes/`: the overview figures, the 28 per-outcome strips in `rows/`, and the two review sheets in `review/`.
- **Luc, 18:54:** "Okay, can we proceed with the dashboard?" **Resumed.**
- **My defaults (Ising Agent; each can be changed):**
  - the page is a Claude artifact of the dashboard type "Data", private to Luc. Its data are fixed JSON exports with the export script attached to each file; there is no live link to the runs;
  - tabs: Overview | 1:1 | 1:1:1 | 2:2:1 | How to read;
  - one card per outcome: snapshots of the gallery example runs (final configurations re-rendered 4× from the saved states), the A*_X vector (measured and ideal), and the catalogue text (looks like, why, where, notes);
  - charts drawn from the run table, equilibrated runs only, as in the catalogue;
  - nothing personal uploaded: no names, no paths, no `stage_dir`; sentences addressed to Luc are reworded.
- **More defaults (23:40, Ising Agent; each reversible):**
  - the overview states V_GG = −1 for every run and why E clumps although V_EE = 0 (after Luc's question at 23:3x);
  - a runs-per-composition table on the overview; its names open the matching tab;
  - the apart cut (0.5) is printed from the script's one constant wherever the text states it;
  - all six sources are fixed files (no live data); rerunning `export_dashboard.py` and replacing the files updates the page.
- **Status:** page written 23:43 (data, page script and layout). Waiting for the first check, which runs when the page is opened.

## D-020: Outcome gallery for the canonical case
- **Date:** 2026-12-07, 14:40
- **Request (Luc):** document the possible outcomes and their A* and (A*_G, A*_P, A*_E) vectors, with the parameter limits where each happens. Exact T_c values are not needed. Three composition cases: two species 1:1, three species 1:1:1, three species 2:2:1.
- **Luc's choices:**
  - species on the **same footing**: G, P, E are interchangeable labels, and outcomes are described by the three exchange energies ε_ab = 2V_ab − V_aa − V_bb;
  - **new runs at 2:2:1**, with each species in turn as the minority, all 35 couplings × 9 T = 945 runs;
  - **14 workers**.
- **My defaults (reversible):**
  - Launcher `extra_compositions.py`: a new file; overnight grid and protocol unchanged.
  - Output folder `output/outcomes_2026-12-07/`.
  - Deadline 17:00 as a safety stop; the expected finish is about 15:00.
- **Classification conventions (my defaults, named constants in `outcomes.py`):**
  - A pair is **apart** when its contact ratio ρ_ab = n(b|a)/x_b < `APART` = 0.5, i.e. it touches less than half as often as at random. For a 1:1 pair this is exactly A* > 0.5.
  - A species **alternates** when its box-local alternation ≥ `ALT` = 0.5, the maps' threshold.
  - ρ comes from the A*_X vector and the composition: for three species they fix every pair count.
  - The outcome is read from the contact graph plus alternation (`classify`). Roles are M/m at 2:2:1 and s otherwise.
  - ~~Where it happens is described by which pairs act: T < 0.38|ε_ab| (`active_sign`).~~ Replaced (15:20) by observed ε/T ranges in each outcome's own frame; `active_sign` removed.
  - Luc: show him doubtful classifications rather than guess.
- **Revised classification (15:20; my proposals, all named constants in `outcomes.py`, put to Luc as Q1–Q4):**
  - **Q1, criterion:** a species is "ordered against itself" (alternating, dispersed, between) when A*_X ≤ `SELF_AVOID` = 0.5 × its lowest possible value (`ORDER_CRITERION = "self_avoid"`). The outcome is then read off the A*_X vector alone, and at 1:1 "alternating" mirrors "separated" (|A*| ≥ 0.5, both at T = 0.50|ε|). The long-range alternation measure stays as extra information; `ORDER_CRITERION = "alternation"` restores it.
  - **Q2, hub split:** a species touching two others that are apart from each other is "between them" when it avoids itself, else "dissolved in both". The ideal vectors differ: (¼, ¼, −½) vs (½, ½, 0) at 1:1:1.
  - **New outcome "m dispersed in M":** an unequal pair in contact whose minority avoids itself (A*_m at its lowest). It has the same vector as an M·m compound next to excess M; the snapshots show dispersal.
  - **Q3, borderline:** a run is borderline when moving any cut (APART, SELF_AVOID, ALT) by `BORDER` = 0.1 changes its label. Proposal: lighter on the maps, and avoided in gallery picks.
  - **Q4:** rare high-T crossover outcomes ("mixture, X dispersed", "a·b compound, c dissolved"), mostly borderline: keep as their own rows, or fold into "random mixture".
  - **Bug fixed:** M/m roles used a 1e-6 tolerance, but site counts are integers (1638 vs 1639), so 2:2:1 with minority P or G lost its roles. Now `ROLE_TOL` = 0.01.
  - **Ideal vectors:** `ideal_a_star`, the perfect arrangement without interfaces, checked against the hand table.
  - **Where an outcome occurs:** ranges of ε/T in the outcome's own frame (pair a, b; third species c), over non-borderline runs.
- **Luc's answers (15:25), all as proposed:**
  - Q1: the A*_X-vector criterion (`ORDER_CRITERION = "self_avoid"`);
  - Q2: split the hub into "dissolved in both" and "between them";
  - Q3: flag borderline runs (lighter on the maps, avoided in gallery picks);
  - Q4: keep the high-T crossover outcomes as their own rows.
- **Hub rows split by end order (16:15, Luc: "Split by end order").** I found it while writing the catalogue: at 2:2:1 the hub rows held distinct pictures. Of 89 "M, m apart, M between them" runs, only about 25 had P spread evenly (the P-sublattice state). The rest were G·P checkerboard islands with the spare P in E, or the majority compound with the minority's patches lined by P. 18 of 91 "M, m apart, M dissolved in both" runs had the minority isolated inside the hub's islands. Shown to Luc in `analysis/outcomes/review/review_hub_substructures.png`.
  - Cause: for two contact edges only the hub's order was used; every other outcome also uses the other species' order.
  - **Rule** (`HUB_END_ORDER = True` in `outcomes.py`; False restores the old rule): when exactly one end species is ordered, the outcome is named after its relation with the hub (the same `relation()` as for one edge):
    - "a·c compound, c also in b" (kind `compound+also`): ideal a 1:1 compound plus the spare c dispersed in b, A_b = 3 − 3(x_c − x_a)/x_b; nan when x_c ≤ x_a;
    - "a dispersed in c, c also in b" (kind `dispersed+also`): no single ideal (how c splits is free).
  - Effect: 86 runs relabelled (68 between → compound+also, 18 dissolved → dispersed+also), none elsewhere; measured numbers identical; 7 more runs borderline (the ends' cut now matters).
  - 2:2:1 rows now: "m·M compound, M also in M" 54 (8 borderline), "M·M compound, M also in m" 10 (8), "m dispersed in M, M also in M" 18 (14), "M, m apart, M between them" 25 (10), "M, m apart, M dissolved in both" 73 (33). 1:1:1: "a·c compound, c also in b" 2 (2), "c between them" 18 (8).
  - Also added (my defaults): the mean measured vector of each outcome (runs not borderline) in the gallery text and catalogue table (`measured_in_roles`), and vectors listed in the order the outcome's name reads them (`roles_of`).
  - Test: `test_hub_with_ordered_end` (a G·P compound + P dispersed in E lattice, ideal vector exact; a synthetic "dispersed+also" vector; the old rule gives between / dissolved). 7/7 pass.
- **Catalogue doc (16:45):** `luc/claude-mem/outcome_catalogue_2026-12-07.md`. Each outcome has its picture strip, what it looks like and why, ideal and measured vectors in name order, where it occurs (ε/T per role, cells, T) and example runs. Also: patterns across the cases, caveats and files.
  - Checks behind its claims:
    - no pair in contact has ε/T > 2.0 (2133 pairs in 711 clear three-species runs);
    - the 26 attracting pairs found apart all face a competing bond 2–7× stronger;
    - wetting in "all apart": a pair whose ε is at least the sum of the other two has ρ ≤ 0.05 (49 runs);
    - all 33 figure links resolve.
  - Open to Luc (not done):
    - rename "c between them" → "c dispersed in both" when the hub is scarce (the pictures show the hub sprinkled through both phases);
    - copy the figures to a committed folder so they render on GitHub.
- **Status:** done, pending Luc's review.
  - 2:2:1 runs finished 15:03 (945/945).
  - Classifier, figures, catalogue table and tests done; outputs regenerated 16:24 with the hub split.
  - Catalogue doc written 16:45.

## D-019: Day-mode resume of the overnight sweep
- **Date:** 2026-12-04, 10:41
- **Decision:** resume `overnight.py` on the same output folder with `--workers 8 --deadline 18:00`.
  - It continues where it stopped: the rest of B0, then A1, then B1.
  - The 18:00 deadline only stops new runs from starting, so the machine is free by evening even if the sweep is not done. Expected finish at 8 workers: about 4–5 h, so mid-afternoon.
- **Why:** Luc asked to resume in day mode with 8 cores.
  - The earlier runs were stopped by two restarts of the WSL instance (about 03:29, and 10:20–10:39), not by our code.
  - Most likely trigger: the last WSL session ending (VS Code disconnect) or the PC sleeping.
- **How to change:** stop it with `kill -- -$(cat output/overnight_2026-12-04/pid)` (launcher and workers; unfinished runs are redone on the next resume). Restart with another `--workers` or `--deadline`.
- **Decided by:** Luc (resume, 8 cores); Ising Agent (default: the 18:00 deadline).
- **Status:** done (finished 17:32).
  - Paused 14:00 at Luc's request (moving the machine).
  - Resumed 15:21 with Luc's OK ("we may resume with 8 cores"), with the same options: launcher PID 10583, B1 left (4332 runs), ETA about 17:30.
  - The deadline stays at 18:00. If the machine slows the run, the last runs may not start before 18:00; they would wait for the next resume.
  - Paused again at 16:50 at Luc's request (moving). B1 is at 4158/5250.
  - Resumed 17:02 with Luc's OK and the same options (PID 6149). The 1092 runs left should finish about 17:32, before the deadline.
  - **Closed 17:32:43: the sweep finished.** All 18 375 runs ok, 0 errors; the deadline never cut anything off.
  - Correction to "Why" (15:23 finding): PC sleep only freezes the WSL VM, it does not kill it. The 03:29 stop was more likely a Windows restart (Windows Update) or WSL shutting down after its last session closed.

## D-018: Conventions for analysing tonight's sweep (all reversible)
- **Date:** 2026-12-04
- **Decision.** Each choice lives in code as a named constant or function, so it can be changed and the analysis re-run (cached observables make that cheap).
  1. **Observables come from snapshots in the measurement window only** (after `equil_sweeps`): 20 snapshots per run. See `observables.run_observables`.
  2. **Normalized agreement:** A* = (A/3 − Σx²)/(1 − Σx²). It is 0 for random arrangements, 1 when no bond joins different species, and negative for alternation. See `observables.Observer`.
  3. **Structure factor:** the largest value over the two longest wavelengths, k = (2π/Lx, 0) and (0, 2π/Ly). It is normalized by the ideal-slab value sin²(πx)/π². See `Observer.__init__`.
  4. **Alternation measure (revised at 01:50):**
     - **Box-local:** sublattice order measured within 8×8 boxes, minus a shuffled-snapshot baseline, divided by (min(1, 2x) − baseline). Take the largest over species with x ≥ 0.05. See `analyze_overnight.alternation(local=True)`, `MIN_FRACTION`, and `Observer(box=8)`.
     - **Why box-local:** at T = 0.15 the lattice freezes into antiphase domains, which cancel in the global sublattice order. Example at 50:50 G/P: A* = −0.98 (locally perfect) but global order only 0.05–0.47.
     - **Global measure:** kept as `alternation_global`.
     - **Why a separate measure at all:** A* misses alternation when many sites are empty. With x = (0.4, 0.4, 0.2), perfect G/P alternation gives only A* ≈ −0.25.
  5. **Order thresholds:** segregated if A* ≥ 0.5; alternating if the alternation measure ≥ 0.5 (`analyze_overnight.THRESHOLD`). The onset temperature is interpolated linearly to the 0.5 crossing.
  6. **Drift flag:** |z| > 3 between the two halves of the measurement window, using block errors (`observables.drift_z`).
  7. **Grand canonical hysteresis flag:** the three starts end with x_E or x_G differing by more than 0.1 (`analyze_overnight.gc_figures`).
  8. ~~**Validation:** binary edges at 50:50 against T_c = 0.3797·|ε|. The observed value is where the relevant order measure crosses 0.5. This is a rough finite-size check, not a precise estimate of T_c.~~ Superseded by item 11.
  9. **Snapshot mosaics** draw each configuration as an image, one pixel per site in the brick-wall index layout (`_state_image`). One dot per site came out washed out at mosaic size. The half-site honeycomb offsets are not visible at that scale.
  10. **Default mosaic couplings:** `MOSAIC_COUPLINGS` = (V_GP, V_PP) ∈ {(−1.5, −1), (−1, −1), (0, −1), (−0.5, 1), (1, 0)}, chosen to span the behaviours (alternation, identical G/P, segregation, repulsive P–P, repulsive G–P). Any others via `--mosaic V_GP,V_PP ...`.
  11. **Validation against the exact solution (revised 03:00; replaces item 8).**
      - A binary edge at 50:50 is exactly a zero-field honeycomb Ising model with J = ε/4, and there A* equals the Ising nearest-neighbour correlation. That correlation is known exactly for all T: `analyze_overnight.honeycomb_nn_corr`, checked against u(T_c) = 4/(3√3) = 0.7698 and the high- and low-T series.
      - **Consequence:** the A* = 0.5 crossing lies at **1.326 T_c**, not at T_c. A* is a short-range quantity and stays large just above T_c. So the old check (0.5 crossing vs T_c) had a built-in 33% offset.
      - **The check now has two parts:**
        - every binary-edge run's A* against the exact curve (data collapse vs T/T_c, figure `validation_binary_edges.png`);
        - the observed crossing against the exact crossing, both interpolated on the same coarse T grid (`T_cross_obs` vs `T_cross_grid` in the CSV).
  12. **Threshold is adjustable:** `analyze_overnight.py --threshold X` (default 0.5). A non-default value writes its tables and figures to `analysis/threshold_X/`, and the observables cache is reused.
      - X = 0.7698 (`U_C`) makes the A* onset coincide with T_c on the binary edges.
      - I kept 0.5 as the default. Inside the ternary triangle both coexisting phases can be mixtures, so A* may never reach 0.77 even when there is phase separation; 0.5 gives fewer false negatives.
      - **Read the 0.5 maps as "onset of strong short-range order"**, which lies about 1.3× above the transition on the binary edges.
  13. **A third criterion: "segregation of at least one species"** (`seg_species` = max over species with x ≥ 0.05 of the per-species score A*_X = (A_X/3 − x_X)/(1 − x_X); added 03:14).
      - **Why:** A* is exactly the weighted mean of the A*_X (weights x_X(1 − x_X)), and it counts G–P contacts as disagreement. So it misses phase separation when a coexisting phase is itself a mixture.
        - Seen in the data at T = 0.3: with V_GP = V_PP = −1 (G and P interchangeable), a dense G+P slab next to an empty slab reads A* = 0.30–0.61.
        - With V_GP = −1.5, an alternating GP compound next to a vacancy droplet reads A* ≈ 0.
        - `test_species_segregation` reproduces this: A* = 0.47 vs max_X A*_X = 0.95.
      - **Output:** an extra onset map, `canonical_onset_segsp.png`.
      - **A* stays the primary measure**, as Luc's score; the new one is complementary.
      - **Reversible:** drop "T_segsp" from `canonical_figures`.
  14. **Grand canonical figure shows phases, not just A*** (`grand_canonical_phases_T<T>.png`, `gc_phase`, `gc_points`; 03:17). It replaces the A*-only map from 01:58.
      - **Why:** at low T most grand canonical points end nearly pure, where A* is undefined or noise. A letter tells more.
      - **Each (h_G, h_P) cell shows the state of each of the 3 starts:**
        - G, P or E when that species fills more than `PURE_FRACTION` = 95% of sites;
        - "a" alternating (alternation ≥ threshold);
        - "s" two phases share the box (seg_species ≥ threshold);
        - unlabelled: disordered mixture.
      - Disagreeing starts are written as "E/a" and so on.
      - **Colour = mean A*** only where all starts end in the same mixed state. A mean over different states would mislead.
      - **Frame = hysteresis:** the compositions of the starts differ by more than `HYSTERESIS_SPREAD` = 0.1 (as before).
      - **Panel layout as in the canonical maps:** columns V_GP, top row V_PP = −1.
      - **First data check (T = 0.25, V_GP = −2):** "E/a" sits exactly where the T = 0 grand potentials of the empty lattice and the GP compound are equal (h_G = h_P = 3).
  15. **Figure touch-ups and snapshot galleries** (2026-12-07; Luc chose "analysis touch-ups"). The previous version of `analyze_overnight.py` is in git (commit a57af04) and in `<scratch>/before_touchups/`.
      - **Corner letters:** `_triangle(ax, corners=True)` writes small grey G, P, E at the triangle corners in every map panel. Reversible: `corners=False` in `small_multiples`.
      - **Validation figure wording:** "two-species 1:1 mixture" instead of "binary edge" in the panel titles and legend, plus a one-line suptitle explaining the mapping. The file name (`validation_binary_edges.png`) and the CSV's `edge` column are unchanged, so nothing that reads them breaks.
      - **Galleries moved in** from the scratch script (`gallery.py`): `galleries()` writes `gallery_agreement.png`, `gallery_species_segregation.png` and `gallery_picks.csv` to `analysis/`. The selection rules are unchanged and now named constants:
        - `GALLERY_WINDOW` = 0.05: a run qualifies when its run mean is within this of the target;
        - `GALLERY_T_MIN` = 0.2: T = 0.15 is mostly arrested, so it is skipped;
        - `GALLERY_LEVELS_A` and `GALLERY_LEVELS_SEG`: the target values;
        - the drift cut is the analysis' own `DRIFT_Z` = 3 (was a bare 3 in `main`).
        - Generalised from the script: the composition classes and labels no longer assume the 1/6 grid or a 64×64 lattice; the lowest possible A* is computed (`lowest_agreement`) rather than typed in.
      - **Threshold-independent outputs** (mosaics, galleries) are now written only by a default-threshold run. A `--threshold` run used to rewrite the mosaics too, identically.
      - **Deterministic gallery picks:** exact ties (e.g. a fully isolated species reads the same in many runs) go to the smallest |drift z|, then the run_id. Before, file order decided. This changed one panel: per-species gallery, bottom row, target −0.25, now the T = 0.4 run (|z| = 0.04) instead of T = 0.3 (|z| = 0.40).
      - **Observables cache** is rewritten only when new runs were added. Each CSV round trip moved last digits (1e-16 in the tables).
      - **Validation figure, high thresholds:** the "exact crossing" label moves below-right of the crossing when the threshold is above 0.6. At 0.7698 it overlapped the note on the T < T_c runs.
      - **Checks:**
        - mosaics and `gallery_agreement.png` came out byte-identical;
        - onset and validation tables equal to 4e-16;
        - 33 of 34 gallery picks identical, the 34th being the tie above.
      - **`--threshold 0.7698` re-run with all 9 T** (Dec 7). Results are in the report's Caveats.
      - **Test:** `test_gallery_helpers` (the analysis tests are now 7).
- **Decided by:** Ising Agent (default). Luc to review in the morning.
- **Status:** active

## D-017: Post-compaction hook
- **Date:** 2026-12-04
- **Decision:**
  - `.claude/settings.local.json` holds a SessionStart hook (matcher `compact|resume`) that runs `luc/claude-mem/post_compaction_hook.py`. The script prints `compaction_board.md` into the agent's context.
  - The settings file is git-ignored by Luc's global git config.
  - A memory pointer (`overnight-run-2026-12-04`) is the backup.
- **Why:** Luc leaves the session running overnight, with many autocompactions expected. He asked for a compaction board with a post-compaction message.
- **Decided by:** Luc asked for it; mechanism chosen by the Ising Agent (default).
- **Status:** active. Luc may need to open `/hooks` once so the new settings file is loaded.

## D-016: Overnight protocol, as run
- **Date:** 2026-12-04, launched 01:33 EST
- **Decision:**
  - **Grid:**
    - V_GP ∈ {−2, −1.5, −1, −0.5, 0, 0.5, 1}; V_PP ∈ {−1, −0.5, 0, 0.5, 1}. Ranges are exploratory and wider than the draft, because Luc wants to see where order appears and where it doesn't.
    - Canonical: 9 temperatures × 25 compositions.
    - Grand canonical: 4 temperatures × 5×5 values of (h_G, h_P) × 3 starts.
  - **Size:** 18 375 runs on a 64×64 lattice, run coarse-first in 4 passes with a deadline of 08:20.
  - **Observables:** computed afterwards from snapshots (every 500 sweeps), not inside the simulator. That avoided changing tested code at 01:30 and launched the run right away.
- **Decided by:**
  - Luc: the window 01:30–08:30, 64×64, 3 grand canonical starts, the observable list, exploratory ranges.
  - Ising Agent: the exact grid values, post-hoc observables, the pass order.
- **Status:** running. Details in `overnight_protocol.md` and `compaction_board.md`.

## D-015: 14 parallel workers
- **Date:** 2026-12-04
- **Decision:** use at most 14 of the 16 hardware threads, leaving 2 for the system and for the agent's own work. `sweep.DEFAULT_WORKERS` = cpu_count − 2.
- **Decided by:** Luc
- **Status:** active

## D-014: Swaps at distance d
- **Date:** 2026-12-02
- **Decision:**
  - **Partners:** local swaps pick a partner uniformly among the sites at graph distance `swap_d_min`…`swap_d_max` (bonds on the shortest path). (1, 1) = nearest neighbours (default, bit-identical to before), (d, d) = exactly d, (1, d) = within d. The partner table is CSR, built by BFS.
  - **Proposal:** symmetric, because the partner sets are geometric and the relation is symmetric, so no Hastings correction is needed.
  - **Guards:** `validate()` refuses canonical runs whose only swaps are at one even distance (bipartite lattice: the sublattice compositions freeze). `run()` refuses any canonical run whose swap graph is disconnected; example: 4×2 with exactly-3 swaps splits into 4 pieces.
  - **Distance measure:** graph distance, not Euclidean.
- **Why:** Luc asked for swaps at distance d. Graph distance matches "d hops" for kinetics.
- **Decided by:** Luc (the feature); Ising Agent (default) for graph distance and the min/max interface. Euclidean distance would be easy to add.
- **Status:** active

## D-013: Parallel sweep design (`luc/full_simulator/sweep.py`)
- **Date:** 2026-12-02
- **Decision:**
  - **Workers:** a process pool, 13 workers by default. Measured 9.0× one worker; 16 gives no more.
  - **Inputs:** `grid` with joint axes; `ternary_grid` for compositions.
  - **Replicas:** several per point, for error bars and kinetics.
  - **Seeds:** derived from (parameters without the seed, base seed, replica). Results are independent of job order and worker count; parallel runs are bit-identical to serial ones.
  - **Output files:** every run is saved in the worker as `runs/<id>.npz` + `.json`; one row per run goes into `summary.csv`.
  - **Resuming:** finished runs are skipped on a re-run; failed runs are retried, and errors are recorded rather than raised.
- **Why:** Scanning the 5-parameter space needs hundreds of runs. Long sweeps must survive interruptions, and every result must be reproducible.
- **Decided by:** Luc asked for parallel sweeps; design by the Ising Agent (default).
- **Status:** active

## D-012: The project covers both equilibrium and kinetics
- **Date:** 2026-12-02
- **Decision:**
  - **Equilibrium runs** may use any valid move mix, non-local swaps included.
  - **Kinetic runs** use local moves only (flips + local swaps) and read sweeps as time. Results are averaged over replicas.
  - **Still to decide:** the rate model and the time unit (T-007). Luc is thinking about how kinetics can be recovered at all.
- **Decided by:** Luc
- **Status:** active; kinetics details pending

## D-011: How the samplers are tested
- **Date:** 2026-12-02
- **Decision:** Monte Carlo is compared against exact enumeration over every configuration of tiny periodic lattices, for every move mix in both ensembles.
  - Averages: z-scores from block averages, |z| < 4.
  - Per-configuration probabilities: on lattices with ≤ 10 000 states, batch-means z-scores for the most likely configurations (up to 100 of them, covering up to 90 % of the probability). Requires max |z| < 4.5 and rms z < 1.6.
- **Why:** The first version compared the MC histogram's total-variation distance with that of independent samples. That fails for correct but slowly mixing chains. Case found: τ ≈ 29 sweeps with two degenerate ordered ground states; the ratio dropped to 1.1 with thinning. Batch-means errors stay valid under autocorrelation.
- **Decided by:** Ising Agent (default)
- **Status:** active

## D-010: `luc/.gitignore` for caches and demo output
- **Date:** 2026-12-02
- **Decision:** `luc/.gitignore` ignores `__pycache__/`, `*.pyc`, `.pytest_cache/` and `full_simulator/output/`. It only applies inside `luc/`.
- **Why:** Running the code writes Python and numba caches next to the sources, and Luc commits the whole folder.
- **Decided by:** Ising Agent (default). Luc can delete it.
- **Status:** active

## D-009: Full simulator: location, interface, observables
- **Date:** 2026-12-02
- **Decision:**
  - **Location:** the code lives in `luc/full_simulator/`.
  - **Input:** it takes the 5 standard parameters of D-008 directly. Grand canonical: V_GP, V_PP, h_G, h_P, T. Canonical: V_GP, V_PP, x_G, x_P, T. V_GG = −1 is the energy unit; it is exposed as a parameter but defaults to −1.
  - **Observables:**
    - energy
    - species counts
    - acceptance per move type
    - snapshots
    - local-composition (box) histograms
  - **Moves:** flips, local swaps and non-local swaps, each with its own probability, so both equilibrium and kinetics-style runs are possible.
- **Decided by:** Luc (location, interface, observables); Ising Agent (default) for the move toggles
- **Status:** active

## D-008: Five independent parameters; standard parameter convention
- **Date:** 2026-12-02
- **Decision:** On the periodic honeycomb, only 5 combinations of parameters matter in either ensemble.
  - Grand canonical: 10 parameters (6 bond energies V, 3 site energies h, T), minus 3 f-shifts, minus 1 constant offset (set one h to 0), minus 1 energy unit (set one remaining entry to ±1), leaves 5.
  - Canonical: the same count, with 2 compositions in place of the 2 chemical potentials.
- **Convention:**
  - Set V_GE = V_PE = V_EE = 0 and h_E = 0, and use |V_GG| = 1 as the energy unit.
  - Free knobs: V_GP, V_PP, h_G, h_P, T (grand canonical); V_GP, V_PP, x_G, x_P, T (canonical).
  - Not every set of three entries can be zeroed. For example, the three protein–protein bonds cannot all be zeroed together.
- **Details:** `note_parameter_redundancy.md`
- **Decided by:** Luc (the counting); Ising Agent (default) for the specific entries and unit. Luc can change these.
- **Status:** active

## D-007: One unified simulator for both ensembles
- **Date:** 2026-12-02
- **Decision:** A single Metropolis–Hastings program covers both cases:
  - Lattice: periodic 2D honeycomb, 3 species.
  - Energies: arbitrary symmetric pair energies V (3×3) and site energies h (3).
  - Moves: local neighbour swaps, which conserve particle numbers, and "trit flips" (single-site state changes), which don't.
  - Canonical = flips off. Grand canonical = flips on. Parameters a case doesn't use are set to 0 or ignored.
- **Why:** Both cases share one code path; only the move set and the relevant parameters differ.
- **Decided by:** Luc
- **Status:** active. Still open, waiting on Luc: non-local swaps, parametrization (raw V, h or invariants), observables, file location.

## D-006: Teammates own the fixes in their own files
- **Date:** 2026-12-02
- **Decision:** Jeremy restores the broken TIFFs and pushes the code that generated them. Irenka fixes the ΔE/T energy-trace bug in `latticemodel.py`. We don't touch either.
- **Decided by:** Luc
- **Status:** active (tracked in `longterm_board.md`)

## D-005: `luc/claude-mem/` will be committed
- **Date:** 2026-12-02
- **Decision:** The folder goes into the shared repo; Luc will prepare a commit later.
- **Decided by:** Luc
- **Status:** done. Luc committed `luc/` in `d5b16f3` ("ok pushing").

## D-004: Project scope
- **Date:** 2026-12-02
- **Decision:**
  - The system: three species (Gag, Gag-Pol, empty) with arbitrary interactions, on a 2D honeycomb lattice with periodic boundaries.
  - Two cases, both sampled with MH:
    - Grand canonical: particle numbers free.
    - Canonical: composition fixed.
- **Luc's parameter counting:**
  - Grand canonical: 6 pair + 3 site energies. Set h_empty = 0 and h_GagPol = 1, leaving 7 energies + T.
  - Canonical: set V_00 = 0 and V_0P = 1. The remaining interactions, 2 densities and T are free.
- **Open point, raised by the Ising Agent 2026-12-02:**
  - Uniform coordination (z = 3) adds 3 gauge redundancies, (V_ab, h_a) → (V_ab + f_a + f_b, h_a − 3 f_a). In both ensembles the physics then depends on exactly 5 dimensionless parameters (see `memory.md`).
  - h_P = 1 and V_0P = 1 are gauge choices, so they don't fix the energy unit.
  - Resolved 2026-12-02: Luc agreed; see D-008.
- **Decided by:** Luc
- **Status:** active

## D-003: Test and verification runs never write into the repo
- **Date:** 2026-12-02
- **Decision:** Run everything from a scratch directory, with `PYTHONDONTWRITEBYTECODE=1` and `NUMBA_CACHE_DIR` pointed at scratch. Never call `abv_mc.main()` from the repo, because it writes `export/`.
- **Why:** The repo has no `.gitignore`, and Luc commits. Caches or outputs could slip into a commit.
- **Decided by:** Ising Agent (default)
- **Status:** active

## D-002: Board format and location
- **Date:** 2026-12-02
- **Decision:** Plain Markdown files in `luc/claude-mem/`: `memory.md`, `working_board.md`, `decision_board.md`, `longterm_board.md`, plus `repo_summary.md`.
- **Why:** Readable in the editor and on GitHub; easy to diff.
- **Decided by:** Ising Agent (default); folder chosen by Luc
- **Status:** active

## D-001: Ground rules
- **Date:** 2026-12-02
- **Decision:** (1) Luc commits and pushes everything. (2) Changes to existing code not written by us go to Luc for review first. (3) The agent asks as many questions as it needs. (4) No rush: verify code works; do slow work efficiently. (5) The agent keeps memory and boards in `luc/claude-mem/`. The agent is called the Ising Agent.
- **Decided by:** Luc
- **Status:** active
