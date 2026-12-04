# Decision board

Decisions we made and why, for reference. Newest at the top.
Each entry records who decided. "Ising Agent (default)" means I picked a sensible default that Luc can overturn.

---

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
