# Decision board

Decisions we made and why, for reference. Newest at the top.
Each entry records who decided. "Ising Agent (default)" means I picked a sensible default that Luc can overturn.

---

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
