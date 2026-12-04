# Ising Agent: memory

My persistent notes for this repo. Written mainly for me; Luc can read it.
Last updated: 2026-12-02

## Files in this folder

| File | What it holds | Reader |
|---|---|---|
| `memory.md` | Facts, conventions, gotchas, physics notes | Ising Agent |
| `working_board.md` | Short list of what is in progress now | Ising Agent; Luc can read |
| `decision_board.md` | Decisions and their reasons | both |
| `longterm_board.md` | Tasks pushed to another day | both |
| `repo_summary.md` | Detailed summary of what the repo implements | both |
| `note_parameter_redundancy.md` | Which energy parameters matter (5 in both ensembles); standard convention (D-008); worked examples | both, plus teammates |

## Ground rules (set by Luc, 2026-12-02)

1. Luc commits and pushes everything. I never run `git commit` or `git push`.
2. Changes to existing code not written by us (Luc + Ising Agent) go to Luc for review first. I propose the diff; I don't apply it.
3. I ask as many questions as I need to understand a task.
4. We are not rushed. Verify that code works as intended; do time-consuming work the most efficient way.
5. I keep this folder up to date.

A second agent might join later (unlikely). If so, coordinate through these boards.

## Project goal (from Luc, 2026-12-02)

- **System:** three species (Gag, Gag-Pol, empty) with arbitrary interactions, on a 2D **honeycomb** lattice with **periodic** boundaries.
- **Ensembles:** grand canonical (particle numbers free) and canonical (fixed composition).
- **Code:** one MH program. Local neighbour swaps plus trit flips; switching flips off gives the canonical case (D-007).
- **Ownership of fixes:**
  - Jeremy owns the TIFF fix and pushing his generating code.
  - Irenka owns the ΔE/T bug.
  - `luc/claude-mem/` will be committed by Luc later.

## Our code: `luc/full_simulator/` (built 2026-12-02)

- **Files:** `full_simulator.py` (Params, lattice, numba kernels, run/save/load), `plotting.py`, `test_full_simulator.py`, `demo.py`, `README.md`.
- **States:** 0 = G, 1 = P, 2 = E (Irenka's order).
- **Lattice:** brick-wall honeycomb, periodic. `n_rows` must be even and ≥ 4; `n_cols` even and ≥ 2.
- **Inputs:** the 5 standard parameters (D-008/D-009). V_GG = −1 is exposed as a parameter but is the unit.
- **Moves:** flip, local swap and nonlocal swap, picked with probabilities p_flip, p_local_swap, p_nonlocal_swap. One sweep = N attempts.
- **Ensemble guards:** canonical requires p_flip = 0; grand canonical requires p_flip > 0.
- **Tests:** 9 tests, about 37 s, `python test_full_simulator.py` or pytest. All passed on 2026-12-02. pytest prints about 14 pyparsing deprecation warnings from matplotlib internals; they are harmless.
- **Speed:** about 110–160 ns per attempted move, 2 ms per sweep at 128×128. That is roughly 1.7× faster per move than `abv_mc.py`.
- **Gotcha:** don't judge MC histograms against an independent-sample baseline. Slow-mixing chains fail that baseline even when the sampler is correct (D-011).
- **Distance-d swaps (D-014):**
  - Parameters `swap_d_min`, `swap_d_max` (graph distance); kernel signature `mc_sweeps(s, nbr, part_ptr, part_idx, V, h, beta, ...)`.
  - Helpers: `swap_partner_table(nbr, dmin, dmax)`, `n_components(ptr, idx)`.
  - Shell d has 3d sites until it wraps around the torus.
  - Even single distances are non-ergodic in canonical runs (bipartite lattice).
  - Speed: 120–275 ns/attempt depending on range.
- **Tests:** 12 in `test_full_simulator.py` + 4 in `test_sweep.py`, about 46 s total under pytest.
- **`luc/` is tracked in git** since Luc's commit `d5b16f3`, so `git status` now shows our edits as ` M`.
- **Per-run observables:** `run()` also returns `heat_capacity` = N·Var(E/N)/T² and `composition_fluct` = N·Var(x_a) (added 2026-12-02 for scans).
- **`sweep.py` (D-013):**
  - Functions: `grid(base, {field: values, (f1, f2): [(v1, v2), ...]})`, `ternary_grid(1/n)`, `run_sweep(jobs, out_dir, replicas, n_workers)`, `load_summary`, `load_run`.
  - Output: `runs/<id>.npz` + `.json` per run, and `summary.csv`.
  - Resumable; seeds come from parameters, base seed and replica.
  - Speed: 13 workers give about 77 M attempted moves/s (9×).
  - Tests: `test_sweep.py` (4 tests, about 3 s).

## Repo facts

- Remote: `github.com/LucBojorquez-Lopez/phys262fp`, branch `main` only. README: "Stat Mech final project!". MIT license.
- Who wrote what (as of commit `f62ac21`):
  - `abv_mc.py`: Jeremy Shen (`c336b6d`, 2026-11-29)
  - `latticemodel.py`, `main.py`: IrenkaSD (`1e67b60`, 2026-11-30)
  - `phase_diagram_animations/*.tif`: Jeremy (`9b38096` upload; renamed in `47c25f2`, `f62ac21`)
  - `README.md`, `LICENSE`: Luc (`2435b0f`)
  - So none of the existing code is ours, and rule 2 applies to all of it.
- **The two TIFFs at HEAD are broken.** Each is a 2-byte file holding only `\r\n`; the GitHub web-UI rename replaced the binaries. The real stacks (15 frames each, RGB, about 3000×2780 px) are recoverable with `git show 9b38096:stack_box_phase_diagram_8x8_binned.tif` and `git show 9b38096:stack_snapshot_phase_diagram.tif`.
- The code that made the TIFFs (a 25-composition sweep at L=128, 25000 sweeps, ε=(2,1,1), plus the ternary-diagram plotting) is **not in the repo**. The committed `abv_mc.py` sweeps 4 compositions at 20000 sweeps.
- No `.gitignore`. Running the code creates `__pycache__/` and numba cache files next to the scripts, `export/` (from `abv_mc.py`), and `plot.png` in the current directory (from `main.py`).

## How I run code without touching the repo

- Run from a scratch cwd. Set `PYTHONDONTWRITEBYTECODE=1` and `NUMBA_CACHE_DIR=<scratch>/numba_cache`. Import the repo modules through `sys.path`.
- Never import `main.py`: it runs the simulation at import time and calls `plt.show()`.
- Calling `abv_mc.main()` writes to `<repo>/export/`. Call `run_simulation` / `run_job` directly instead, or copy the script to scratch.

## Environment

- WSL2, 16 logical CPUs, 7.4 GiB RAM. `abv_mc.N_WORKERS` therefore = 13.
- conda env `pchenps`, Python 3.11.14. numba 0.64.0 and llvmlite 0.46 come from the env. numpy 2.3.1, matplotlib 3.10.3, scipy 1.16.0 and PIL 11.3 come from `~/.local`, i.e. user site-packages that shadow the env.
- No `ffmpeg`, so `make_movie` falls back to GIF. No `tifffile`/`imageio`; PIL reads the multi-frame TIFFs fine.

## Verification status (2026-12-02; details in `repo_summary.md`)

- `abv_mc.py`:
  - `test_delta_U` passes.
  - `mc_sweep` matches exact enumeration (4×4 torus, 900 900 configs, 9 (ε, T) cases, worst |z| = 2.2).
  - 3.5 ms/sweep at L=128. 13 workers give 2585 sweeps/s (8.4× one worker); 16 workers give no gain.
  - The full default sweep takes about 55 min on this laptop.
- `latticemodel.py`:
  - Geometry is a correct honeycomb, and `contacts()` lists each bond once.
  - `switchingpenalty` = ΔE/T exactly.
  - Sampler matches exact enumeration (4×4 open patch, 360 360 configs).
  - **Bug:** `simulationstep` accumulates ΔE/T, so the energy trace is wrong for T ≠ 1. Not fixed; needs Luc's review.
  - About 45 µs per attempt, roughly 200× slower than `abv_mc.py`.
- `main.py` runs in about 18 s at L=50. At T=1 the ordered block dissolves, and after 99 sweeps the energy is still rising.

## Physics notes

- **BEG form of `abv_mc.py`** (S = +1 A, −1 B, 0 vacancy):
  - J = (ε_AA + ε_BB − 2ε_AB)/4
  - K = (ε_AA + ε_BB + 2ε_AB)/4
  - C = (ε_AA − ε_BB)/4
- **Gauge invariants.** Take H = Σ_bonds V_{s_i s_j} + Σ_i h_{s_i} with uniform coordination z (periodic lattice, z = 3 for the honeycomb).
  - The map (V_ab, h_a) → (V_ab + f_a + f_b, h_a − z f_a) leaves H unchanged (3 directions). Shifting all h_a by a constant changes H only by a constant.
  - Invariant couplings: ε_αβ = −(V_αβ − V_α0 − V_0β + V_00) for α, β ∈ {G, P}.
  - Invariant fields: μ_α = −[h_α − h_0 + z(V_α0 − V_00)].
  - Then H = −Σ_bonds ε_αβ n_α n_β − Σ_i μ_α n_α + const.
  - Parameter count: grand canonical = (3 ε, 2 μ, T) and canonical = (3 ε, 2 x, T). In both, the overall scale is redundant, leaving **5 dimensionless parameters**.
  - Clean gauge choice: set all empty-involving bonds to 0 and h_0 = 0 (Jeremy's convention).
  - Irenka's `main.py` V gives ε = (2,2,2). Her edge penalty 0.5 = +1 to every ε, plus a μ shift of −1.5 in the grand canonical case.
  - The two ensembles are Legendre duals; use them to cross-check each other.
- **Binary-edge T_c at 50:50** (exact Ising, J = ε/4):
  - square lattice: 0.567 ε
  - honeycomb: 0.380 ε, so 0.76 for `main.py`
  - A–B demixing uses ε_mix = ε_AA + ε_BB − 2ε_AB; if it is negative, the result is checkerboard ordering instead.
- **Jeremy's TIFF sweep** uses ε=(2,1,1): A–v T_c ≈ 1.13, B–v and A–B ≈ 0.57. The images agree with these values.
- **Low-T runs (T ≲ 0.3) don't equilibrate** in 2×10⁴ sweeps (arrested coarsening).
- **Pilots on our honeycomb model (2026-12-04, 64×64, 30k sweeps):**
  - Canonical G–E binary at 50:50, T = 0.25: local swaps alone are still coarsening (E/N per quarter −0.633 → −0.679). Local + non-local swaps plateau within about 15k sweeps (normalized agreement 0.95).
  - GC at exact coexistence (h_G = 1.5, T = 0.3): the dilute and dense starts stay at 0.016 and 0.984 for 30k sweeps, i.e. hysteresis. Off coexistence by ±0.1 in h, both starts converge.
  - So: use two starts to bracket coexistence.
- **Luc's agreement score** is 3 × the fraction of like bonds, i.e. like-pair short-range order (Warren–Cowley). Raw values depend strongly on composition: the random-mixing value is 3Σx². Normalized: A* = (A/3 − Σx²)/(1 − Σx²). Demos: phase separated 0.91, mixed GC 0.03, nearly pure phase about 0.2.
- **Learned overnight (2026-12-04), from the A0 data and exact theory:**
  - **Exact reference:** on a binary edge at 50:50, A* equals the honeycomb Ising nearest-neighbour correlation u(K), K = |ε|/(4T).
    - u(K_c) = 4/(3√3) = 0.7698.
    - u = 0.5 at T = 1.326 T_c, so the "A* ≥ 0.5" onset is about 1.33 T_c on the edges.
    - Code: `analyze_overnight.honeycomb_nn_corr`. The simulator matches it to ≤ 0.009 above 1.2 T_c.
  - **A* is exactly the x(1−x)-weighted mean of the per-species scores A*_X.** Blind spot: separation into phases that are themselves mixtures (dense G+P vs empty) reads A* of only about 0.3–0.6. `seg_species` = max_X A*_X catches it.
  - **The box-local (8×8) alternation measure crosses 0.5 at about T_c** on the alternating edges.
  - **Canonical equilibration in 15k + 10k sweeps:** drifting share by T is 0.15 → 41%, 0.3 → 13%, 0.55 → 4%, 1.0 → 1%.
  - **Grand canonical check:** the empty lattice and the GP compound show hysteresis exactly where their T = 0 grand potentials are equal (V_GP = −2: −3 + (h_G + h_P)/2 = 0).
