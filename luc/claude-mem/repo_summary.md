# phys262fp: what the repository implements

State of `main` at commit `f62ac21` (2026-12-01). Written by the Ising Agent on 2026-12-02 after reading every file and running checks on all of the code. All checks ran from a scratch directory, and nothing in the repo was changed.

## At a glance

| Path | Author | What it is | State |
|---|---|---|---|
| `abv_mc.py` | Jeremy Shen | A/B/vacancy lattice gas on a periodic square lattice. Numba Metropolis with non-local swaps. Parallel parameter sweep that writes plots and `.npz` data. | Runs. Sampling verified correct against exact enumeration. |
| `latticemodel.py` | IrenkaSD | Three-state model (Gag / Gag-Pol / empty) on an open honeycomb lattice. Nearest-neighbour swap Metropolis in pure Python. | Sampling verified correct. Energy trace is wrong when T ≠ 1. |
| `main.py` | IrenkaSD | Driver for `latticemodel.py`: L = 50, T = 1, 99 sweeps from a striped start. Saves an energy plot and shows an animation. | Runs (about 18 s). |
| `phase_diagram_animations/*.tif` | Jeremy Shen | Ternary phase diagrams, one frame per temperature, for ε = (2,1,1). | **Broken at HEAD** (2-byte files). Intact in commit `9b38096`. |
| `README.md`, `LICENSE` | Luc | One-line README; MIT license. | n/a |

The repo has no `.gitignore`, no dependency list and no separate test suite. `abv_mc.py` tests itself at start-up.
Dependencies: `numpy`, `numba` and `matplotlib` for `abv_mc.py`; `numpy` and `matplotlib` for `latticemodel.py` and `main.py`.

---

## 1. `abv_mc.py`: A/B/vacancy lattice gas on a square lattice

### Model
- Each site stores two Ising variables (t, s) ∈ {±1}²:
  - s = −1 means a vacancy (t is irrelevant)
  - s = +1, t = +1 means A
  - s = +1, t = −1 means B
- Occupations: nA = (1+t)(1+s)/4 and nB = (1−t)(1+s)/4.
- Hamiltonian, with ε > 0 meaning attraction; bonds touching a vacancy cost nothing:
  H = −Σ⟨ij⟩ [ ε_AA nA_i nA_j + ε_BB nB_i nB_j + ε_AB (nA_i nB_j + nB_i nA_j) ]
- L × L square lattice, nearest neighbours (z = 4), periodic boundaries.
- Canonical ensemble: N_A, N_B and N_vac are fixed. Units J = k_B = 1.
- This is the spin-1 Blume–Emery–Griffiths model with S = +1 for A, −1 for B and 0 for a vacancy:
  H = −Σ⟨ij⟩ [ J S_iS_j + K S_i²S_j² + C (S_i²S_j + S_iS_j²) ]
  with J = (ε_AA + ε_BB − 2ε_AB)/4, K = (ε_AA + ε_BB + 2ε_AB)/4, C = (ε_AA − ε_BB)/4. Single-site terms are constant at fixed composition.

### Algorithm
- **Move.** Pick two sites uniformly from the whole lattice and swap their full (t, s). This is a non-local Kawasaki exchange. Pairs of the same physical type (including i = j) are skipped but still count as attempts.
- **ΔU.** Computed locally from the bonds around the two sites, without doing the swap. The i–j bond itself is skipped because the swap leaves it unchanged; this also handles neighbours across the periodic boundary.
- **Acceptance.** Metropolis, min(1, e^(−ΔU/T)).
- **Sweep and checks.** One sweep is N = L² attempts. The energy is kept as a running sum and recomputed from scratch every `check_interval` sweeps; the run raises an error if they drift apart by more than 1e-6 relative. Particle numbers are asserted unchanged at the end.
- **Reproducibility.** The initial random lattice uses a numpy Generator seeded with `seed`, and numba's internal RNG is seeded with the same value. A run is therefore reproducible whichever worker process executes it.
- **Dynamics.** Non-local moves give correct equilibrium statistics but no physical dynamics, as the file's docstring says.

### What `python abv_mc.py` does
1. **Self-test.** Runs `test_delta_U` twice, once with the default energies and once with asymmetric (1,2,3). It checks ΔU against full energy differences for random pairs, adjacent pairs, and pairs across the periodic boundary.
2. **Build jobs.** 420 jobs: 15 temperatures (T = 0.1, 0.2, …, 1.5) × 7 energy sets × 4 compositions. Each job is L = 128 with 20 000 sweeps, and gets seed = 10000·i + 100·j + k.
   - Energy sets (ε_AA, ε_BB, ε_AB): (1,1,1), (2,1,1), (3,1,1), (1,2,1), (2,2,1), (3,2,1), (1,1,2)
   - Compositions A:B:vacancy in %: 40:40:20, 33:33:33, 20:20:60, 10:10:80
3. **Run in parallel.** Uses `N_WORKERS = cpu_count − 3` processes (13 on this laptop). Each worker returns only the energy trace, the mean acceptance, and the first and last snapshots.
4. **Per-group output.** When all 15 temperatures of one (energy set, composition) group are done, it writes to `export/eAA{a}_eBB{b}_eAB{c}/xA{..}_xB{..}_xv{..}/`:
   - `final_vs_T.png`: final configuration at every T.
   - `energy.png`, `energy_logx.png`: E/N vs sweep, coloured by T.
   - `energy_vs_T.png`: ⟨E/N⟩ over the second half of each run. The bars are the standard deviation (fluctuation size, not an error bar).
   - `heat_capacity.png`: C/N = N·Var(E/N)/T², from the second half.
   - `data.npz` with keys:
     - `T`
     - `energies`: shape n_T × (n_sweeps+1), values E/N
     - `final_configs`: shape n_T × L × L, with 0 = vacancy, 1 = A, 2 = B
     - `acceptance_mean`, `heat_capacity`, `seeds`
     - `eAA`, `eBB`, `eAB`, `frac_A`, `frac_B`, `L`, `n_sweeps`
   - Optional per-run PNGs (`SAVE_SNAPSHOTS`) and movies (`SAVE_MOVIES`; GIF because ffmpeg isn't installed). Both are off.
5. **Comparison figures** in `export/`:
   - `compare_energy_vs_T.png` and `compare_heat_capacity.png`: 2×2 panels, one per composition, one line per energy set.
   - `compare_snapshots_<composition>.png`: rows are energy sets, columns are temperatures.

### Function map
| Section | Functions | Purpose |
|---|---|---|
| 1 Parameters | `Params`; `TEMPERATURES`, `ENERGY_SETS`, `COMPOSITIONS`; `SAVE_MOVIES`, `SAVE_SNAPSHOTS`, `N_WORKERS`; colours, plot style | Everything a run or the sweep depends on |
| 2 Site/bond | `occupations`, `phys_type`, `bond_energy`, `neighbors` | Projectors, type labels, bond energy, periodic neighbours |
| 3 Energy | `total_energy`, `delta_U` | Full energy (each bond once, via right and down neighbours); local ΔU of a swap |
| 4 Monte Carlo | `seed_numba_rng`, `swap_sites`, `metropolis_accept`, `mc_sweep` | One sweep of N attempted non-local swaps |
| 5 Bookkeeping | `species_counts_from_fractions`, `initialize_lattice`, `count_species`, `physical_config`, `check_energy` | Random start with exact counts; type maps; energy-drift check |
| 6 Test | `test_delta_U` | ΔU vs full recomputation |
| 7 Run | `run_simulation`, `run_job`, `heat_capacity` | One run; trimmed worker result; C/N from fluctuations |
| 8 Plots | `plot_energy`, `plot_energy_vs_T`, `plot_heat_capacity`, `plot_snapshot`, `make_movie`, `plot_final_series`, `plot_compare_vs_T`, `plot_compare_snapshots`, plus label helpers | All figures |
| 9 Main | `energy_dirname`, `composition_dirname`, `make_params`, `save_group`, `main` | Builds jobs, runs them in parallel, writes output |

### Verification (2026-12-02)
- **Built-in test.** `test_delta_U` passes: 326 random pairs and 1279 adjacent pairs, for both energy sets.
- **Exact enumeration.** On a 4×4 periodic lattice with N_A = N_B = 4 and N_vac = 8, there are 900 900 configurations. I compared the exact ⟨E/N⟩ with 400 000-sweep MC runs that use the repo's `mc_sweep`, for ε = (2,1,1), (1,2,3) and (1,1,2) at T = 0.5, 1 and 2. All 9 agree within statistical error (largest deviation 2.2 standard errors), and C/N agrees too. **The sampler targets the correct Boltzmann distribution.**
- **Speed.** About 3.5 ms per sweep at L = 128 (about 210 ns per attempted swap), nearly independent of T. For ε = (2,1,1) at 40:40:20, acceptance goes from 1.3 % at T = 0.1 to 61 % at T = 1.5.
- **Parallel throughput** on this laptop (8 cores, 16 threads): 13 workers give 8.4× one worker, and 16 give no more. The default `N_WORKERS` is the right choice here.
- **Wall time estimates** on this laptop:
  - Full default sweep (420 runs × 20 000 sweeps): about 55 min, probably less, since vacancy-rich runs skip more same-type pairs.
  - Sweep behind the TIFFs (25 compositions × 15 T × 25 000 sweeps): about 60 min.

### Caveats (design limits, not bugs)
- **Low-T runs freeze before equilibrium.** The T = 0.1 snapshots show many domains per box, whereas equilibrium would have about one domain per phase. Detaching a particle from a domain costs a few ε, and e^(−ΔE/T) ≈ e^(−20) at T = 0.1. Low-T energies and heat capacities therefore describe arrested states.
- **No error bars.** C/N and the bars in `energy_vs_T.png` come from correlated samples, with no statistical error estimate.
- **Hard-coded plot limits.** `plot_compare_vs_T` assumes exactly 4 compositions (a 2×2 grid), and `SET_COLORS`/`SET_MARKERS` allow at most 8 energy sets.
- **Movies.** With `save_interval = n_sweeps`, a movie would have only 2 frames.
- **Output location.** `main()` always writes into `<repo>/export/`, next to the script.

---

## 2. `latticemodel.py` + `main.py`: Gag / Gag-Pol / empty on a honeycomb lattice

### Model
- **States.** Three states stored one-hot in `x[row, col]` (shape L×L×3): index 0 is Gag, 1 is Gag-Pol ("Pol"), 2 is empty.
- **Energy.** Each bond contributes x_iᵀ V x_j with a symmetric 3×3 matrix V. `main.py` uses V = [[GG, GP, G0], [GP, PP, P0], [G0, P0, 0]] = [[−1, −1, 0.5], [−1, −1, 0.5], [0.5, 0.5, 0]]: proteins attract each other, and a protein next to an empty site pays a +0.5 "edge penalty".
- **Lattice.** A honeycomb lattice (3 neighbours per site) stored as an L×L "brick wall". A site's neighbours are (row±1, col), plus (row, col+1) if row+col is even or (row, col−1) if it is odd. `makehoneycombgrid` returns plot coordinates with unit bond length (x = row·√3/2).
- **Boundaries.** Open: edge sites have 2 neighbours, and two corner sites have 1.
- **Ensemble.** Canonical; particle numbers are fixed.
- **Naming.** "Hexagonal lattice" in the commit message means this honeycomb lattice (z = 3), not the triangular lattice (z = 6).

### Algorithm
- **One sweep** (`simulationstep`) visits sites in a fixed raster order. For each site it goes through its `contacts` in random order. `contacts` is the half of a site's neighbours chosen so that every bond is listed exactly once. For each contact it attempts to swap the two states, with Metropolis probability min(1, e^(−ΔE/T)).
- **Attempts.** Every bond gets one swap attempt per sweep, about 1.5 N attempts in total.
- **Dynamics.** Swaps are nearest-neighbour only, which is local Kawasaki dynamics. Unlike `abv_mc.py`, this is a reasonable model of diffusion.
- **Recording.** `simulate` records every site's state (0/1/2) before each sweep and keeps a running energy.

### What `python main.py` does
- **Parameters.** L = 50 (2500 sites), T = 1, 100 frames (= 99 sweeps). Composition: 50 % Gag, 10 % Pol, 40 % empty.
- **Start.** Ordered: rows 0–24 Gag, rows 25–29 Pol, rows 30–49 empty, which appear as vertical stripes in the plot. The `p` list is only used by the commented-out random start.
- **Output.** Saves `plot.png` (energy vs sweep) in the **current working directory**, then shows an animated scatter plot with `plt.show()`: Gag blue, Pol orange, empty invisible, 500 ms per frame. The animation is not saved.
- **Runtime.** About 18 s here.

### Function map
| Function | Purpose |
|---|---|
| `calculate_energy(L, x, V)` | Total energy, each bond once |
| `simulate(L, T, x, V, n_frames)` | n_frames − 1 sweeps. Returns the state history (L² × n_frames) and the energy trace; updates `x` in place |
| `nn(row, col, L)` | The up to 3 honeycomb neighbours (open boundaries) |
| `makehoneycombgrid(L)` | Plot coordinates, shape L×L×2 |
| `contacts(row, col, L)` | Subset of neighbours that lists each bond exactly once |
| `switchingpenalty(L, x, row, col, contact, T, V)` | ΔE/T for swapping a site with one neighbour |
| `simulationstep(L, T, x, V)` | One sweep. Returns the summed "energy change" (see issue 1 below) |

### Verification (2026-12-02)
- **Geometry** (L = 6, 7, 10). Every `nn` pair is exactly 1 apart in the plot coordinates, and the closest non-neighbour is √3 away. `nn` is symmetric, and `contacts` lists every bond exactly once.
- **ΔE.** `switchingpenalty` × T equals the brute-force ΔE for 300 random moves (error about 1e-15).
- **Exact enumeration.** On a 4×4 open patch (18 bonds) with 6 Gag, 2 Pol and 8 empty, there are 360 360 configurations. Using an asymmetric test V, 30 000 sweeps of the repo's `simulationstep` reproduce the exact ⟨E⟩ at T = 1 and T = 0.6, within 0.1 and 1.1 standard errors. **The sampler is correct.**
- **Speed.** About 45 µs per attempted swap: 0.16 s per sweep at L = 50 and 1.1 s at L = 128. Per move, that is about 200× slower than `abv_mc.py`.

### Issues found
Nothing has been changed. Any fix goes to Luc for review first.
1. **Bug: the energy trace is wrong when T ≠ 1.** `simulationstep` adds `penalty`, which is ΔE/T, so `simulate` tracks Σ ΔE/T. At T = 2 the trace was off by 8.6 energy units after 5 sweeps on a 10×10 lattice. `main.py` uses T = 1, so its plot is currently right, and sampling is unaffected.
2. **Gag and Gag-Pol are indistinguishable** with `main.py`'s V (GG = GP = PP and G0 = P0). Pol simply diffuses through the Gag region.
3. **T = 1 is above this model's critical temperature** (T_c ≈ 0.76; see §4), so in equilibrium the ordered block dissolves. After 99 sweeps the energy is still rising steadily, so the run is far from equilibrium.
4. **Open boundaries act like a wall.** They reduce coordination at the edges, and combined with the edge penalty this lowers the energy of proteins sitting on the boundary.
5. **Minor.**
   - `calculate_energy` shuffles neighbour lists for no reason.
   - `np.exp` can emit a harmless overflow warning for very negative ΔE.
   - `plot.png` is written to whatever directory you run from.

---

## 3. `phase_diagram_animations/`: ternary phase diagrams vs temperature

**Both files are broken at HEAD.** Each is 2 bytes long (a single line break). Renaming them through the GitHub web UI, in commits `47c25f2` and `f62ac21`, replaced the binaries. The originals are intact in commit `9b38096`:

```
git show 9b38096:stack_snapshot_phase_diagram.tif > stack_snapshot_phase_diagram.tif
git show 9b38096:stack_box_phase_diagram_8x8_binned.tif > stack_box_phase_diagram_8x8_binned.tif
```

**What the runs are.** Both stacks have 15 RGB frames, one per T = 0.1, 0.2, …, 1.5. They come from runs with ε = (2,1,1), L = 128 and 25 000 sweeps, at 25 compositions on a ternary grid with spacing 1/6 (pure-species corners excluded).
- **`stack_snapshot_phase_diagram.tif`** (6.6 MB): each run's final configuration, drawn as a small square at its overall composition on the ternary diagram.
- **`stack_box_phase_diagram_8x8_binned.tif`** (10.3 MB):
  - Each final configuration is cut into 256 boxes of 8×8 sites.
  - Each box's composition is histogrammed on a small ternary triangle, with 8×8 cells per triangle as the figure's legend puts it.
  - Opacity is proportional to the count, saturating at 25 % of the boxes.
  - Separate peaks within one triangle mean coexisting phases.

**What they show:**
- T = 0.1: A-rich, B-rich and vacancy-rich domains everywhere, not fully coarsened.
- T = 0.8: only A–vacancy separation survives, along the A–v side.
- T = 1.5: one mixed phase. Box distributions are broad near the A–v side, which suggests near-critical fluctuations.

This matches the exact estimates in §4: A–v T_c ≈ 1.13, while B–v and A–B T_c ≈ 0.57.

**The code that produced these files is not in the repo.** That means both the 25-composition sweep at 25 000 sweeps and the ternary plotting. The committed `abv_mc.py` sweeps 4 compositions at 20 000 sweeps and has no ternary plots.

---

## 4. How the two models relate, with reference temperatures

Both are three-state lattice gases (two species plus vacancies) in the canonical ensemble, sampled with Metropolis swap moves.

| | `abv_mc.py` | `latticemodel.py` |
|---|---|---|
| Lattice | square, z = 4, periodic | honeycomb, z = 3, open |
| Moves | non-local swaps (equilibrium only) | nearest-neighbour swaps (diffusive dynamics) |
| Sweep | N random attempts | one attempt per bond, raster order |
| Energies | ε_AA, ε_BB, ε_AB; vacancy bonds = 0 | full 3×3 V, including particle–empty and empty–empty entries |
| Speed | numba, about 0.2 µs per attempt | pure Python, about 45 µs per attempt |
| Output | sweep over T, ε and composition: plots + `.npz` | energy plot + on-screen animation |

### Parameter dictionary
With fixed particle numbers and uniform coordination, only the combination ε_ab = −(V_ab − V_a0 − V_b0 + V_00) matters, where 0 is the empty state. Everything else adds a constant.
- `main.py`'s V gives ε_GG = ε_GP = ε_PP = 2. It is `abv_mc.py` with ε = (2, 2, 2), on a honeycomb lattice.
- Conversely, `abv_mc.py` corresponds to V = [[−ε_AA, −ε_AB, 0], [−ε_AB, −ε_BB, 0], [0, 0, 0]].
- With open boundaries the edges add a surface term on top of this.

### Reference critical temperatures
These are exact (Onsager-type) values for the binary edges of the ternary diagram, at 50:50 composition on an infinite lattice. A two-component lattice gas with attraction ε maps onto an Ising model with J = ε/4:
- Square lattice: T_c = ε / (2 ln(1+√2)) ≈ 0.567 ε.
- Honeycomb lattice: T_c = ε / (2 ln(2+√3)) ≈ 0.380 ε. For `main.py` (ε = 2) that gives T_c ≈ 0.76.
- A–B with no vacancies: the effective ε_mix = ε_AA + ε_BB − 2ε_AB. Positive means demixing, negative means checkerboard ordering.

For `abv_mc.py`'s energy sets (square lattice):

| (ε_AA, ε_BB, ε_AB) | A–v T_c | B–v T_c | A–B T_c |
|---|---|---|---|
| (1,1,1) | 0.57 | 0.57 | none (ideal mixing) |
| (2,1,1) | 1.13 | 0.57 | 0.57 |
| (3,1,1) | 1.70 | 0.57 | 1.13 |
| (1,2,1) | 0.57 | 1.13 | 0.57 |
| (2,2,1) | 1.13 | 1.13 | 1.13 |
| (3,2,1) | 1.70 | 1.13 | 1.70 |
| (1,1,2) | 0.57 | 0.57 | 1.13 (checkerboard ordering) |

The two values of 1.70 lie above the sweep's highest temperature, T = 1.5. Away from the binary edges, transition temperatures depend on composition (the BEG model can have tricritical points), so treat these numbers as anchors, not the full phase diagram.

---

## 5. Suggested follow-ups

None of these has been done. Fixes to teammates' code go to Luc for review first.
- **Restore the two TIFFs** from `9b38096`, ideally with `git mv` or a fresh push rather than the web UI.
- **Ask Jeremy to push the code that made the TIFFs**: the 25-composition sweep and the ternary-diagram plotting.
- **Fix the ΔE/T energy-trace bug** in `latticemodel.py` (one line).
- **Add a `.gitignore`** for `__pycache__/`, `export/` and `plot.png`, and a short dependency list.
- **If the honeycomb model needs bigger lattices or longer runs,** a numba port should make it about two orders of magnitude faster. That estimate compares 45 µs per attempt now with about 0.2 µs in `abv_mc.py`.
