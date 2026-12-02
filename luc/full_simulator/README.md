# Full simulator

A Metropolis–Hastings Monte Carlo simulation of three species on a 2D honeycomb lattice with periodic boundaries. Each site is in one of three states: **G** (Gag), **P** (Gag-Pol) or **E** (empty). The same code runs both the grand canonical ensemble (particle numbers free) and the canonical ensemble (composition fixed). It is written in numba, so it runs at about 120 ns per attempted move.

| File | What it is |
|---|---|
| `full_simulator.py` | Parameters, lattice, numba kernels, `run()`, `save()` / `load()` |
| `sweep.py` | Parallel parameter sweeps: grids, replicas, resumable output, `summary.csv` |
| `plotting.py` | Snapshot, traces, local-composition histogram, `plot_summary()` |
| `test_full_simulator.py`, `test_sweep.py` | Tests, including exact enumeration for every move mix in both ensembles |
| `demo.py` | Two short example runs with summary figures |

## Model and parameters

The energy is H = Σ over bonds of V[s_i, s_j] + Σ over sites of h[s_i]. It uses the standard convention from `luc/claude-mem/note_parameter_redundancy.md`:
- every bond touching an empty site costs 0;
- h_E = 0;
- **V_GG = −1 is the energy unit.**

That leaves **5 parameters** in each ensemble:

| Ensemble | Parameters | Ignored |
|---|---|---|
| grand canonical | `V_GP`, `V_PP`, `h_G`, `h_P`, `T` | `x_G`, `x_P` (only set the random start) |
| canonical | `V_GP`, `V_PP`, `x_G`, `x_P`, `T` | `h_G`, `h_P` |

How to read them:
- V < 0 means attraction: ε_GP = −V_GP is the effective G–P attraction, in units of the G–G attraction.
- h_a = −μ_a, so a lower h means more particles of species a in the grand canonical ensemble.
- x_G and x_P are the fractions of sites holding G and P.

## Moves

Every attempt picks a move type at random with the probabilities `p_flip`, `p_local_swap` and `p_nonlocal_swap`, which must sum to 1. One sweep is N attempts.

| Move | What it does | Use |
|---|---|---|
| flip | one site changes to one of the other two states | grand canonical only (required there) |
| local swap | a site exchanges states with a partner at graph distance `swap_d_min`…`swap_d_max` (default 1…1, nearest neighbours) | both ensembles; diffusion or longer hops |
| nonlocal swap | two random sites exchange states | both ensembles; fastest equilibration, but MC time means nothing |

**Swap distance.** The distance is the number of bonds on the shortest path between two sites. On the infinite honeycomb there are 3d sites at distance d.
- `(swap_d_min, swap_d_max) = (d, d)` means exactly d; `(1, d)` means anything within d. The partner is picked uniformly from that set.
- **Even distances:** the honeycomb is bipartite, so a swap over an even distance never moves a particle to the other sublattice. Swaps at one even distance alone would freeze each sublattice's composition, so a canonical run with only those is refused. `run()` also refuses any canonical run whose swaps don't connect the whole lattice.
- **Lattice size:** keep d well below the lattice size. Otherwise the distance shells wrap around the periodic cell; on 8×8, distance 4 has 11 sites instead of 12.

- For **equilibrium** properties, any mix gives the same results; choose the fastest one.
- For **kinetics** (how the system evolves in time):
  - Use only local moves: flips plus local swaps, with `p_nonlocal_swap = 0`.
  - Read one sweep as one unit of time per site.
  - The move probabilities act as the relative rates of binding/unbinding (flips) and diffusion (swaps).
  - Kinetics also assumes Metropolis rates. The equilibrium only fixes the ratio of forward to backward rates, so kinetic results depend on that rate model; equilibrium results do not.
  - Set `equil_sweeps = 0` and average the time series over replicas (see `sweep.py`).

## Quick start

```python
import full_simulator as fs
import plotting

p = fs.Params(ensemble="canonical", p_flip=0.0, p_local_swap=0.5, p_nonlocal_swap=0.5,
              V_GP=-0.5, V_PP=-1.0, x_G=0.4, x_P=0.1, T=0.25,
              n_rows=64, n_cols=64, equil_sweeps=2000, measure_sweeps=8000, seed=1)
result = fs.run(p)                    # prints a one-line summary
fs.save(result, "output/run.npz")     # result = fs.load("output/run.npz")
plotting.plot_summary(result, "output/run.png")
```

Run from inside this folder, or add it to `sys.path`. `python demo.py` writes two example figures to `output/`, which git ignores.

## What `run()` returns

| Key | Content |
|---|---|
| `sample_sweeps`, `energy`, `fractions` | E/N and (x_G, x_P, x_E), recorded every `sample_every` sweeps from sweep 0 |
| `snapshots`, `snapshot_sweeps`, `final_state` | Lattice states (0 = G, 1 = P, 2 = E) every `snapshot_every` sweeps, plus the final state |
| `box_hist` | `box_hist[n_G, n_P]` = number of `box`×`box` boxes with that many G and P sites, accumulated after equilibration |
| `acceptance` | For each move type: attempted, null (both sites already in the same state) and accepted counts |
| `mean_energy`, `mean_fractions` (+ `_err`) | Averages over the measurement sweeps; errors from block averages |
| `heat_capacity` | N·Var(E/N)/T² over the measurement sweeps. In the grand canonical ensemble, E includes the site energies. |
| `composition_fluct` | N·Var(x_a) = Var(N_a)/N for G, P, E (zero in the canonical ensemble) |
| `params`, `elapsed_s` | The inputs, and the run time excluding compilation |

Both fluctuation measures peak at phase transitions, which makes them good scan observables.

## Parameter sweeps

```python
import full_simulator as fs
import sweep

base = fs.Params(ensemble="canonical", p_flip=0.0, p_local_swap=0.5, p_nonlocal_swap=0.5,
                 V_GP=-0.5, V_PP=-1.0, equil_sweeps=2000, measure_sweeps=8000)
jobs = sweep.grid(base, {"T": [0.2, 0.3, 0.4],
                         ("x_G", "x_P"): sweep.ternary_grid(1 / 6)})   # joint axis
rows = sweep.run_sweep(jobs, "output/demix_scan", replicas=2)        # 13 workers by default
table = sweep.load_summary("output/demix_scan")    # dict of columns: T, mean_energy, ...
run = sweep.load_run("output/demix_scan", table["run_id"][0])        # full result of one run
```

- **Building job lists:**
  - `grid` takes every combination of the listed values and drops invalid ones, such as x_G + x_P > 1. A tuple key makes several parameters vary together.
  - `ternary_grid(1/n)` lists the compositions on a ternary grid; by default it leaves out the pure corners.
- **Output:** `runs/<run_id>.npz` holds each run's full result, `runs/<run_id>.json` its summary row, and `summary.csv` one row per run.
- **Seeds:** each run's seed is derived from its parameters, the base `seed` and its replica number. Results don't depend on job order or worker count; a parallel run is bit-identical to a serial one.
- **Resuming:** run the same sweep again; finished runs are skipped and failed runs are retried. An error inside one run is recorded in its row and doesn't stop the sweep.
- **Speed:** 13 workers give 9× the throughput of 1 on this laptop (about 77 M attempted moves/s); 16 give no more. For example, 25 compositions × 15 temperatures at 64×64 with 10 000 sweeps each takes about 3 minutes.
- **Demo:** `python sweep.py` runs a small composition scan into `output/sweep_demo/`.

## Lattice

The honeycomb is stored as a "brick wall", the same layout as `latticemodel.py`:
- Site (r, c) has flat index `r * n_cols + c`.
- Its neighbours are (r±1, c), plus (r, c+1) if r + c is even, or (r, c−1) if it is odd.
- `n_rows` must be even and ≥ 4; `n_cols` must be even and ≥ 2.
- The plot coordinates match `latticemodel.makehoneycombgrid` (bond length 1).
- The periodic cell is 0.866·`n_rows` wide and 1.5·`n_cols` tall. For a roughly square cell, use `n_rows` ≈ 1.73·`n_cols`, e.g. 112 × 64.

## Tests

```
python test_full_simulator.py      # or: pytest -q test_full_simulator.py   (about 40 s)
python test_sweep.py               # or: pytest -q test_sweep.py            (about 3 s)
```

What they check:
- **Exact enumeration:** Monte Carlo results match exact averages over every configuration of tiny periodic lattices, for every move mix in both ensembles. On the 8-site lattices, the probabilities of individual configurations match as well; the errors come from batch means, so they stay valid for correlated samples.
- **Geometry:** neighbours, bonds, bipartiteness and bond lengths are correct.
- **Energy changes:** for every move type they equal a full recomputation.
- **Non-interacting limit:** with all bond energies 0, the fractions match the exact single-site Boltzmann weights.
- **Bookkeeping:** energy and counts stay consistent; the box histogram, reproducibility from the seed, save/load, parameter validation and plotting all work.
- **Sweeps:** parallel runs are bit-identical to serial runs with the same seeds; replicas differ; a second call reruns nothing; a failing run is reported, not raised; `summary.csv` loads with the right types.

## Speed

On an 8-core laptop, single thread:
- **Per move:** about 110–160 ns per attempted move.
- **Per sweep:** 0.5 ms on 64×64 and 2 ms on 128×128.
- **Run time:** a 10 000-sweep run on 64×64 takes about 5 s.
