# Long-term board

Tasks we have pushed to another day, and items other people own that we should check on later. Move an item to `working_board.md` when we pick it up.
Updated: 2026-12-02

| ID | Task | Owner | Why it matters | Added | Status |
|---|---|---|---|---|---|
| T-001 | Restore the two broken TIFFs (originals in `9b38096`) and push the code that generated them | Jeremy | The animations are unreadable at HEAD, and their results can't be reproduced from the repo | 2026-12-02 | tracked; not ours to do |
| T-002 | Fix the ΔE/T energy-trace bug in `latticemodel.py:106` | Irenka | The energy plot is wrong for any T ≠ 1 | 2026-12-02 | tracked; not ours to do |
| T-003 | Commit `luc/claude-mem/` | Luc | Agreed in D-005 | 2026-12-02 | **done** (`d5b16f3`) |
| T-004 | If mixing turns out slow: parallel tempering (low-T freezing, metastability), geometric cluster algorithm (canonical, near criticality), multicanonical sampling in N (first-order transitions in GC) | Ising Agent | Bigger speed-ups than tuning move probabilities | 2026-12-02 | idea, not agreed |
| T-005 | Parallel parameter-sweep runner for `full_simulator` (process pool, one seed per run, results per parameter point) | Ising Agent | Scanning the 5-parameter space needs many runs | 2026-12-02 | **done** 2026-12-02 (`sweep.py`, D-013) |
| T-008 | Kinetics analysis helpers: average time series over replicas; domain size or structure factor vs time; cluster statistics | Ising Agent | Kinetic observables are replica averages over time | 2026-12-02 | idea; after T-007 |
| T-010 | Tensor-network free energy as an independent check of MC: on the honeycomb, the site tensors have 3 legs, T_ijk = Σ_s w_s M_si M_sj M_sk with W = M Mᵀ. TRG (Levin & Nave 2007) was introduced for exactly such networks. | Ising Agent | High-precision free energies and phase boundaries to compare with MC | 2026-12-02 | idea (came up in Luc's question about 4-index tensors) |
| T-009 | Sweep plots: e.g. C/N vs T per composition, snapshots placed on the ternary diagram (like Jeremy's TIFFs) | Ising Agent | Quick visual read of a scan | 2026-12-02 | idea; wait for the first physics question |
| T-006 | Cheaper moves: "Metropolized Gibbs" flips (Liu 1996), and non-local swaps that only pick pairs of different states (no null proposals) | Ising Agent | Peskun-better flips; fewer wasted attempts when one species dominates | 2026-12-02 | idea, not agreed |
| T-007 | If kinetics matters: define the time unit and the relative rates of binding (flips) vs diffusion (local swaps), possibly separate rates for G and P | Ising Agent | MC sweeps are only a physical time once the move rates mean something | 2026-12-02 | waiting on Luc's answer |
