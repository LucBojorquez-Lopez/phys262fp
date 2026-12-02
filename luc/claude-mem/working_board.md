# Working board

Short list of what the Ising Agent is doing now. Luc: read freely; edit if you want to redirect me.
Updated: 2026-12-02

## Now
- Nothing in progress. Swaps at distance d (D-014) are added; all 16 tests pass. The changes are uncommitted, for Luc to review and commit.

## Waiting on Luc
1. Kinetics: Luc is thinking about how kinetics can be recovered at all (D-012). Still to decide: the rate model and the time unit (T-007).
2. Code review of `luc/full_simulator/`, whenever convenient. Start with the README.
3. The first physics question to point a sweep at.

## Done
- 2026-12-02: set up `luc/claude-mem/`; saved the ground rules to my persistent memory.
- 2026-12-02: read every file and the full git history; looked inside the TIFF stacks.
- 2026-12-02: verified both existing models (exact enumeration, ΔE checks, timing, parallel scaling) and ran `main.py`.
- 2026-12-02: wrote `repo_summary.md`.
- 2026-12-02: Luc answered the setup questions (D-004 to D-007); answered the MH question.
- 2026-12-02: explained the parameter redundancy; Luc agreed (D-008); saved `note_parameter_redundancy.md`.
- 2026-12-02: built `luc/full_simulator/` (D-009): engine, plotting, tests, demo and README; added `luc/.gitignore` (D-010).
- 2026-12-02: Luc chose both equilibrium and kinetics (D-012).
- 2026-12-02: added parallel sweeps (`sweep.py`, D-013):
  - 4 new tests;
  - the simulator now also reports heat capacity and composition fluctuations;
  - scaling measured: 13 workers = 9×.
- 2026-12-02: added swaps at graph distance d (D-014):
  - exact-enumeration tests for d ranges in both ensembles;
  - ergodicity guards for even distances and disconnected swap graphs;
  - the default (1, 1) reproduces earlier results bit for bit.

## Scratch files (temporary; lost on reboot)
Session scratchpad: `/tmp/claude-1000/-home-bojorquezluc-Harvard-phys262fp/d0316f67-03b7-46e4-b5fc-b121a9d37c33/scratchpad/`
- `verify_abv.py`, `verify_lattice.py`, `parallel_scaling.py`, `run_main_capture.py`: verification of the existing code
- `check_gauge.py`, `gauge_examples.py`, `gauge_convention.py`: numerical checks behind the parameter note
- `bench_full.py`, `diag_tv.py`, `sweep_scaling.py`: benchmarks, and the autocorrelation diagnosis (D-011)
- `tensor_z.py`: 3×3-torus partition function computed four ways (hyperedges vs a proper contraction); answer to Luc's tensor question
- `demo/`, `demo2/`, `sweep_demo/`: demo outputs (regenerate with `demo.py` / `sweep.py`)
- `tifs/`: recovered original TIFFs plus PNG previews of sample frames
