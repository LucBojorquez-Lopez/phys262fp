# Working board

Short list of what the Ising Agent is doing now. Luc: read freely; edit if you want to redirect me.
Updated: 2026-12-04 15:25 EST

## Now (updated 2026-12-04 15:25)
- **Sweep RUNNING again since 15:21** (Luc: "we may resume with 8 cores").
  - Launcher PID 10583, 8 workers, deadline 18:00 (D-019).
  - It is finishing B1: 4332 grand canonical runs (T = 0.45, then T = 1.4). ETA about 17:30.
  - Next: grand canonical analysis of T = 0.45 and 1.4, then fill the B1 section of the report.
- Paused 14:00–15:21 while Luc moved the machine.
- Before compacting, the compaction board was rewritten short (the hook shows only 2 KB of longer output). Its history is now in `run_log_2026-12-04.md`.
- Earlier: resumed in day mode at 10:41 (Luc): 8 workers, deadline 18:00, launcher PID 9287 (D-019).
  - Order: the rest of B0 (2177 runs), then A1 (3500), then B1 (5250).
  - Before that: A0 complete; B0 3073/5250 with T = 0.25 complete. The sweep stopped twice when the WSL instance restarted (about 03:29 and 10:20–10:39).
  - Stop it any time: `kill -- -$(cat luc/full_simulator/output/overnight_2026-12-04/pid)`.
- Report: `overnight_report_2026-12-04.md`. Live state: `compaction_board.md`.
- Whenever the sweep runs, using at most 1–2 threads:
  1. analyse each pass as it finishes (`analyze_overnight.py`);
  2. check the analysis against exact results (binary-edge T_c) and by looking at snapshots;
  3. log every analysis choice in D-018 (all reversible via named constants);
  4. write the morning report.

## Waiting on Luc
1. Morning: review the overnight results, and the analysis choices in D-018.
2. Code review of the uncommitted files: `sweep.py` + `test_sweep.py` (deadline option), `overnight.py`, `observables.py` + `test_observables.py`, `analyze_overnight.py`, and `luc/claude-mem/`.
3. Kinetics: Luc is thinking about how kinetics can be recovered at all (D-012). Still to decide: the rate model and the time unit (T-007).

## Done
- 2026-12-02: set up `luc/claude-mem/`; saved the ground rules to my persistent memory.
- 2026-12-02: read every file and the full git history; looked inside the TIFF stacks.
- 2026-12-02: verified both existing models (exact enumeration, ΔE checks, timing, parallel scaling) and ran `main.py`.
- 2026-12-02: wrote `repo_summary.md`.
- 2026-12-02: Luc answered the setup questions (D-004 to D-007); answered the MH question.
- 2026-12-02: explained the parameter redundancy; Luc agreed (D-008); saved `note_parameter_redundancy.md`.
- 2026-12-02: built `luc/full_simulator/` (D-009): engine, plotting, tests, demo and README; added `luc/.gitignore` (D-010).
- 2026-12-02: Luc chose both equilibrium and kinetics (D-012).
- 2026-12-02: added parallel sweeps (`sweep.py`, D-013): 4 new tests; heat capacity and composition fluctuations; 13 workers = 9×.
- 2026-12-02: added swaps at graph distance d (D-014), with exact-enumeration tests and ergodicity guards.
- 2026-12-04: overnight protocol agreed with Luc (D-016); deadline option in `sweep.py` (+ test); launcher `overnight.py`; post-compaction hook (D-017); launched 01:33.
- 2026-12-04: `observables.py` (+ 5 tests) and `analyze_overnight.py`; analysis conventions in D-018.

## Scratch files (temporary; lost on reboot)
Session scratchpad: `/tmp/claude-1000/-home-bojorquezluc-Harvard-phys262fp/d0316f67-03b7-46e4-b5fc-b121a9d37c33/scratchpad/`
- `verify_abv.py`, `verify_lattice.py`, `parallel_scaling.py`, `run_main_capture.py`: verification of the existing code
- `check_gauge.py`, `gauge_examples.py`, `gauge_convention.py`: numerical checks behind the parameter note
- `bench_full.py`, `diag_tv.py`, `sweep_scaling.py`: benchmarks, and the autocorrelation diagnosis (D-011)
- `tensor_z.py`: 3×3-torus partition function computed four ways (hyperedges vs a proper contraction); answer to Luc's tensor question
- `demo/`, `demo2/`, `sweep_demo/`: demo outputs (regenerate with `demo.py` / `sweep.py`)
- `tifs/`: recovered original TIFFs plus PNG previews of sample frames
