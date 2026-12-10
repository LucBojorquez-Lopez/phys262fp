# Working board

Short list of what the Ising Agent is doing now. Luc: read freely; edit if you want to redirect me.
Updated: 2026-12-08 22:45 EST

## Now (updated 2026-12-08 22:45 EST — prepared for compaction)

**Live thread: biology-grounded modelling, heading for budding.** Start from
`model_assumptions_2026-12-08.md` (sections A–H) and the LIVE THREAD section of
`compaction_board.md`.

- **Luc supplied physical inputs and three classic kinetics references** (Kawasaki 1978/1979, Binder 1977). His rule: *"It's okay if some things aren't clear; Note it, rather than assuming something without telling me."* Source documents and the notes derived from them were removed from the repo on 2026-12-09; physical inputs now come from Luc directly, in chat.
- **D-028 budding demonstration DONE** (scope was a demonstration, not a study): triangular lattice added to the engine, `budding_demo.py` + `budding_figure.py`, `output/budding_demo_2026-12-08/`.
- **Lattice decided: back to honeycomb, one site = one molecule.** A coarser site (one site = a cluster) cannot represent a 1-in-20 minority species.
- **Checked:** the supplied interaction ordering always gives islands; eps_GP alone decides where the minority species goes. Figure `refine_2026-12-08/analysis/review/ordering_regimes.png`.
- **Waiting on Luc:** (a) answer to "re-run the budding demo on honeycomb at a point on the eps_GP = 0 line?"; (b) the geometric numbers he has not yet sourced (particle radius, lattice spacing, copies per shell, the 1:20 ratio, kappa); (c) review of all uncommitted code; (d) the dashboard's first check when he opens it.
- **A second session exists**, the Catalog Agent (`phys262fp-8b`). It is read-only on the catalogue and dashboard until Luc assigns them. Ownership split is in the compaction board.

### Finished earlier on Dec 8 (do not relaunch)
Refine sweep folded in (7105 equilibrated three-species runs); nesting check; D-023 onion runs;
D-024/D-025/D-026 Jeremy's case on three lattices with two independent engines, **which agree**;
D-027 local-swaps-only. Catalogue doc (D-020) and dashboard (D-021) are written and awaiting
Luc's review; the dashboard has not been opened yet, so its own check has never run.

## Earlier (2026-12-04 17:52)
- **Sweep FINISHED at 17:32 and fully analysed**: all 18 375 runs ok (canonical 7875, grand canonical 10 500), 0 errors. Nothing is running.
  - 17:41: grand canonical analysis of all four T done.
  - 17:50: T = 0.45 and 1.4 maps checked against the exact edge T_c's. The report (`overnight_report_2026-12-04.md`) is final.
  - Waiting on Luc: review, and his answers to the open offers (listed in `compaction_board.md`).
- 16:45: made the snapshot galleries for Luc (`analysis/gallery_agreement.png`, `gallery_species_segregation.png`).
- Paused 14:00–15:21 while Luc moved the machine.
- Before compacting, the compaction board was rewritten short (the hook shows only 2 KB of longer output). Its history is now in `run_log_2026-12-04.md`.
- Earlier: resumed in day mode at 10:41 (Luc): 8 workers, deadline 18:00, launcher PID 9287 (D-019).
  - Order: the rest of B0 (2177 runs), then A1 (3500), then B1 (5250).
  - Before that: A0 complete; B0 3073/5250 with T = 0.25 complete. The WSL instance restarted twice: about 03:29, which stopped the sweep, and 10:20–10:39, while it was already stopped.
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
- `check_vpp1_structure.py` (+ `vpp1_structure.csv`): the interior structure at V_PP = 1, i.e. the P-sublattice phase (15:31)
- `gallery.py`: the two snapshot galleries (16:45); superseded on 2026-12-07 by `analyze_overnight.galleries`
- `check_gc_vs_exact.py`: grand canonical maps vs the exact edge T_c, per T (17:50)
- `watch_run.sh`: the sweep watcher (no longer needed)
- `dash/`: the dashboard export (D-021): `export_dashboard.py`, its output `out/`, and `img_urls.json`
