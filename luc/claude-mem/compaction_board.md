# Compaction board (read this first after any context compaction)
Keep this file SHORT (under about 6 KB): the post-compaction hook only shows a 2 KB preview of
longer output. History goes in `run_log_2026-12-04.md`, decisions in `decision_board.md`.

## POST-COMPACTION MESSAGE
You are the **Ising Agent**, working with Luc on phys262fp (Stat Mech final project). Your context was just compacted.
1. **Read this whole file**; where it and your summary disagree, trust this file. Then skim `working_board.md` and the top of `decision_board.md` (all in `luc/claude-mem/`).
2. **Rules:**
   - Never `git commit` or `git push`; Luc does that.
   - Never edit teammates' code (`abv_mc.py`, `latticemodel.py`, `main.py`, the TIFFs) without Luc's review.
   - Ask when unsure; verify before claiming; keep the boards and this file current.
   - **NO RUSH** (Luc). Log every design decision in `decision_board.md`, keep it reversible, and tell Luc.
   - My own work stays light: 1 thread, `nice -n 10`, run from scratch with `PYTHONDONTWRITEBYTECODE=1` and `NUMBA_CACHE_DIR=<scratch>/numba_cache`.
   - Scratch (may be wiped by a reboot): `/tmp/claude-1000/-home-bojorquezluc-Harvard-phys262fp/d0316f67-03b7-46e4-b5fc-b121a9d37c33/scratchpad`

## Current state (updated 2026-12-04 17:52 EST)
- **The sweep is FINISHED and fully analysed. Nothing is running. Do not relaunch.**
  - It finished at 17:32:43: all 18 375 runs ok (canonical 7875, grand canonical 10 500), 0 errors.
  - The grand canonical analysis of all four T finished at 17:41.
- **Report:** `overnight_report_2026-12-04.md` is FINAL (17:50), with T = 0.45 and 1.4 sections.
- **Waiting on Luc:** his review of the report and the uncommitted files, and answers to the open offers below.
- **Output:** `luc/full_simulator/output/overnight_2026-12-04/` (git-ignored). It holds `overnight.log`, `status.json`, `canonical/`, `grand_canonical/` and `analysis/`.
- **Uncommitted, for Luc's review:**
  - `sweep.py` + `test_sweep.py` (deadline option);
  - `overnight.py`;
  - `observables.py` + test;
  - `analyze_overnight.py` + test;
  - `luc/claude-mem/`.

## Offers to Luc not yet answered (do none of them unasked)
- Add G/P/E corner letters to the onset-map triangles on the next canonical regeneration.
- Relabel the validation figure "two-species mixtures".
- Move `<scratch>/gallery.py` into `analyze_overnight.py`.
- Make an overview figure: order type per (V_GP, V_PP) at low T, with the exact boundary lines.
- Rename one of the two ε notations.
- Re-run `--threshold 0.7698` with all 9 T (`analysis/threshold_0.7698/` is stale: 5 T, from 03:18).

## Key facts (for answering Luc without re-deriving)
- **Validation.** On binary edges at 50:50, A* equals the exact honeycomb Ising nn correlation (`analyze_overnight.honeycomb_nn_corr`).
  - It matches to ≤ 0.0086 above 1.2 T_c.
  - The A* = 0.5 crossing is at 1.326 T_c, so the 0.5 onsets are short-range-order onsets. A* = 0.7698 at T_c.
  - The box-local alternation measure crosses 0.5 at 1.02–1.14 T_c.
- **Edge T_c = 0.3797·|ε|**, with ε_GE = 1, ε_PE = −V_PP, ε_GP = 1 − V_PP + 2V_GP.
- **Grand canonical results vs T** (0.25 / 0.45 / 0.8 / 1.4):
  - hysteresis points 31 / 17 / 6 / 0;
  - alternating points 190 / 147 / 83 / 7;
  - mixtures 95 / 224 / 544 / 830 of 875.
  - Alternation and hysteresis appear only where the exact G–P T_c > T. One borderline cell at T = 0.45 is the P-sublattice phase, with T_c ≈ 0.39–0.44 (`<scratch>/check_gc_vs_exact.py`).
- **P-sublattice phase** (V_PP = 1, V_GP ≤ −0.5): P on one sublattice, G and E sharing the other. At T = 0 it is degenerate with G condensation at 3V_GP = 1.5V_GG.
- **A\* blind spot:** it misses separation into mixed phases (e.g. dense G+P vs empty). That is why `seg_species` = max_X A*_X exists (D-018 item 13).
- **Drift flag** by T (canonical): 0.15 → 42%, 0.2 → 31%, 0.3 → 13%, ≥ 0.75 → ≤ 2%. Grand canonical overall: 1.3% (137/10 500).
- **Tests** (run from scratch; all pass): `test_observables.py` (5), `test_analyze_overnight.py` (6), `test_sweep.py` (5).
- **WSL:** PC sleep only freezes the VM; it survived about 26 min of sleep during Luc's move. The 03:29 stop was a real VM shutdown, likely Windows Update or WSL closing after its last session.
- **If a sweep ever needs resuming:** see the end of `run_log_2026-12-04.md`. Keep the `&` on the python line alone, so `$OUT` survives for `echo $! > $OUT/pid`.

## Progress log (full history in run_log_2026-12-04.md)
- **17:32** Sweep finished (all ok).
- **17:41** Grand canonical analysis done.
- **17:50** T = 0.45 and 1.4 checked against exact limits; report final.
