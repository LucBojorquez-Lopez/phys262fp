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

## Current state (updated 2026-12-08 17:25 EST)
- **D-021 DASHBOARD:** page WRITTEN 23:43 and handed over (link in `dashboard_build_2026-12-07.md`). Old unused uploads DELETED Dec 8 15:29 (93; the 56 in use kept and checked; do not redo). Not yet judged: read `data/users/u_vav8z3VaZkpfbNOBdmCYTw/check`, `runs`, `page` once Luc opens it; fix until passed.
- **Dec 8 (Luc, D-022): snapshots as TRIANGLES + energy traces: DONE 00:58** (galleries, strips, dashboard, catalogue 0.4; switch `analyze_overnight.SNAPSHOT_STYLE`). Details: dashboard_build, run log.
- **D-020 DONE (16:45): catalogue doc written, `luc/claude-mem/outcome_catalogue_2026-12-07.md`** (28 outcomes with pictures, vectors, limits; patterns; caveats). Report pointer, D-020 status and boards updated; Luc told. **Now: waiting on Luc's review.** Do not redo the doc.
- **Dec 8 16:45 nesting check (Luc):** 2 closed onions + 99 droplets in a band among 7105 runs (my Dec 8 00:2x "none" was wrong); sheet `analysis/review/nesting_examples.png` in refine output.
- **D-023 onion runs (Luc OK) DONE 17:11:** 12 runs, `output/onion_2026-12-08/` (`onion_runs.py`); sheet `analysis/onion_runs.png`. Onion whenever E wets G|P; none in the controls. Shown to Luc; do not relaunch.
- **Refine sweep (Dec 8) DONE and folded in:** steps 1–3 finished 11:40. Catalogue doc and dashboard now use the combined data (7105 equilibrated three-species runs, same 9 + 16 outcomes); outputs `output/refine_2026-12-08/analysis/`; details in run log, D-022, dashboard_build. Waiting for Luc's review.
- **D-020 (Luc):** species on the same footing; **"be as generous as possible when describing different outcomes; with any doubts, come to me, show me pictures."** Choices Q1–Q4 and hub split by end order are in D-020.
- **`luc/full_simulator/outcomes.py`** (mine, uncommitted) + `test_outcomes.py` (9 tests pass). Regenerate command: catalogue doc, section "Files" (`--refine-dir`).
- **Results** (equilibrated, |z| ≤ 3, combined data): 1:1 831 runs, 3 outcomes (exact ε/T collapse); 1:1:1 1716 runs, 9 outcomes; 2:2:1 5389 runs, 16 outcomes.
- **NEXT:** wait for Luc: review of the updated catalogue/dashboard and code; dashboard's first check when he opens it.
- **Uncommitted, for Luc's review:** `analyze_overnight.py` + test (D-018 item 15), `extra_compositions.py`, `refine_ranges.py`, `onion_runs.py`, `outcomes.py`, `test_outcomes.py`, `luc/claude-mem/`.
- Sweep of Dec 4: finished and analysed; report `overnight_report_2026-12-04.md`.

## Offers to Luc not yet answered (do none of them unasked)
- (16:45) Rename "c between them" → "c dispersed in both" when the hub is scarce (catalogue 2.5, 3.8); a one-line `KEYS` change.
- (16:45) Copy the outcome figures into a committed folder so the catalogue renders on GitHub.
- Make an overview figure: order type per (V_GP, V_PP) at low T, with the exact boundary lines.
- Rename one of the two ε notations.
- (Dec 7–8) "V_GG −1" in the gallery captions; V_GG = +1 runs (all-attracting pattern).
- New runs: a T scan at the borderline P-sublattice cell (T_c estimate 0.39–0.44); a finite-size check (32×32, 128×128).

## Key facts (more in run_log_2026-12-04.md, section "Archived key facts")
- **Edge T_c = 0.3797·|ε|**, with ε_GE = 1, ε_PE = −V_PP, ε_GP = 1 − V_PP + 2V_GP. A* = 0.5 crossing at 1.326 T_c; the alternation measure crosses 0.5 at 1.02–1.14 T_c.
- **P-sublattice phase** (V_PP = 1, V_GP ≤ −0.5): P on one sublattice, G and E sharing the other.
- **A\* blind spot:** it misses separation into mixed phases (dense G+P vs empty); hence `seg_species` (D-018 item 13).
- **Drift flag** (canonical): T = 0.15 → 42%, 0.2 → 31%, 0.3 → 13%, ≥ 0.75 → ≤ 2%. Exclude |z| > 3 from galleries.
- **Tests** (from scratch; all pass): `test_observables.py` (5), `test_analyze_overnight.py` (7), `test_sweep.py` (5).
- **WSL:** PC sleep only freezes the VM; the 03:29 (Dec 4) stop was a real VM shutdown.

## Progress log (full history in run_log_2026-12-04.md)
- **Dec 7, 15:58–16:45** hub split by end order (Luc); catalogue doc written and checked; Luc told.
- **Dec 7, 18:15–18:54** D-021 asked, dropped for figure links, then resumed (Luc).
- **Dec 7, 23:31** after an interruption (19:20–23:30): boards prepared for compaction; autocompact window set to 1M (Luc).
