# Compaction board (read this first after any context compaction)
Keep this file SHORT (under about 6 KB): the post-compaction hook only shows a 2 KB preview of
longer output. History goes in `run_log_2026-12-04.md`, decisions in `decision_board.md`.

## POST-COMPACTION MESSAGE
**FIRST - which agent are you?** This hook injects this file into *every* session, but it
is the **Ising Agent**'s (`phys262fp-15`). If Luc named you anything else, ignore the
identity line below and read your own board instead: Catalog Agent ->
`catalog_agent_board.md`, Budding Agent -> `budding_agent_board.md`. Only the rules in
item 2 apply to every agent.

You are the **Ising Agent**, working with Luc on phys262fp (Stat Mech final project). Your context was just compacted.
**Live thread: modelling heading for budding — see the LIVE THREAD section below.**
1. **Read this whole file**; where it and your summary disagree, trust this file. Then skim `working_board.md` and the top of `decision_board.md` (all in `luc/claude-mem/`).
2. **Rules:**
   - Never `git commit` or `git push`; Luc does that.
   - Never edit teammates' code (`abv_mc.py`, `latticemodel.py`, `main.py`, the TIFFs) without Luc's review.
   - Ask when unsure; verify before claiming; keep the boards and this file current.
   - **NO RUSH** (Luc). Log every design decision in `decision_board.md`, keep it reversible, and tell Luc.
   - My own work stays light: 1 thread, `nice -n 10`, run from scratch with `PYTHONDONTWRITEBYTECODE=1` and `NUMBA_CACHE_DIR=<scratch>/numba_cache`.
   - Scratch (may be wiped by a reboot): `/tmp/claude-1000/-home-bojorquezluc-Harvard-phys262fp/d0316f67-03b7-46e4-b5fc-b121a9d37c33/scratchpad`
3. **A SECOND Claude session exists:** the *Catalog Agent*, `phys262fp-8b` (SendMessage to that name). Mine: engine, tests, launchers, all of `luc/claude-mem/` except its own board. Its: catalogue + dashboard **if Luc assigns them** — his call, not ours.

## LIVE THREAD (Dec 8 evening): modelling, heading for budding
- **Luc's rule here (verbatim):** *"It's okay if some things aren't clear; Note it, rather than
  assuming something without telling me."* He asked for this after I quoted numbers that were my
  background, not his sources. Hold to it.
- **Source material was removed from the repo on 2026-12-09 at Luc's instruction** (it was
  causing the sessions to be flagged). Physical inputs now come from Luc directly, in chat.
  Do not re-add source documents or notes derived from them to this repo.
- **LATTICE DECIDED: honeycomb, one site = one molecule.** Luc prefers it, I agree. Decisive
  reason: a coarser site (one site = a cluster of molecules) **cannot represent a 1-in-20
  minority species**. Triangular stays in the engine (added + tested, D-028) but budding work
  returns to honeycomb.
- **Islands are guaranteed by the ordering.** |V_GG| > |V_GP| > |V_PP| forces eps_GE = 1 to be the
  largest eps, so G separates from empty below T_c = 0.3797. **eps_GP alone decides where P goes:**
  0.00 -> G+P mixed vs empty (the arrangement we want); 0.25 -> P dissolved in both; 0.50 -> P
  forms its own domains. Ideal mixing at eps_GP = 0, i.e. **V_GP = (V_PP - 1)/2**.
  Figure: `output/refine_2026-12-08/analysis/review/ordering_regimes.png`.
- **The experimental input gives an ORDERING ONLY, not energies** -- the authors say so
  themselves. My V_GP -0.64 / V_PP -0.45 was an invented monotonic reading with no support;
  treat it as one arbitrary point.
- **Several geometric inputs are NOT sourced** (they were my background, not Luc's material):
  particle radius, lattice spacing, copies per shell, the 1:20 ratio, kappa. Luc sources these.
- **Two real model gaps:** V_PP is never measured without G present, so P-majority configurations
  are outside its meaning; and "G binds the membrane, P does not" is a **site** energy, so **no
  canonical run can represent it**.
- **D-028 budding demo DONE** (triangular; demonstration only, one seed, no scans):
  `budding_demo.py`, `budding_figure.py`, `output/budding_demo_2026-12-08/`. 47 buds vs a control
  that fills the box; P depleted 16x; critical size moves into the reported 40-67% band as the
  driving force falls.
- **QUESTION PENDING WITH LUC, not yet answered:** re-run the demo on honeycomb at a point on the
  eps_GP = 0 line, so geometry and catalogue agree?

## Done — do not redo or relaunch
- **All Dec 8 runs finished, shown to Luc:** D-023 onion; D-024 Jeremy's case on our honeycomb; D-025 same with his engine; D-026 our square lattice — **the two engines agree** (exact 4×4 test + 80 points); D-027 local-swaps-only (same states, far slower coarsening); D-028 budding. Outputs `output/*_2026-12-08/`.
- **D-020 catalogue doc** (28 outcomes) and **D-021 dashboard** (written, uploads cleaned, **not yet judged**) — see `dashboard_build_2026-12-07.md`.
- Refine sweep folded in: **7105 equilibrated three-species runs**. Nesting check: 2 closed onions + 99 in a band (my earlier "none" was wrong).
- **Results** (|z| ≤ 3): 1:1 831/3 outcomes; 1:1:1 1716/9; 2:2:1 5389/16.
- **Uncommitted, awaiting Luc's review:** `full_simulator.py`, `sweep.py`, `observables.py`, `test_full_simulator.py`, `test_sweep.py`, `jeremy_case.py`, `square_case.py`, `budding_demo.py`, `budding_figure.py`, `luc/claude-mem/`.

## Offers to Luc not yet answered (do none of them unasked)
- Rename "c between them" → "c dispersed in both" when the hub is scarce.
- Copy the outcome figures into a committed folder.
- An overview figure: order type per (V_GP, V_PP) at low T with the exact boundaries.
- "V_GG −1" in the gallery captions; V_GG = +1 runs (the all-attracting pattern).
- A T scan at the borderline P-sublattice cell; a finite-size check.
- Fit our local-swap energy traces against Binder's growth laws (see Key facts).

## Key facts
- **T_c = 0.3797·|ε| honeycomb, 0.5673 square, 0.9103 triangular** (Ising T_c/J ÷ 4). With V_GG = −1: ε_GE = 1, ε_PE = −V_PP, ε_GP = 1 − V_PP + 2V_GP. A\* = 0.5 crossing at 1.326 T_c.
- **Tests, all pass from scratch:** full_simulator 17, sweep 7, observables 5, analyze_overnight 7, outcomes 9.
- **Drift flag** (canonical): T 0.15 → 42%, 0.3 → 13%, ≥ 0.75 → ≤ 2%. Exclude |z| > 3.
- **A\* blind spot:** misses dense-G+P vs empty; hence `seg_species`.
- **Binder 1977:** 2D coarsening starts in the *coagulation* regime L ~ t^(1/4), crossing later to Lifshitz–Slyozov t^(1/3). My earlier "t^(1/3)" to Luc was the LS value only; our local-swap traces can test it — **not done**.
- **WSL:** PC sleep only freezes the VM.
