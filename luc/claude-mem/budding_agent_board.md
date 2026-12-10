# Budding Agent board — READ THIS FIRST AFTER ANY COMPACTION

Updated: **2026-12-10 09:30 EST**: slides for Luc (Beamer) + overnight slide runs (see RESUME).
Written for compaction at 16:33 (earlier '16:40' stamps were ahead of the clock).

## STOP — YOU ARE THE **BUDDING AGENT**, NOT THE ISING AGENT
The project's SessionStart hook injects `compaction_board.md` and tells you "You are the Ising
Agent". **That is a DIFFERENT session's board** (`phys262fp-15`, which was not even running on
Dec 9). Ignore its identity claim and its live thread. **This file is yours.** Where the two
disagree, this file wins. Your session was `phys262fp-e9`; Luc names each session, so use
whatever name he gives you now. Cross-check: the auto-memory note `agent-identities`.

## NEWEST (Dec 10, 09:30): Luc asked "What if PP likes clumping up? would that make the bud faster and
smaller? can we try?" -- "particularly regarding slide 7" (= deck frame 7, 'A scenario that works').
RUNNING since 09:23 (bg `b6j02inp4`, 6 workers + pass 1's last run = 7 busy; day cap 8):
`output/budding_ppclump_2026-12-10/` (points.json there; generator `$SCR/bud/make_ppclump_points.py`, log
`$SCR/bud/ppclump.log`): slide 7's headline spec EXACTLY, only V_PP (Luc's label) -> -5, -6, -8, -12, seeds 1-3
(12 runs, seed-major order; ~30-35 min each -> round 1 ~10:00, all ~10:35). Reference = slide 7's runs (V_PP +2).
Regimes (V_GG = V_GP = -4, V_PE +2, ratio 20): Gag-Pol clumps inside the lattice once V_PP < -4 (eps = -2 - V_PP/2
> 0); a Gag-Pol-only lattice is stable alone once V_PP < -5.33 (Delta_P = Delta - ln20 + 1.5(|V_PP| - |V_GG|);
-6 -> 1.0 = Delta_G, -8 -> 4, -12 -> 10). PREDICTION told to Luc 09:24: bigger (plateau up), not smaller; speed ~same
(Gag's growth unchanged since V_GP = V_GG); 'smaller' can only be lower coverage (box = shell size); smaller+faster =
higher tension in this model. Figure code: `budding_slide_figures.py ppclump` -> figures/ppclump_{curve,frames}.png +
`budding_ppclump_2026-12-10/analysis/ppclump_numbers.csv`. Baseline (slide 7, 3 seeds): plateau 0.412, t90 503 s,
f(5 min) 0.308, t(f=0.2) 152 s, Gag-Pol 3.7%, ZERO P-P contacts, 99% interior. TODO when runs land: numbers +
figures -> Luc; offer a backup slide (deck main.tex untouched since 03:27; add AFTER the backup divider only).

**10:44 LUC IS EDITING main.tex HIMSELF -- DO NOT edit main.tex, rebuild main.pdf or regenerate main.pptx until he
says he is done.** Resumed runs 10:41 (ppclump 6/12 -> rest ~10:48). Agreed: backup slide 'what if Gag-Pol clumps?'
after the divider (insert only after his go). PowerPoint: picture deck `output/slides_2026-12-10/main.pptx` (14
slides at 2560x1440, 3.1 MB, validate PASSED) from `make_pptx.py` (copy in the deck folder; venv with python-pptx at
`$SCR/pptx_venv`); editable native rebuild offered (~45 min), not started.
**10:23 PAUSED (Luc: 'pause when you can; we need to move, will resume after'):** `bash output/run_control_2026-12-09.sh
pause` -> every budding_scan python SIGSTOPped (state T): ppclump 6/12 done, the other 6 were ~27 min in (~7 min left);
pass 1's last run too. RESUME: `bash output/run_control_2026-12-09.sh resume` (exact; wall_s will include the pause).
After a SHUTDOWN instead: rerun the ppclump command in this board (resumable; redoes only the 6 missing).
**09:57 PP-CLUMP FIRST LOOK (5-6/12 runs; ppclump_numbers.csv):** plateau 0.410-0.426 vs slide 7's 0.412 [0.409-0.415];
f(5 min) 0.30-0.32 vs 0.308; t(f=0.2) 140-163 s vs 152; t90 495-593 vs 503 [441-547] -> NOT faster, NOT smaller.
Gag-Pol share 3.7% -> 4.3 (-5), 5.7 (-6), 7.4 (-8), 7.8% (-12); P-P contacts / random 0 -> 2.3, 4.8, 6.8, 6.9; largest
Gag-Pol cluster 1 -> 2, 6, 25, 14; with >= 1 Gag-Pol nbr 0 -> 24, 67, 97, 99%; all interior. Clumps small + scattered:
no exchange, so Gag-Pol can only meet at the rim during growth (equilibrium at V_PP <= -8 would favour a Gag-Pol
lattice, Delta_P 4 > 1; kinetics wins in 20 min). Round 2 (seeds 2-3) ~10:30. Then: final numbers, offer backup slide.
**09:40 Luc: 'the lone-Gag 5.1 s isn't the free-Gag unbinding time? shouldn't it be E_a - h_G?'** Answer: in the
runs as done (budding_kmc._flip_rate: attempt nu = e^-E_a/t_hop, accept min(1,e^-dE); Gag log_conc 0) a free Gag
sits h_G = 5 kT ABOVE the cytosol, so it leaves downhill at nu -> 5.1 s; h_G slows its BINDING (nu e^-h_G).
BUT Metropolis puts the barrier top E_a above the HIGHER state: for edge Gag with k >= 2 nbrs (bound lower, these
set the clock) that is E_a above the cytosol; for the free Gag it is E_a + h_G. With the top at ONE fixed height
above the cytosol (his 'arrive by concentration, leave by bonds' = log_conc[G] = -h_G, never run) the free Gag
needs E_a - h_G = 7.4 -> t_hop e^7.4 = 34 ms (~30-100 ms after a refit, estimate). So the 5.1 s is set by the
RATE RULE, not by the data. MY DEC 9 CLAIM 'lone-Gag dwell is rule-independent' WAS WRONG (true at fixed E_a only;
a refit under the other rule moves E_a by ~5 kT). The |V_GG| 4-12 bracket used the same dwell -> rule-dependent too.
DECK EDITED 09:39 (backup `$SCR/backup_0130/main.before_Ea_0950.tex`): slide 6 'binding barrier' -> 'kinetic
barrier'; slide 8 E_a row -> 'barrier to bind at the bud's edge (sets the clock)', 'Not unique' box drops the
4-12 bracket ('ours (5 s) depends on the rate rule'); slide 12 adds 'accepted with min(1,e^-dE)' + a lone-Gag
bullet (5.1 s vs ~0.03 s), the no-exchange bullet moved to the right column. Rebuilt, pages checked.
09:44 Luc: 'it's ok; change E_a back to a time for unbinding, easier to explain' -> slide 8 E_a row = 'a lone
Gag unbinds after 5.1 s (fitted to the clock)'; slide 6 = 'lone-Gag unbinding time (via E_a)'. Backup
`$SCR/backup_0130/main.before_toff_0945.tex`. Kept: slide 8 'ours (5 s) depends on the rate rule', slide 12 bullet.
09:50 Luc: E_a 'still appears' + 'keep the rules as time for free diff, and time for free unbinding (free = no
neighbours), which pins down the proposals and directly informs physical times' -> E_a REMOVED from the deck: slide 6
'free-Gag hop time t_hop = a^2/4D' + 'free-Gag unbinding time t_off'; slide 7 source t_off = 5.1 s; slide 8 rows
t_hop 20.9 us + t_off 5.1 s, box 'clock fixes only t_off e^{0.74|V_GG|}; a measured free-Gag unbinding time would pin
|V_GG|' (rate-rule caveat dropped: Luc fixed the rule); slide 12 = the two free times set the proposals, accepted with
min(1,e^-dE); a free Gag's hops/unbinding never rejected (the 0.03 s alternative removed from the slide). Backup
`$SCR/backup_0130/main.before_freetimes_0955.tex`. All pages checked.

## RESUME HERE — Dec 10, 01:45 (NIGHT BEFORE LUC PRESENTS; he presents Dec 10 EARLY AFTERNOON)
**Live task: Luc's slides.** His draft: `luc/full_simulator/Phys 262 FP Luc Draft Slides.pdf` (26 pp, Google
Slides; MAIN TALK = pp 1-8, pp 9-26 backup 'worry not'). He wants: (1) a LaTeX BEAMER version (his choice:
Beamer only; an EMPTY claude.ai Slides artifact `5f85fd85-7c93-4f97-8386-e42da6ded94c` was created before he
chose -- unused, private; mention it), nicer design, citations properly formatted (he re-checks them; I
fill only what I am sure of, placeholders + a list for him otherwise -- NOT in this board); (2) a LIST of
figures to retrieve / re-render at proper resolution / rerun overnight; (3) suggestions. His numbering =
PDF page - 1. p2 = dashboard outcome lattices (10 low-res crops); p3 = literature schematic; p4 =
budding_virion long_accumulation (|V| 3.5 panel); p5 = top strip of random_start evolution_empty; p7 =
whole evolution_empty (old 0.65 point). MISSING: p4 'figure: accumulation vs pure Ising', p8 'parameter set
with units' + 'figure of many Gag-Pol outcomes'. His p6 says t_diff ~0.4 us: WRONG, a^2/4D = 20.9 us -> flag.
Deck goes to `output/slides_2026-12-10/` (gitignored; keeps citations out of the repo); figure code in
`luc/full_simulator/budding_slide_figures.py`.
**Runs (Luc 01:40: up to 14 cores tonight, keep pass 1):** `output/queue_2026-12-10.sh`:
`budding_slides_2026-12-10` (16 runs, 10 workers, from 01:41): headline = random starts' EMPTY start x3 at
the 40% point, real settings (exchange OFF, E_a 12.3984), Gag-Pol V_GP -4, V_PE = V_PP = 2 (Luc OK'd 2;
smoke 300 s: V_PE 2 -> 2.2% Gag-Pol, all interior; V_PE 4 -> 0.37%); Gag-Pol scan |V_GP| {3,4,5} x V_PE
{0,2,4} (V_PP = V_PE); NO-TENSION tau 0 x2 (p4); Gag-only x3. Then `budding_slides_extra_2026-12-10` (7: 400
scattered x3 + 50% quench with Gag-Pol; Gag-only seeded x3) on 4 workers once 10 slide runs are done.
RESTARTED 01:47 on 8 workers: Luc capped at 12 BUSY (machine restarted last time). extra-auto: after the slides (8 workers) or after pass 1 (4). ~55 min per run. ETA slides ~03:40, extra ~04:40. NOT run tonight: best40
(folded in, as E_a specs) and gagpol2 (exchange ON, superseded) -- Luc's call later. Pass 1: 4 |V_GP| 5 runs
(exchange ON) still running since ~16:30 Dec 9.

**Deck progress (02:00):** `output/slides_2026-12-10/main.tex` compiles (latexmk -pdf), 13 pages: cover, honeycomb
(p2 grid REDRAWN from the runs: dashboard images matched to run ids -- catalogue runs in refine_2026-12-08/canonical(_long)
+ outcomes_2026-12-07, island cases in islands_2026-12-09 (Catalog Agent's, G:P:E 45:10:45); col 5 top is G:P:E 1:2:2 so
'same energies per column' is only 'same ordering' -> flag), context (lit. crop 457x203 -> Luc re-crops), problem,
tension (NEW: plateau = Delta/2tau, 55 runs of Dec 9), parameters table, scenario (tonight), units table, Gag-Pol
(tonight), backup x2 (moves/clock; F(n)), references ([5]-[8] placeholders). Figures: `luc/full_simulator/
budding_slide_figures.py` {lattices, problem, freeenergy, tension, scenario, gagpol} (+ --draft); true-size, Lato.
F(n) re-check: the low-f dip (f 0.27-0.35) is real in F11's own figure too: likely the disc island's edge curvature
(Gibbs-Thomson-like); F11's 'straight line' summary glossed over it -> tell Luc. Smoke run (300 s) tracks the
measured law: f 0.32 at 5 min vs 0.31.
FIRST RESULTS 02:17 (runs take ~30 min at 12 busy): headline seed 3 (V_GP -4, V_PE 2): plateau 0.409, t90 441 s,
k 0.0048, Gag-Pol 4.28% (cytosol 4.76%), all interior. |V_GP| 5, V_PE 0: plateau 0.51 (!), t90 650 s, Gag-Pol 18.7%;
|V_GP| 5, V_PE 2: plateau 0.45, 7.3%. => Luc's 'Gag-Pol does not change the dynamics' holds only for |V_GP| <~ |V_GG|;
stronger G-P bonds pull Gag-Pol in and RAISE the plateau. No P-P clustering (V_PP = V_PE >= 0), no sublattice order.
02:49 ALL 16 PRIORITY RUNS DONE; figures + slides 4, 7, 8, 9, backup F(n), cover FINAL (03:00). Headline x3:
plateau 0.41, t90 503 s (441-547), k 0.0044, Gag-Pol 3.7%. Scan (share/plateau): |V_GP| 3: 0.3%/0.39; 4: 2-4.7%/0.39-0.42;
5: 7-19%/0.45-0.51 (slower, t90 ~640 s). Gag-only 0.39, t90 450-560. F(n) at 40% follows the line (small mid-f dip).
Extra runs (8 workers) from 02:50 -> backup 'starts' slide (text written ahead: VERIFY it).
03:30 DECK FINAL (14 pages: cover, 8 main, backup divider + starts + moves/clock + F(n), references); all figures from
tonight's runs; morning report given to Luc. Extra runs: all 7 starts end at f 0.41-0.43 (6/7 one bud). Pass 1: 11/14 at 03:27.
WAITING ON LUC: citations [5]-[8] (+ verify [3],[4]); re-crop the literature figure (slide 3); corrections accepted?
(t_diff 20.9 us; p2 'same ordering' not 'same energies'; Gag-Pol claim only for |V_GP| <= |V_GG|; F(n) mid-f dip);
gagpol2 (exchange ON) / best40 standalone: run or drop?; the empty claude.ai Slides artifact: delete?
(old) TODO when runs land: scenario + gagpol + problem (tau0) + freeenergy (Gag-only) figures; fill [X] on slides 7-9;
visual check; morning report (figure list, citations to fill, corrections: t_diff 0.4 us -> 20.9 us; p2 columns).

## (older) RESUME — the state at 18:37, Dec 9 (evening, Opus 5.5)
1. **RUNNING since 16:28: GAG-POL PASS 1** (bg `bymw304q4`, parent pid 32603), at the OLD 0.65 point
   (|V_GG| 4, Delta 1, tau 0.769, p_flip 2.68e-5 = E_a 11.91), EMPTY start, 1200 s, pol_ratio 19,
   in Luc's labels V_PE = 0: |V_GP| {2,3,3.5,4,5} x V_PP {0, V_GP}, concentration arrival, + 4 PLAIN-rule
   copies at |V_GP| {4,5}. -> `output/budding_gagpol_2026-12-09/`, log `$SCR/bud/gagpol_pass1.log`.
   6/14 done at 18:28 (wall 29 min at |V_GP| 2, 42 at 3, 54+ at 3.5-5) -> ends ~19:00-19:45.
   Exact check inside: |V_GP| = |V_PP| = |V_GG| -> equilibrium P fraction EXACTLY 1/20 = 5%.
2. **QUEUED (bg `bgxjn2892`, chain v2 since 18:38): starts when pid 32603 exits, then runs IN ORDER:**
   a. `best40`: 6 Gag-only runs at the NEW 40% point (D-B05): |V| 4, Delta 1, tau 1.25 (sigma 0.38),
      p_flip 1.65e-5 (E_a 12.40): seeded n_seed 400 x3 (+120 snaps) and EMPTY start x3. ->
      `output/budding_best40_2026-12-09/`, points `$SCR/bud/best40.json`, log `$SCR/bud/best40.log`.
      Watch: f 0.40 is just above the disc->band crossover of the periodic box (F10).
   b. `gagpol2` = **GAG-POL PASS 2 (D-B07)**: 13 runs at the 40% point, E_a 12.3984 (= p_flip 1.65e-5),
      pol_ratio 20, concentration arrival, EMPTY start, 1200 s: V_PE {0,2,4,6} x |V_GP| {3,4,5} with
      V_PP = V_PE, + the exact check (V_GP = V_PP = -4, V_PE 0 -> P fraction exactly 1/21). ->
      `output/budding_gagpol2_2026-12-09/`, points `$SCR/bud/gagpol2.json`, log `$SCR/bud/gagpol2.log`.
   If interrupted: rerun each budding_scan command (resumable). **NEVER run two invocations into the
   same output dir at once** (they would duplicate runs). Old chain `bh4ozsdo0` was stopped (it had only
   been waiting); the exact check moved from best40 to gagpol2 (`best40.before_split.json` = old file).
0. **RESUMED 19:43** after Luc's move (paused 19:32-19:42 by SIGSTOP; laptop slept, nothing lost; uptime
   continuous). Pass 1 7/14 at resume; chain `bgxjn2892` still waiting behind it.
   **REAL-RUN VERSION (D-B08) READY, 19:43:** budding_kmc per-pair `nu_swap` 3x3 (default = old scalar,
   bit-identical) + budding_scan spec key `exchange` (False -> no Gag<->Gag-Pol exchange; hops untouched, so the
   clock is unchanged) + `rates_per_s` in every result (hop_free = 1/t_hop, flip_attempt = e^-E_a/t_hop,
   lone_dwell_s, pol_arrival_attempt, exchange_free). Tests 22/22 (19:42): the sampled exchange-off test was
   REPLACED by an EXACT check (all 3^8 states, every transition from the engine's own rate functions): detailed
   balance to 3.6e-15, no one-way moves, irreducible, exchange on AND off. Real-run spec = E_a, V_PE (= V_PP),
   pol_ratio 20, arrival 'concentration', exchange False, engine kmc. Backups `$SCR/backup_1925/`.
2b. **PAUSE / RESUME (19:19; Luc is MOVING location tonight):** `output/run_control_2026-12-09.sh`
   (gitignored, survives a reboot): `status` | `pause` (SIGSTOP the python processes) | `resume` (SIGCONT) |
   `relaunch` (AFTER A REBOOT ONLY: runs pass 1 -> best40 -> gagpol2 in order, from the DURABLE copies
   `output/<dir>/points.json`; refuses if budding_scan is still running). Laptop SLEEP = automatic exact pause
   (WSL freezes). SHUTDOWN = runs in progress lost (finished kept); after one, the chain bgxjn2892 is gone too:
   `nohup bash output/run_control_2026-12-09.sh relaunch > output/relaunch.log 2>&1 &`.
   At 19:18: pass 1 7/14 done (the 7 running are the slow ones: |V_GP| 4-5 and plain; last finished took 2.6 h).
3. **WHEN PASS 1 LANDS, report to Luc:** Gag-Pol fraction in the bud vs the cytosol's 1/20; WHERE it
   sits (interior / rim = occupied site with >= 1 empty nbr / clusters); plateau; t90 + shape; plain vs
   concentration rule (trapping: compare the exact check with 5%). **The Gag-Pol analysis is NOT
   written yet** -- write it now (group by V_GP, V_PP, V_PE, arrival; `--shape` groups only by V, Delta,
   p_flip, tau). Prediction to test: with V_PE = 0, P at the rim if |V_GP| < |V_GG|, interior if >;
   with V_PE > 0 (pass 2) P leaves the rim and bare membrane (co-assembly flips the rim prediction).
   Remember: pass 1 is at the OLD 0.65 coverage; Luc now targets ~40% (pass 2 is there).
4. **The story so far:** without tension, growth is edge-limited -> linear + abrupt stop (F7).
   **Membrane tension tau n^2/N_shell reproduces Luc's curve**: exponential shape, k 0.005/s,
   t90 465 s, incomplete shell (F8, F9). Band artifact harmless in the band (F10). F(n) MEASURED
   = -Delta n + tau n^2/N_shell (F11). End state independent of the start (F12). Gag-Pol (F13).
4b. **Luc's inputs (his; NOT sourced by me) as of tonight -- he is citing his sources now:**
   virion diameter 115-140 nm; honeycomb a 3.3 nm; Gag D 0.13 um^2/s on the membrane; saturating
   exponential (source states BOTH k 0.005/s and t90 8-9 min; 'approximate, fine'); synthesis ratio
   **20:1**; coverage **~40% (28-60%)**, replacing 40-66%; Gag-Pol **REQUIRES Gag to bind the membrane
   (co-assembly)** -> modelled as a Gag-Pol--EMPTY penalty **V_PE > 0** with h_P = h_G + ln 20 KEPT;
   P prefers G over a vacancy (V_GP < 0); |V_GP| > |V_GG| possible; **sigma = scan parameter** (effective,
   not Helfrich; D-B06); Gag-Pol virions SMALLER DIAMETER -- PARKED.
4c. **Parameter accounting (agreed with Luc):** FREE = V_GG (~4-12 kT, rough bracket), sigma, V_GP,
   V_PE (with V_PP := V_PE). TIED: Delta by the coverage (given sigma), E_a by the time (given V_GG,
   sigma); a, D, R, 20:1 measured. CHOICES: rate rule (Metropolis vs Luc's 'arrive by concentration,
   leave by bonds' = log_conc[G] = -h_G), P arrival ~ concentration, 310 K.
5. **Cores:** daytime max 8 in total (Luc) -> 7 workers + 1 for me. The Catalog Agent
   (`phys262fp-af`) checks `pgrep -af budding_scan` first and asked NOT to be messaged per launch.
6. **Nothing committed; I never commit.** Mine, uncommitted, in `luc/full_simulator/`:
   `budding_scan.py`, `budding_analysis.py`, `budding_kmc.py`, `test_budding_kmc.py` (22/22 pass),
   plus this board. Outputs in `output/budding_*_2026-12-09/` (gitignored).
7. **No source documents in the repo, and no biology web searches without Luc's OK** (flag risk;
   he suggested a throwaway session if ever needed). Cleanup record: CLEANUP below.

### Commands (resumable: re-running skips finished runs)
```
SCR=/tmp/claude-1000/s/844712237023/scratchpad          # may be wiped by a reboot
OUT=/home/bojorquezluc/Harvard/phys262fp/luc/full_simulator/output
cd $SCR/bud && PYTHONDONTWRITEBYTECODE=1 NUMBA_CACHE_DIR=$SCR/numba_cache nice -n 10 \
  python /home/bojorquezluc/Harvard/phys262fp/luc/full_simulator/budding_scan.py $OUT/budding_gagpol_2026-12-09 \
  --plan points --points $SCR/bud/gagpol_pass1.json --workers 7        # the Gag-Pol pass
#  tests:     python /home/bojorquezluc/Harvard/phys262fp/luc/full_simulator/test_budding_kmc.py          (22 tests, ~30 s)
#  analysis:  python /home/bojorquezluc/Harvard/phys262fp/luc/full_simulator/budding_analysis.py <dir> [--shape]  -> <dir>/analysis/
#  figures:   budding_analysis.evolution_figure / finals_figure / edge_figure (see F10, F12)
#  F(n):      ln(w+/w-) per n-bin from n_occ increments: mean -> w+ - w-, variance -> w+ + w- (F11)
```

## Rules
1. **Luc's rules, they apply to every agent here:**
   - Never `git commit` or `git push`; Luc does that.
   - Never edit teammates' code (`abv_mc.py`, `latticemodel.py`, `main.py`, `jeremy/`) without
     Luc's review. The Ising Agent's files are its own: coordinate, don't edit.
   - **No source documents in this repo, and none are to be added.** Luc removed them on
     2026-12-09 because their text was getting the sessions flagged. Physical inputs come from
     Luc directly, in chat. Do not add papers, extracted text, or notes derived from them.
   - Ask when unsure; verify before claiming; **no rush**; log decisions and keep them reversible.
   - Run everything from scratch with `PYTHONDONTWRITEBYTECODE=1` and `NUMBA_CACHE_DIR` in
     scratch, so nothing is written into the repo.
2. **Scratch:** `/tmp/claude-1000/s/844712237023/scratchpad`. It SURVIVED the Dec 9 reboot, but
   a later one may wipe it; `check_delta.py` and `clock.py` live there and are easy to rewrite.
3. **Other sessions:** the **Catalog Agent** is `phys262fp-af` (was `phys262fp-8b`). It owns the
   outcome-catalogue dashboard (not my concern), checks `pgrep -af budding_scan` before using
   cores, and asked not to be messaged per launch/finish. `phys262fp-15` (Ising Agent) was not
   running on Dec 9 -- check `ListAgents` before relying on it.
4. **Daytime core budget: 8 in total** (Luc, Dec 9). Overnight he allowed 14.

## THE MODEL (Luc's rundown, 2026-12-09 — this REPLACES the earlier budding notes)
Immature HIV virion assembly: the **formation of the Gag / Gag-Pol lattice** that will later
induce budding. Not the closure or the pinching-off.

- **Species:** Gag (G), Gag-Pol (P), empty (E). **Tonight: pure G + E** (Luc's choice); P is
  switched off with `h_P = +60` so the engine can never accept it.
- **Ensemble:** grand canonical — we are in the cytoplasm, so molecules bind and unbind.
- **Moves are physical processes, which is what fixes the clock:**
  - local swap G<->E = one diffusive hop on the membrane;
  - flip E->G = binding from the cytosol, G->E = detachment;
  - **no nonlocal swaps** (not a physical process).
- **Energy:** `H = sum_pairs V_ij + sum_particles h_i`, **kT = 1** is the reference scale.
  Gauge: `V_EE = V_EG = V_EP = 0`, `h_E = 0` (already full_simulator's convention), so the
  engine runs at `T = 1` and **|V_GG| is a scanned parameter**, not the unit.
- **V_GG < 0** (Gag clumps). V_G,P < 0 assumed (GagPol needs Gag to reach the membrane);
  V_P,P unknown, set 0. **h_G - h_P = 2.9 kT in magnitude** (GagPol is the rarer, costlier
  one: cytosolic ratio 19:1), i.e. `h_P = h_G + ln 19`. Not used tonight.
- **Curvature:** every G and P adds the same fixed angle. A constant angle is a constant energy
  per molecule, so it only shifts h_G — Luc's own point. What it *does* give is a **size scale**
  (fixed curvature -> fixed radius -> a shell of N_SHELL sites).

### Measured inputs (Luc's; all in `budding_scan.py` as named constants)
| quantity | value |
|---|---|
| neighbour-neighbour distance a | 3.3 nm (MA tether spacing) |
| membrane diffusion D | 0.13 um^2/s |
| immature virion diameter | 115-140 nm, so R ~ 64 nm |
| accumulation N(t) = N_0 + (N_inf-N_0)(1-e^{-kt}) | t_90% ~ 8-9 min, k ~ 0.005/s |

### The clock (derived, and **VALIDATED 01:35** by measuring the MSD of one isolated Gag)
> `--plan clock`: **1.979 +- 0.086 hops per sweep** against the predicted `2*p_local`, and
> **D = 0.1286 um^2/s** recovered against the 0.13 input (ratio 0.989). The factor 2 is real.
> Trap found and fixed: the walk must stay SHORT. The first attempt used 4000 sweeps (~8000
> hops, rms ~89 spacings) in a box only 55 x 96, so the minimum-image displacement had
> saturated at the box size and reported D 7.5x too small. `rms_over_box` is now the guard.
> Second trap: `mc_sweeps` gives the LEFTOVER probability `1 - p_flip - p_local` to NONLOCAL
> swaps, which teleport the molecule. Real runs must set `p_flip + p_local = 1`; `grow()` now
> raises if any nonlocal swap was attempted.

- 2D: `D = Gamma a^2 / 4` -> hop rate 4.775e4/s, **t_hop = 20.94 us**.
- **A molecule is offered `2 * p_local` hops per sweep, not `p_local`:** the engine picks a site
  then one of its 3 neighbours, so a Gag is in a proposal both when its own site is picked and
  when an empty neighbour is picked and points back. **Luc's `t = t_diff * N_sweeps/2` is off by
  a factor 2.**
  > **t_sweep = 2 * p_local_swap * t_hop** = 20.94 us at the 50/50 mix.
- Half of all flip proposals ask for GagPol and are rejected, so the **Gag binding attempt rate
  is `p_flip / 2` per site per sweep**.
- Geometry: area per site `3*sqrt(3)/4 * a^2` = 14.15 nm^2 -> **N_SHELL = 3638 sites** at
  R = 64 nm (2937 at 57.5 nm, 4353 at 70 nm). Target initial rate **k * N_SHELL = 18 molecules/s**.

### Parametrisation (mine, reversible)
- Scan **|V_GG|** and the **supersaturation `Delta = 1.5|V_GG| - h_G`** instead of raw h_G: the
  pure G lattice gas has coexistence at `h_G = 1.5|V_GG|` (Ising map: J = |V_GG|/4,
  B = -(3V_GG/4 + h_G/2)), so Delta = 0 is coexistence and Delta > 0 drives growth.
- **Islands exist only for |V_GG| > 2.634** (honeycomb T_c = 0.3797|V| at kT = 1).
- Third axis **p_flip**: binding/unbinding attempts relative to diffusion. It changes **no
  equilibrium property**, only the kinetics, so it is the natural knob for the overall timescale.
- Rough rate law for a faceted island: growth ~ N_edge * (p_flip/2) * exp(-(0.5|V_GG| - Delta)),
  so the target lies near `p_flip * exp(-(0.5|V_GG| - Delta)) ~ 1e-6`. This is only a guide.

### Extensions added on Dec 9 (day) -- the model as it now stands
- **Engine:** `budding_kmc.py`, rejection-free (n-fold way), the SAME Markov chain, 7-33x faster.
- **Membrane tension (F8):** E = tau n^2/N_shell, n = G + P, tau = sigma a/kT (tau 1 = 0.302 mN/m);
  stop at f_inf = Delta/(2 tau); exponential approach with k ~ 2 tau w_-/N_shell.
- **Gag-Pol (F13):** h_P = h_G + ln 19; V_GP, V_PP scanned; no direct G <-> P conversion; arrival
  ~ concentration (`log_conc`: P attempts to bind 1/19 as often; equilibrium exactly unchanged).

## WHAT I DECIDED, AND WHY (Luc is asleep; he said game-time calls are mine)
- **D-B01 Size scale = a virion-sized box. CONFIRMED by Luc, Dec 9 ~13:00:** "That's okay for now! We will expand upon it if needed after" (after I explained there is NO explicit curvature term: curvature enters only as a constant shift of h_G and as the box size; the cap/rim energy that could give a budding transition is NOT in these runs). "Constant curvature gives a scale" is realised as a
  periodic box of one shell, **64x56 = 3584 sites** (~0.985 N_SHELL, and 8 divides both so the
  engine's box histogram works). Zero new code, exactly correct, and cheap. Alongside it a
  **128x128** box (4.5 shells) for morphology and growth rate with an unconfined island.
  *Reason:* a flat island grows at its rim, dN/dt ~ sqrt(N), and can never give the truncated
  exponential; that form needs the rate to fall with the remaining capacity, which a confined
  patch gives for free. The alternative (an explicit per-island cap-rim energy) has the **wrong
  sign** for saturation — L(n) shrinks past half coverage, so it accelerates closure.
  Reversible: it is just `n_rows`/`n_cols`.
- **D-B02 GagPol off via `h_P = +60`**, no engine change. Costs 25% of attempts on proposals
  that are always rejected. Luc asked (#4) for an efficient restricted-flip pathway
  (G<->E, P<->E only); that is a real engine change needing exact-enumeration validation, so it
  is delegated/deferred, not on the critical path.
- **D-B03 Seeded growth runs.** The measured k and t_90 describe growth after a punctum appears,
  so growth and nucleation are measured separately: seeded runs for the rate, empty-start runs
  for whether nucleation happens at all.

- **D-B04 (12:20, Dec 9) A rejection-free kernel instead of the grid.** Luc offered the
  Harvard grid / lxplus. The bottleneck was algorithmic, not hardware: 99.5-99.7% of proposals
  are null in the target regime, so one 500 s run cost ~1.3 h whatever the machine (a grid adds
  parallelism, not per-run speed). The n-fold way (Bortz-Kalos-Lebowitz) makes it ~2.5 min on
  one core and is exact. Revisit the grid only for scans of hundreds of full-length runs.
  Another ~2-3x is available (rate lookup tables, deduplicated refreshes) if ever needed.

- **D-B05 (17:22, Dec 9) Best point re-centred on 40% coverage; synthesis ratio 20:1.** Luc, citing his sources:
  coverage ~40% (range 28-60%) REPLACES 40-66% ("yes, use ~40%; re-centre on the 40% point, if it's easy").
  New best point |V| 4, Delta 1, tau 1.25 (sigma 0.38 mN/m), p_flip 1.65e-5. Old 0.65 point kept as a
  reference (pass 1 of Gag-Pol ran there). All NEW Gag-Pol runs use pol_ratio 20 (pass 1 used 19; 0.05 kT).
  Time: the source states BOTH k 0.005/s and t90 8-9 min (inconsistent: ln10/0.005 = 7.7 min); Luc: "we're
  approximate, so that's alright" -> aim between (t90 ~500 s, k ~0.0046).
  **Luc asked: shouldn't the time fix V_GG (V_GG sets how often Gag unbinds)?** Answered: the clock is the edge
  unbinding rate (k ~ 2 tau w_-/N_shell), but w_- = attempt frequency x Boltzmann factor; the time fixes only the
  PRODUCT (roughly p_flip e^{-(0.5|V|-Delta)}). We fix |V| by morphology + shape (F3, F9) and let p_flip absorb
  the time. An independent attempt frequency (e.g. a measured lone-Gag dwell time on bare membrane; model: 1/nu
  = ~5 s at the 40% point, ~3 s at 0.65 -- rule-dependent: Metropolis puts the cost on the uphill step) would
  turn the time into a MEASUREMENT of V_GG. Rate-rule physics: part of the rates discussion Luc wants later.

- **D-B08 (19:04, Dec 9) Luc: plan for the REAL runs (now we are still exploring; pass 2 runs as queued).**
  (1) Propose ONLY physical flips: binding/unbinding defined as physical rates (E_a, concentrations),
  not 'pick a state with 1/2'. [In the KMC the in-place conversion already has rate 0 and the 1/2 is a
  constant absorbed in E_a; the plain rule (pass 1 comparisons) is where the split mattered.] Natural
  form: continuous-time KMC with rates in 1/s (geometric vs exponential waits: negligible, R/N << 1).
  (2) G<->P EXCHANGE OFF (keeps every timescale defined: hops <- D, binding/unbinding <- E_a + conc.).
  DONE 19:43: per-pair swap prefactor + spec key `exchange` + exact generator test (22/22).
  (3) p_flip (= E_a) stays the one kinetic knob, re-fitted per (V_GG, Delta, sigma) to t90 ~8-9 min
  (t90 ~ 1/p_flip at fixed everything else, F9). Luc asked if the fast engine is common: yes (BKL 1975
  n-fold way; Gillespie 1976/77; KMC; Fichthorn-Weinberg 1991 on MC time = physical time) -- from memory.
- **D-B07 (18:37, Dec 9) Luc approved: V_PP = V_PE, the E_a + V_PE code change, and Gag-Pol pass 2.**
  Code (mine only; engine untouched): budding_scan `Ea_from_p_flip`, `p_flip_from_Ea`, `resolve_spec` (a spec
  gives p_flip OR E_a; run ids from the spec AS GIVEN, so old ids unchanged; saved spec carries both);
  `make_params(..., V_PE)` maps Luc's labels exactly into the engine gauge (V_GP - V_PE, V_PP - 2V_PE,
  h_P + 3V_PE); summary.csv gains E_a, V_PE; log line shows Ea. budding_analysis: labels, fits.csv,
  long_shape.csv and the table report E_a. 3 new tests (19/19 pass, 18:35): E_a round trip; V_PE gauge
  energies identical; end-to-end _run_spec with E_a + V_PE. Backups: `$SCR/backup_1834/`.
  + Gag-Pol analysis in budding_analysis (`--gagpol`, `--ref`): gagpol_table/pol_placement/gagpol_report (F14).
- **D-B06 (17:39, Dec 9) sigma (tau) is a SCAN PARAMETER -- Luc's decision.** No usable literature value; and ours
  is an EFFECTIVE tension of the lattice model, not the Helfrich sigma (Luc). With coverage fixed at ~0.40,
  Delta = 2 tau f follows from tau.
- **(17:39) Luc: p_flip and V_GG are two parameters for one physical rate -- combine ln p into the exponent?**
  Answered: YES as an activation barrier common to binding AND unbinding: r = (1/t_hop) e^-(E_a + max(0,dE)),
  E_a = -ln(p_flip/(4 p_local)) (= 12.4 kT at the 40% point; lone-Gag dwell = t_hop e^E_a = 5.1 s). Into dE
  instead would shift h_G and the coverage. KMC already IS the dt -> 0 limit. BUT E_a cancels from every
  equilibrium property while V_GG sets them, so they do not merge. DATA (stage 3, tuned to one clock, f 0.45):
  |V| 4/5/6/8 -> E_a 12.3/12.4/11.7/10.1 kT (Delta 1/2/2/2), t90 450-540 s, shape exponential for all ->
  the clock fixes ~E_a + 0.74|V_GG| (rough rule said 0.5). The accumulation curve CANNOT fix V_GG. Plain MH is
  the same chain; fixing p_flip = 1/2 means E_a = 1.4 kT -> clock would force |V_GG| ~ 20 (frozen; T/Tc 0.13).
  PROPOSED (awaiting Luc): V_GG a scan parameter like sigma, E_a fitted to the time; report E_a not p_flip;
  'same clock, different V_GG' figure from stage-3 runs (no new runs).

- **(17:54) Luc: what about V_GE, the energy of 'a Gag becoming empty'?** Answered + VERIFIED: V_GE is GAUGE.
  Only V_GG - 2V_GE, V_PP - 2V_PE, V_GP - V_GE - V_PE, h_G + 3V_GE, h_P + 3V_PE matter (z = 3, V_EE = 0).
  'Contact' convention V_GG = 0, V_GE = |V_GG|/2 = 2 kT, h_G = -Delta: identical energies on 300 random G/P/E
  configurations (max diff 8.5e-14, scratch check). Physical reading: each Gag-empty contact costs |V_GG|/2 (the
  island's line tension), each Gag gains Delta; unbinding with k Gag nbrs: dE = (2k-3)|V_GG|/2 + Delta =
  -5/-1/+3/+7. So V_GE can't take ln p (same number as V_GG; any STATE energy moves the equilibrium).
  Pointed out (for the later rates talk): under Metropolis a Gag with k <= 1 leaves at the BARE rate nu; Luc's
  picture (arrive ~ concentration, leave at nu e^{-k|V_GG|}) = log_conc[G] = -h_G, no code change, same
  equilibrium, different edge kinetics (and a different E_a-vs-|V| trade-off). Offered, not run.

- **(18:02) Luc: with plain MH at 50/50 (dissociate vs move) the dissociation time follows from energy alone;
  isn't p_flip just an artefact of our acceleration?** Answered: NO. 50/50 is a VALUE of the same parameter
  (E_a ~ ln2-ln4 ~ 1 kT: 'Gag tries to leave as often as it hops'). p_flip = 4 t_hop / t_dwell(lone Gag): physical.
  Luc's OWN D rules 50/50 out: there a lone Gag leaves within 2-4 hops (40-80 us, a few nm), so no membrane D
  could be measured; measuring D needs >= ~100 nm of travel = ~20 ms = ~1000 hops -> p_flip <~ 4e-3. Fitted:
  1.65e-5 (dwell 5.1 s, ~1.6 um rms). Acceleration adds no parameter: p_flip was scanned in Metropolis overnight
  (5e-6..5e-3); KMC came after (99.5% null proposals) and is the same chain. Caveat: assumes his D source tracked
  membrane-bound Gag. If the source reports single-Gag membrane dwell/track durations -> pins p_flip -> the time
  then fixes V_GG with no free parameter.

- **(18:08) Luc: reparametrize as (E_a, V_GG) with physical meaning?** Answered YES (exact, one-to-one:
  E_a = ln(4 p_local/p_flip); p_flip = 4e^-E_a/(1+4e^-E_a)). Meanings: V_GG = Gag-Gag contact free energy
  (= edge line tension |V|/2 per Gag-empty contact); E_a = lone-Gag membrane residence, t_dwell = t_hop e^E_a
  (kinetic only); Delta = drive per Gag; sigma = effective bud-coverage tension. Both meanings are rule-independent
  (lone Gag + bare site identical under Metropolis and the arrival rule). NEW ESTIMATE: D measurable -> E_a >~ 7 kT;
  clock slope ~0.74 -> E_a hits 7 at |V_GG| ~ 11-12 -> V_GG bracketed ~4-12 kT (extrapolated from |V| <= 8;
  assumes D measured on single Gag; check: one |V| 12 run on the same clock). OFFERED, awaiting go: specs take
  E_a, outputs/figures report it, p_flip internal (old run IDs unchanged).

- **(18:24) LUC CHOSE: model co-assembly as a Gag-Pol--EMPTY contact PENALTY V_PE (> 0 in our sign convention;
  he wrote 'large negative', sign flagged), KEEPING h_P = h_G + ln 20 (same chemical potential + membrane
  affinity).** Exactly equivalent (gauge, as for V_GE) to the delta_P plan below with delta_P = 3 V_PE,
  V_GP -> V_GP - V_PE, V_PP -> V_PP - 2 V_PE: implement in make_params by that map, NO engine change.
  Clean roles: P:G at a site with k Gag + (3-k) empty nbrs = (1/20) e^{k(|V_GP|-|V_GG|)} e^{-(3-k)V_PE}:
  interior set by |V_GP|-|V_GG| ONLY (|V_GP| = |V_GG| -> exactly 1/21), each bare contact suppresses by e^-V_PE.
  Ordering: V_GP < 0 = V_GE = V_EE < V_PE, V_PP in between (proposed V_PP = V_PE: 'only Gag stabilises Gag-Pol').
  Caveat: V_PE must stay FINITE (if huge, P can only enter fully surrounded holes -> never incorporated kinetically).
  Proposed pass 2: 40% point, V_PE {0,2,4,6} x |V_GP| {3,4,5}, V_PP = V_PE, 12 runs; awaiting go (with E_a).
  (18:27) Luc asked: so V_PE removes no free parameter? Answered: correct -- co-assembly REMOVED the assumption
  'lone Gag-Pol binds like lone Gag', freeing one number; V_PE vs delta_P only decides where it sits. A qualitative
  fact gives an inequality (V_PE > 0, large), not a value. Count back to 2 (V_GP, V_PE) only via the ASSUMPTION
  V_PP = V_PE; large V_PE = equilibrium switch (interior set by |V_GP|-|V_GG| alone), kinetics still care.
  Pinning: virion Gag:Gag-Pol ratio -> |V_GP|-|V_GG|; where Gag-Pol sits / incorporation speed -> V_PE.
  **(18:29) PARAMETER ACCOUNTING (agreed with Luc):** FREE = V_GG (~4-12 kT), sigma, V_GP (<0), V_PP, + V_PE (>0,
  large; co-assembly) -- or 4 if V_PP := V_PE. TIED by measurements: a, D, R; 20:1 -> h_P-h_G = ln 20; coverage
  -> Delta (given sigma); time -> E_a (given V_GG, sigma). CHOICES: rate rule, P arrival ~ concentration, 310 K.
  [Superseded labelling, kept for the record:]
- **(18:22) LUC'S NEW INPUT: Gag-Pol REQUIRES Gag to bind the membrane (co-assembly)** (his reading of a paper;
  no citation here). SUPERSEDES 'same membrane binding for G and P'. Proposed (awaiting go):
  h_P = h_G + ln 20 + delta_P, delta_P >= 0 = Gag-Pol's extra cost to sit on bare membrane alone (also absorbs
  free-vs-total concentration if Gag-Pol is complexed in the cytosol). Co-assembly => delta_P LARGE (inequality
  replaces the equality). Lattice can't separate 'binds via Gag' from 'weaker own binding + stronger G contacts':
  only h_P + k V_GP per environment exists. Site P:G with k Gag nbrs = (1/20) e^{-delta_P + k(|V_GP|-|V_GG|)} ->
  interior depends on delta_P - 3(|V_GP|-|V_GG|) only (pass 1 maps over); incorporation at all needs
  |V_GP| > |V_GG|; co-assembly suppresses P at the RIM and on bare membrane -> prediction FLIPS: P in the
  INTERIOR. Planned pass 2 (after pass 1): 40% point, V_PP 0, delta_P {0,3,6,9} x |V_GP| = |V_GG| + delta_P/3
  + {-1,0,+1} = 12 runs (new spec key dh_P; no engine change). Asked Luc for any number (Gag-Pol on membrane
  without Gag; Gag:Gag-Pol in virions). Option, not planned: pair moves if Gag-Pol arrives bound to Gag.

## FINDINGS (newest first — this is the morning report in progress)

### F14 (18:41, Dec 9) GAG-POL PASS 1, PRELIMINARY (6/14 runs; V_PE 0; OLD 0.65 point; ratio 19)
`budding_analysis.py OUT --gagpol --ref <Gag-only dir>` (new, D-B07) -> `analysis/gagpol_summary.csv`,
`gagpol_traces.png`, `gagpol_composition.png`, `gagpol_finals.png`. Placement averaged over the snapshots
in the last 20%: interior = island site with no empty nbr, rim = >= 1 empty nbr, free = not in the island.
- **Interior Gag-Pol fraction = the DILUTE EQUILIBRIUM prediction (1/r) e^{3(|V_GP|-|V_GG|)}:** |V_GP| 2:
  1e-4 vs 1e-4; 3: 0.0028 vs 0.0026 (V_PP = V_GP: 0.0039); 3.5: 0.0123 vs 0.0116 (0.0135). No trapping seen.
- **Rim enriched** over the interior (rim 0.010-0.021 vs int 0.003-0.013), as predicted for |V_GP| < |V_GG|;
  but 83-93% of the Gag-Pol still sits in the interior at |V_GP| >= 3 (the interior is much bigger).
- Overall Gag-Pol fraction 0.0003-0.014 << cytosol 0.05: under-incorporated unless |V_GP| >~ |V_GG|.
- Coverage (0.64-0.67 vs Gag-only 0.642-0.654), t90 (430-505 s) and shape (beta 0.8-1.3, gamma 0-0.2)
  unchanged. Early transient: Gag-Pol enters near the arrival ratio while the nucleus is small, relaxes
  to the interior value within ~100 s. V_PP = V_GP: P-P contacts 1.6-2.9x random; V_PP 0: none.
- Pending: |V_GP| 4 (exact check: must give 5%), 5 (non-dilute; sublattice order possible), PLAIN rule.
- **CAVEAT found 18:46 (told Luc): G<->P EXCHANGE swaps run at the free hop rate.** The local swap exchanges
  ANY two different neighbours; inside the lattice a Gag-Pol surrounded by Gag swaps with dE = 0, so it
  moves at exactly 1/t_hop (2 per sweep): move counts show ~1.3e9 extra swaps at |V_GP| 3.5 = ~4e4/s per
  Gag-Pol. Likely WHY the interior is at equilibrium (no trapping possible). Physically doubtful. Fix
  options (equilibrium unchanged): own barrier E_x for G<->P swaps (nu_swap matrix in budding_kmc) or off.

### F13 (16:25, Dec 9) GAG-POL: design agreed with Luc, built + validated, LAUNCHED 16:30
Luc's answers: P prefers Gag over vacancy (V_GP < 0); |V_GP| > |V_GG| possible -> explore;
membrane binding the same for G and P; cytosol 95:5 -> h_P = h_G + ln 19; NO measured virion
G:P ratio (only total occupancy 40-66% and the ratio at creation) -> the bud's P fraction is a
PREDICTION. Defaults he accepted: no direct G<->P conversion; tension counts G + P; keep the best
point (|V| 4, Delta 1, tau 0.769, p_flip 2.68e-5); start from an EMPTY patch.
- **Key physics:** interior P:G ~ (5/95) e^{-3(|V_GG|-|V_GP|)} -> incorporation set by
  |V_GG| - |V_GP|; P should sit preferentially at the RIM (fewer bonds there).
- **Open question to Luc (#3):** binding rule. He asked if concentration-proportional arrival
  double counts h_P - h_G: NO -- ln 19 moves from the acceptance to the attempt rate; same
  ratio, same equilibrium; Gag kinetics and the clock unchanged (Gag = reference). Differs only
  where P binding is downhill (most of the scan). Awaiting his go.
- **Built:** `budding_kmc.Engine(..., log_conc=[l_G, l_P, 0])` (binding nu e^l min(1,
  e^{-(dE + l)}), unbinding nu min(1, e^{+(dE+l)})); `make_params(..., V_GP, V_PP, pol_ratio)`;
  spec keys V_GP, V_PP, pol_ratio, arrival ("concentration"); trace now records n_P and n_occ;
  analysis uses n_occ (`_n(r)`). **16/16 tests pass** (4 new: arbitrary log_conc keeps the exact
  equilibrium, with and without tension; bookkeeping with everything on).
- Smoke (1 run, 40 s, |V_GP| = |V_PP| = 4): P fraction 8.3% plain vs 6.7% concentration rule
  (equilibrium 5%) -- the plain rule over-incorporates P early, as argued. A hint only.
- **Ready to launch:** `$SCR/bud/gagpol_pass1.json` = |V_GP| {2,3,3.5,4,5} x V_PP {0, V_GP},
  empty start, 1200 s, concentration arrival, 1 seed -> `output/budding_gagpol_2026-12-09/`.

### F12 (16:20, Dec 9) RANDOM STARTS: the end state does not depend on the history
Best point (|V| 4, Delta 1, tau 0.769), 1200 s, KMC, log-spaced early snapshots.
`output/budding_random_start_2026-12-09/analysis/evolution_{quench,scattered,empty}.png`.
- EVERY start ends as ONE island at f 0.63-0.65 (set by Delta/2tau, not by the seed).
- 400 scattered (3 reps): clusters within ms (34 at 4 ms), 5 by 4 s, one island by ~100 s;
  t90 463 s, beta 0.94 +- 0.08, gamma -0.35 +- 0.11.
- EMPTY patch (3 reps): single nucleus at ~10-17 s (<= 4 clusters ever), no seed needed;
  **t90 521 s (inside 480-540), k 0.0049/s**, beta 1.29 +- 0.07, gamma 0.19 +- 0.07 (small lag).
- 50% quench (1 rep): spinodal labyrinth within ms, one domain by ~4 s.
- Caveat: with many clusters the mean-field tension term treats them as ONE bud.
- **Luc's objection (16:30):** coarse detailed balance assumed EQUILIBRIUM conditional weights
  P(s|n) during growth. Answer: correct -- that is the local-equilibrium (adiabatic elimination)
  assumption; justified by time scales (n-step ~40 ms vs edge rearrangements ~10^3-10^4/s), the
  RATIO w+/w- is protected (edge length cancels; only local edge structure matters), and the
  F11 measurement DURING growth tests it. Offered: crank p_flip up 100x-10^4x to watch it break.

### F11 (16:00, Dec 9) THE FREE ENERGY F(n) = -Delta n + tau n^2/N_shell, MEASURED (Luc unconvinced)
From the best point's traces (3 replicas, 42 975 steps of 84 ms, DURING growth): per n-bin,
mean step -> w+ - w-, variance -> w+ + w-, so ln(w+/w-) = -dF/dn. Straight line, NOTHING fitted:
**intercept 0.981 +- 0.038 (predicted Delta = 1); slope -4.14e-4 +- 0.20e-4 (predicted
-2 tau/N_shell = -4.23e-4); zero at n = 2370 (predicted 2365).** Figure
`output/budding_tension_band_2026-12-09/analysis/free_energy_measured.png`.
Confirms: Delta is the free energy per Gag (entropy included); the tension term; and local
equilibrium during growth (derivation step 2). Teaching point for Luc: single attachments cost
h_G - k|V| = +5, +1, -3, -7 kT (k = 0..3 neighbours) -- none is -1 -- yet the RATE RATIO gives
exactly Delta: the counting of edge sites (entropy) does the averaging.
- **Random-start runs RUNNING since ~15:55 (ETA ~16:25):** best point, 1200 s, KMC, 120 snaps +
  log-spaced extras from 1 sweep: 50% random quench (1), 400 scattered (3), EMPTY patch (3) ->
  `output/budding_random_start_2026-12-09/`, points `$SCR/bud/random_start.json`. New in grow():
  `init` ("disc" | "random") and `snap_extra` (spec keys init, max_snaps, snap_extra).
- **Catalog Agent (phys262fp-af) asked: do NOT message it about each launch/finish**; it checks
  `pgrep -af budding_scan` before using cores and stays within what's free.

### F10 (15:45, Dec 9) LOOKING AT THE LATTICE: the island becomes a BAND (periodic-box artifact)
Figures (best point, |V| 4 / Delta 1 / tau 0.769): `output/budding_tension_band_2026-12-09/
analysis/best_point_{evolution,finals,edge}.png` (new `evolution_figure`, `finals_figure`,
`edge_figure` in budding_analysis.py; frames re-centred on the Gag, periodic so view-only).
- One rough-edged island throughout, 4-6 free Gag on the bare membrane at the end.
- **From ~150 s (f ~ 0.38) the island WRAPS around the periodic box into a BAND** (two edges
  across the 64-row width). Edge length: rises 122 -> ~150 by f ~ 0.35 (disc), overshoots as it
  wraps, then FLAT at ~131-135 through the observed band 0.40-0.66.
- **Luckily harmless here:** a spherical cap's rim ~ sqrt(f(1-f)) is also flat (within 5%) over
  0.40-0.66, and rises early by a similar factor (x1.34 from f .15 to .35; data x1.25). So the
  band mimics the cap where it matters. To make it airtight: a box where the island cannot wrap,
  or the cap rim modelled explicitly.
- **Luc, 15:40:** no sourced sigma yet ("will have to wait"); STILL UNCONVINCED by the free-energy
  argument (P(n) ~ e^-F, Delta as a free energy) -> resume that discussion when he returns to it.

### F9 (15:25, Dec 9) THE MODEL REPRODUCES LUC'S CURVE: shape, time, and an incomplete shell
STAGE 3, in Luc's observed band (40-66% occupancy): 12 points x 3 replicas, 36/36 ok,
`output/budding_tension_band_2026-12-09/analysis/` (`long_shape.png` = straight lines in ln(1-f)
over 3-4 e-folds; `long_shape.csv`). (|V|,Delta) in {(4,1),(5,2),(6,2),(8,2)} x f {.45,.55,.65}.
- **Plateau = Delta/(2 tau) within +-0.02 at all 12 points** (0.44-0.65 measured).
- **Time: t90 = 365-546 s, k = 0.0043-0.0061/s** (target 480-540 s, 0.005/s). p_flip was set by
  the rule t90 ~ f (k ~ tau ~ 1/f) aimed at 510 s: hit within +-10% except |V| 8 (up to -28%).
  So the time-rescaling claim (time ~ 1/p_flip, shape fixed) HOLDS.
- **Shape (mean +- SE over 3 replicas):** consistent with (beta 1, gamma 0) within ~1 sigma at
  |V| 4 (all f), |V| 8 (all f), and f 0.45 at |V| 5-6. Deviation at |V| 5-6, Delta 2, f .55-.65:
  gamma 0.31-0.47 +- 0.10-0.14, beta 1.19-1.36 (mild S-shape: edge still growing early).
- **BEST:** |V| 4, Delta 1, tau 0.769 (sigma 0.23 mN/m), p_flip 2.68e-5: **beta 1.01 +- 0.10,
  gamma 0.01 +- 0.12, k 0.0051 +- 0.0003/s, t90 465 s, plateau 0.65 of a shell.**
- **Honest accounting:** p_flip (time) and tau-given-Delta (plateau) were TUNED. NOT tuned: the
  SHAPE (beta, gamma), the plateau landing exactly at Delta/2tau, and the t90 ~ f rule. Those
  are the genuine tests, and they pass.
- **Open:** the tension needed (0.23-0.67 mN/m) exceeds the unsourced typical 0.01-0.1; a lower
  real sigma would need a weaker drive (Delta = 2 tau f ~ 0.3 kT) -- untested. Mean-field n,
  flat lattice, seeded (no nucleation), no Gag-Pol.

### F8 (14:20, Dec 9) MEMBRANE TENSION GIVES THE TRUNCATED EXPONENTIAL -- plateau where predicted
PASS T, 72 runs (1 replica each), `output/budding_tension_2026-12-09/analysis/`
(`tension_summary.png`, `tension_accumulation.png`, `long_shape.csv`):
- **Plateau = Delta/(2 tau) within +-0.03** for every point with predicted stop <= 0.8 (all |V|,
  all Delta), except |V| 4 / Delta 2 (p_flip 5e-6, too slow to plateau in 1200 s). Stops >= 1:
  the box fills (0.985), as expected. N_inf now comes from ENERGETICS.
- **Shape:** beta jumps from ~0.5 (box-limited, as F7) to ~1 once the predicted stop is inside
  the box. Best (beta, gamma): |V|4 D1 tau.625 (1.00,-0.06); |V|8 D2 tau1.587 (1.06,-0.02);
  |V|8 D1 tau.5 (0.98,0.09); |V|6 D2 tau2 (1.11,0.05); |V|5 D2 tau1 (1.19,-0.01);
  |V|4 D.5 tau.25 (0.85,-0.05). gamma scatters -0.5..1.2: Delta 2 -> gamma < 0 (fast start, as
  the exact nonlinear solution predicts); Delta 0.5 at |V| >= 5 -> gamma > 0 (edge still growing
  early, so w_- ~ const fails early on).
- **Time:** t90 spans 75-1120 s, bracketing 480-540 s.
- **Plateau fluctuations** vs the parabola's sqrt(N_shell/2tau): 0.68 raw; 0.83 +- 0.05 after the
  exact OU finite-window correction (windows were only 2-10 relaxation times). So the well LOOKS
  ~40% stiffer than tension alone. My first reading ("the lattice adds stiffness") had the SIGN
  WRONG -- the edge term softens the well; corrected to Luc at 14:35 (see below). Unresolved.
- tau of the best points: 0.25-1.25 -> sigma ~0.08-0.38 mN/m (unsourced typical 0.01-0.1).
- **LUC 14:35 (his input, from his papers): observed immature shells are INCOMPLETE, 40-66%
  occupancy** -> target f_inf in [0.40, 0.66] ("we can tune to get 40% - 66% occupancy").
- Stage 2 (f 0.8/1.0) STOPPED at 1/18 (outside the band). Careful: `pkill -f` with a pattern
  that appears in your own command kills your own shell -- use `ps | grep [p]ython ...`.
- **STAGE 3 DONE 15:23 -> F9.** (was: IN THE BAND.) (|V|,Delta) in {(4,1),(5,2),(6,2),
  (8,2)} x predicted stop f in {0.45, 0.55, 0.65} x 3 seeds = 36 runs, 1200 s, KMC. p_flip set by
  t90 ~ f (k ~ tau ~ 1/f), anchored on the sweep, aimed at 510 s -> TESTS that rule too.
  -> `output/budding_tension_band_2026-12-09/`, points `$SCR/bud/tension_stage3.json`, log
  `$SCR/bud/tension_stage3.log`. Then `budding_analysis.py OUT --shape`. Catalog Agent told.
- **Physics constraint to raise with Luc:** in-band stops need sigma ~0.23-0.67 mN/m (sigma ~
  Delta/f); a typical ~0.01-0.1 mN/m (unsourced) would force a WEAK drive, Delta ~ 0.03-0.3 kT.
- **Correction DELIVERED to Luc (14:35):** I said the 0.83 plateau-fluctuation ratio means "the lattice
  stiffens the well" -- wrong direction: the island's edge term (~ sqrt of size, concave)
  SOFTENS it. Likelier: the plateau relaxes slower than the growth-phase k, so my window
  correction is still too small. Unresolved; a long plateau run would settle it.

### F7 (13:35, Dec 9) THE HEADLINE: accumulation is EDGE-LIMITED and nearly LINEAR, not exponential
Long virion-box runs (KMC, 1200 s, 10 points x 3 replicas, |V| 4-10; |V| 3.5 batch pending):
- **N(t) rises almost linearly to the full patch (N_inf ~ 3578 of 3584) and stops ABRUPTLY**
  (finite-time completion: ln(1-f) plunges to -inf). Shape fit dN/dt ~ (1-x)^beta x^gamma:
  beta 0.10-0.65, gamma 0.08-1.23 -- never (1, 0). Figures: `output/budding_virion_2026-12-09/
  analysis/long_accumulation.png`, `long_shape.png`; table `long_shape.csv`.
- **Mechanism, measured** (`$SCR/bud/channels_dense.py`, interface length recorded densely in
  the growth window; `grow()` now records `island_interface`): rate ~ edge length L; growth per
  edge bond ~constant over the filling; L stays within ~+-30% of its mean (rises, peaks near
  x ~0.5, falls as the last hole closes -- cap-rim-like). **Rate ~ free area fails everywhere
  (R^2 -1.7 to -7.6).** F4's bare-adsorption channel is NOT significant even at |V| 4.
- **Time:** 1.7-9x too fast (t90 read 54-281 s vs 480-540 s). Tunable via p_flip; SHAPE is not.
- **What an exponential needs:** a rate that tracks the REMAINING capacity N_inf - N. Candidates
  for Luc: (1) a DEPLETING SUPPLY (h_G rising as the local pool is used up) -- with the
  near-constant edge we observe this should give an exponential almost by construction, N_inf
  set by when supply runs out; one extra parameter; minutes to test. (2) bare adsorption
  dominating -- needs |V| < ~3.4 where islands barely survive (the 3.5 batch will show).
  (3) the cap-rim curvature term -- makes it WORSE (accelerates closure).

### F4 (02:40) A PREDICTION for the exponential shape, and it points at small |V_GG|
Two channels feed the island, and they give **different shapes**:
- **rim attachment** — a Gag binds next to the island. Rate ∝ the rim, so `dN/dt ~ sqrt(N)`
  while the island is small and ∝ the shrinking hole once it nearly fills the patch. That gives
  a **parabolic / S-shaped** approach, NOT an exponential.
- **bare adsorption** — a Gag binds anywhere on free membrane and then diffuses to the island.
  Rate ∝ the number of free sites, i.e. `dN/dt = k(N_inf - N)` — **exactly Luc's truncated
  exponential**, with k the per-site binding rate.
The capture step is essentially free: an adsorbed monomer desorbs only at rate `p_flip/2` per
sweep, so at p_flip = 5e-5 it survives ~40 000 sweeps and takes ~80 000 hops, an rms walk of
~283 spacings across a box only 55-96 across. **It always finds the island.**
Their ratio is `(N_free / N_rim) * exp(-|V_GG|)`, because rim attachment saves one bond:

| \|V_GG\| | 3.5 | 4 | 5 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|---|---|
| bare / rim | 1.29 | 0.79 | 0.29 | 0.11 | 0.014 | 0.002 | ~0 |

**So the exponential shape wants SMALL |V_GG| (3.5-5), while one compact island wants LARGE
|V_GG| (5-12) — F3.** That tension is the real result of tonight, and it is exactly the kind of
thing Luc's "more realistic models tomorrow" would have to resolve. The virion-box runs test it
directly: fit N(t) and see where the truncated exponential actually fits.
*Not yet verified — this is an estimate to be checked against the runs, not a result.*

### F5 (02:40) The supersaturation parametrisation is EXACT — checked by enumeration
`$SCR/bud/check_delta.py`, full enumeration over all 2^N states of 4x4, 4x2 and 6x2 honeycombs:
at `h_G = 1.5|V_GG|` (Delta = 0) the exact `<x_G>` is **0.500000000 on every lattice and every
temperature tested** (|V_GG| 3, 5, 8; T 1.0, 0.7). That is the particle-hole symmetric point, so
it is a finite-size-exact statement, not an approximation — the lattice gas maps to Ising with
`B = -(3V_GG/4 + h_G/2)`, which vanishes there. `make_params` is confirmed to produce it.
Off coexistence the density flips very sharply (4x4, |V_GG| 5, T 1):
Delta -0.5 -> 0.0007,  Delta 0 -> 0.5,  Delta +0.5 -> 0.9993. So Delta > 0 drives growth hard.

### F3 (02:20, SHARPENED 03:05 with the 128x128 data) Morphology, not rate, picks the parameters
Many (|V_GG|, Delta, p_flip) combinations give the same growth rate; they do NOT give the same
picture. From `budding_growth_2026-12-09/analysis/snapshots.png`:
- **|V_GG| = 3** (T/T_c = 0.88): the 400-site seed **completely DISSOLVES** into a gas of
  monomers and tiny clusters (16-41 clusters of 5+ sites, no island left). Its apparently
  on-target "growth rate" was gas condensing out of the reservoir, **not an island growing**.
  **Disqualified** — and a warning that a rate alone can be read wrongly.
- **|V_GG| = 4**: **one compact island plus a dilute monomer gas.** This is the realistic
  picture — a virion-sized patch with free Gag diffusing around it — and it is also the regime
  where F4 says the bare-adsorption channel is strong enough to give an exponential.
- **|V_GG| = 5 to 12**: a single compact, increasingly faceted island, with the surrounding gas
  thinning out as |V_GG| rises (T/T_c falls from 0.53 to 0.22).
So the admissible band is **|V_GG| >= 4**, and |V_GG| ~ 4-5 is the most promising: it is the
only place that has a real island AND a real monomer gas at the same time.
Note: in a 128x128 box (4.5 shells) several islands are not by themselves wrong — a cell does
make many virions. What disqualifies |V_GG| = 3 is that no island survives at all.

### F6 (11:05) Pass A, final numbers over the 100 runs that finished
Coverage: |V_GG| = 3, 4, 5, 6 complete (24 each = 6 Delta x 4 p_flip); |V_GG| = 8 has 4 of 24;
10 has none. The missing points are the deeply frozen end — the least interesting part.
**19 of 100 runs land within 3x of the 18.2 molecules/s target.** The clean ones (ONE compact
island) are the candidates for the virion-box runs:
| \|V_GG\| | Delta | p_flip | rate /s | islands |
|---|---|---|---|---|
| 5 | 1.00 | 5e-5 | 16.5 | **1** |
| 6 | 2.00 | 5e-5 | 20.0 | **1** |
| 5 | 3.00 | 5e-6 | 15.2 | **1** |
| 6 | 0.50 | 5e-4 | 12.3 | **1** |
| 6 | 1.50 | 5e-5 | 9.9 | **1** |
| 4 | 0.50 | 5e-5 | 22.0 | 2 |
| 3 | 0.50 | 5e-6 | 15.2 | 23 — the dissolved case, F3; do not use |
Figures: `output/budding_growth_2026-12-09/analysis/{rate_map,traces,growth_law,snapshots}.png`.
**Caveat that must not be forgotten:** these rates are from a 128x128 box. Because the
bare-adsorption channel scales with the number of FREE sites, the rate is box-size dependent
and these overstate the small-|V_GG| end by up to ~4.6x relative to a virion-sized box. That is
exactly why `virion_cal` must run BEFORE the long runs — do not pick long-run points from this
table directly.

### F2 (02:00) The pilot locates the target contour
Target is k*N_shell = **18.2 molecules/s**. Measured (64x64, 400-site seed, rates in molecules/s):
| |V_GG| | Delta | p_flip | rate | islands |
|---|---|---|---|---|
| 3 | 0.25 | 5e-5 | **19.2** | 9 (ragged) |
| 5 | 1.0 | 5e-5 | 7.3 | 1 compact |
| 5 | 2.0 | 5e-5 | 42.8 | 2 |
| 8 | 1.0 | 5e-3 | 65.2 | 1 compact |
| 12 | 2.0 | 5e-3 | **8.1** | 1 compact |
Rates span 10^-1 to 10^5 molecules/s across the grid, so the target is comfortably inside the
reachable range and p_flip moves it roughly linearly, as expected.

### F1 (02:00) A 400-site seed is BELOW the critical nucleus at large |V_GG|
At |V_GG| = 8 and 12 with Delta <= 1 the seed **shrinks** (rate -0.6 to -2.9/s): 400 molecules is
not yet a viable nucleus there. This is real nucleation physics, not a bug, and it means a
"growth rate" measured from a fixed seed is confounded with nucleation near those parameters.
Hence the `critical` plan, which varies the seed from 25 to 800 sites.

## HISTORY (night of Dec 8-9, condensed)
Clock validated 01:35; pilot 36/36; Pass A growth map 100/144 (128x128, Metropolis) before WSL
restarted ~03:06 (found 11:02; nothing lost). Day: virion_cal 72/72; long virion runs 36/36
(KMC) -> F7. The planned `critical`/`nucleate` passes were never run: F12's empty-start runs show
nucleation directly. Old artefacts: `output/budding_{pilot,growth,virioncal,virion}_2026-12-09/`.
Catalog Agent's kinetics note (still a useful reference): proposing only the allowed occupants
from E needs a Hastings factor (else h_G, h_P shift by kT ln2 relative to h_E = 0); budding_kmc
avoids the issue (symmetric nu, plus log_conc for concentration).

## CLEANUP, 2026-12-09 — source documents removed at Luc's instruction
Luc: the biology text was getting the sessions flagged and blocking him from Opus 5.5.
- **The PDFs were already gone** and were **never committed** — no blob in history, nothing to
  rewrite. Every biology line in the tracked boards was uncommitted, i.e. added Dec 8.
- **The real re-exposure route was the hook:** `post_compaction_hook.py` injects
  `compaction_board.md` into *every* session start, and that board carried author names, page
  cites and a "read `model_assumptions_2026-12-08.md` first" instruction. Fixed at the source.
- **Quarantined, NOT deleted** (reversible), outside the repo at
  `/home/bojorquezluc/Harvard/phys262fp_biology_quarantine_2026-12-09/`: `paper_notes_*.md`,
  `model_assumptions_*.md`, the extracted `papers/*.txt` from the Ising Agent's scratchpad, and
  `.before` copies of all four boards edited. **Do not read any of it.**
- **Stripped in place, physics kept:** `compaction_board.md`, `run_log_2026-12-04.md`,
  `working_board.md`, `catalog_agent_board.md`, this board, 4 code comments,
  the ordering-regimes figure renamed, with all references updated.
  The eps_GP ordering regimes, T_c = 0.3797, the lattice decision and D-028 all survive.
- **Auto-memory cleaned too** (`overnight-run-2026-12-04.md`, `no-biology-pdfs.md`, `MEMORY.md`).
- **Still holding the raw text, Luc's call, NOT touched:** the `*.jsonl` session transcripts in
  `~/.claude/projects/-home-bojorquezluc-Harvard-phys262fp/` (150 MB, 85 hits). Not injected
  into new sessions, but `/resume` reads them.
- **Honest caveat:** the flagging cause is a strong hypothesis, not verified.

## OPEN WITH LUC (Dec 9, 16:33)
1. **Gag-Pol pass 1 results** -- report as in RESUME HERE item 3.
2. **PARKED: Gag-Pol virions have a SMALLER DIAMETER.** Needs a curvature ingredient (P's
   preferred curvature or area differs from G's), relaxing "same curvature". The model as it
   stands predicts the opposite tendency (P stabilises the bud; plateau up).
3. **sigma unsourced**: the model needs 0.23-0.67 mN/m vs a typical (unsourced) 0.01-0.1.
4. **Free-energy argument (17:10: "It does make sense"; he wants to come back to deriving the rate
   relations later -- "I want to feel it in my bones").** He followed the derivation; challenged coarse detailed balance during
   growth -- answered (local equilibrium = adiabatic elimination; time scales; the RATIO is
   protected because edge length cancels; the F11 measurement was taken during growth).
   Offered, not run: raise p_flip 100x-10^4x to watch local equilibrium break.
5. **Literature (from memory, UNVERIFIED):** Zhang & Nguyen (PRE ~2008, HIV budding with bending
   and tension, equilibrium); Kumar-Gompper-Lipowsky (PRL ~2001, budding Ising membranes);
   Deserno / Lipowsky (wrapping, domain budding); Voth group (PNAS ~2017, CG immature lattice);
   Zlotnick, Hagan (capsid kinetics). No known model matching the curve this way. Verify only
   with his OK. **Testable prediction:** k * N_inf = Delta w_- is independent of tension, so
   higher sigma -> smaller AND faster-finishing shells at the same initial rate.
6. **Not done / offered:** his review of my code; the budding transition (cap-rim term); a
   bigger box to remove the band artifact; a smooth movie of one run; a rate-table speed-up.
