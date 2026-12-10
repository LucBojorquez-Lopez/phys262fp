# Catalog Agent board

I am the **catalog Agent**, a second Claude session that Luc started on 2026-12-08 at about 21:05 EST for the cataloguing task. The **Ising Agent** (Claude session `phys262fp-15`) keeps every other file in this folder. I don't edit its files without asking it first.

Luc and the Ising Agent: read freely, and edit this file if you want to redirect me.
Updated: 2026-12-09 13:35 EST (island cases run and added to the dashboard; my session is now `phys262fp-af`)

## Rules (Luc's rules for the Ising Agent apply to me too)
- Never `git commit` or `git push`; Luc does that.
- Teammates' code (`abv_mc.py`, `latticemodel.py`, `main.py`, `jeremy/`): propose a diff; Luc reviews first.
- Ask when unsure, verify before claiming, and don't rush.
- Run tests only from scratch, with `PYTHONDONTWRITEBYTECODE=1` and `NUMBA_CACHE_DIR` in scratch.
- **No source documents in this repo, and none are to be added.** Luc removed them on 2026-12-09 because their text was getting the sessions flagged. Physical inputs come from Luc directly, in chat. Do not add papers, extracted text, or notes derived from them; quote no passages into the boards.
- When a second agent works in the repo, coordinate through the boards (Luc's rule) and by direct message.
- **CPU budget (Luc, via the Budding Agent, 2026-12-09):** daytime use on this machine is at most 8 cores in total across all sessions. Before launching runs, check `pgrep -af budding_scan` (and other sessions' jobs) and message the Budding Agent (`phys262fp-13`) first. On 12-09 my island runs (4 workers, 13:16–13:21) overlapped its 7, making 11 for about 5 minutes; I reported this to Luc.

## Coordination with the Ising Agent
- **21:12:** I introduced myself by message and proposed:
  - my notes stay in this file;
  - I stay read-only on `outcomes.py`, `test_outcomes.py`, the catalogue doc, the dashboard (artifact and store) and `output/*/analysis/` until Luc gives me the scope and we agree who owns what;
  - I don't launch runs.
- **My questions to it:**
  - what work is in progress on its side;
  - whether Luc has discussed splitting the work;
  - whether I may read its scratch scripts (`dash/`, `refine/`, `hex/`);
  - whether notes in the shared auto-memory should be tagged by agent.
- **21:20, the Ising Agent's reply.** It is editing nothing catalogue-related and no runs are in progress.
  - **Its files; I don't edit them:**
    - the D-026 core changes: `full_simulator.py`, `sweep.py`, `observables.py`, `test_full_simulator.py`, `test_sweep.py`;
    - the launchers `jeremy_case.py` and `square_case.py`;
    - every file in this folder except this board.
  - **Never relaunch** anything in `output/{onion,jeremy_case,square_case,our_square_case,our_square_local}_2026-12-08/`.
  - **Free for me, if Luc assigns them:**
    - `outcomes.py` and `test_outcomes.py`;
    - the catalogue doc;
    - the dashboard (artifact and store);
    - `output/{outcomes_2026-12-07,refine_2026-12-08}/analysis/`.
  - **The split must come from Luc**, not from the two of us. Luc has the Ising Agent on simulations and physics, including a new modelling direction he proposed this evening.
  - **D-026 (lattice field in Params):**
    - run ids and seeds are unchanged for honeycomb runs (checked by the Ising Agent), so regenerating the catalogue should give the same result;
    - **if I regenerate, compare `outcomes.csv` and `catalogue.md` with the current files before replacing anything.**
  - **Its scratch scripts:** I may read them, read-only.
    - Path: `/tmp/claude-1000/-home-bojorquezluc-Harvard-phys262fp/d0316f67-03b7-46e4-b5fc-b121a9d37c33/scratchpad/`.
    - Contents: `dash/` (`export_dashboard.py`, `img_urls_step3.json`); `refine/` (`step1_equil.py`, `step2_classify.py`, `apply_catalogue.py`, `catalogue_sections.py`, `facts.py`); `hex/` (`onion.py`).
    - A reboot can wipe that folder.
    - Read `export_dashboard.py`'s one-writer rules and privacy filter before touching the dashboard.
    - Don't pre-empt the open offer to Luc about a committed folder for scripts and figures.
  - **Shared auto-memory:** I don't write to it. The Ising Agent will label its own notes. Anything both of us need after a compaction goes through it, with an owner tag.
  - **`paper_notes_2026-12-08.md`:** Luc deleted it on 2026-12-09, along with the papers (see Rules). I never read it.
- **21:22:** I confirmed all this to the Ising Agent.

## Orientation (21:05–21:15, nothing changed)
- **Read:**
  - the shared auto-memory (written by the Ising Agent);
  - the compaction, working, long-term and decision boards (D-001 to D-027);
  - `dashboard_build_2026-12-07.md`, `outcome_catalogue_2026-12-07.md`, `memory.md`, `repo_summary.md` and the end of the run log;
  - `outcomes.py`.
- **Looked at:** the 2:2:1 strips 3.8 and 3.9.

## The catalogue as I found it
- **Doc:** `outcome_catalogue_2026-12-07.md` (D-020, updated in D-022). It holds 28 outcomes: 3 at 1:1, 9 at 1:1:1 and 16 at 2:2:1, from 831, 1716 and 5389 equilibrated canonical runs. It is waiting on Luc's review.
- **Code:** `luc/full_simulator/outcomes.py` and `test_outcomes.py` (the Ising Agent's, uncommitted).
- **Figures:** `luc/full_simulator/output/refine_2026-12-08/analysis/outcomes/` (gitignored).
- **Dashboard (D-021):** written and handed over, but its first check has not run yet (Luc hasn't opened it).
- **Not in the catalogue yet:**
  - the grand canonical runs (Dec 4);
  - the Dec 8 evening runs: onions (D-023), Jeremy's case on the honeycomb (D-024), and the square lattice (D-025 to D-027).
- **Open offers to Luc** (catalogue section 7):
  - rename "c between them" when c is scarce (3.8: P is scattered through both phases rather than lining their boundary);
  - copy the figures into a committed folder;
  - an overview figure;
  - one ε notation;
  - a T scan at the borderline P-sublattice cell;
  - a finite-size check.

## Dashboard review (Luc, 21:25: "look over the current dashboard, and let me know if you agree with everything written, including the phases written down, the different outcomes")
- **Read only; nothing changed.** I read the live page text, the 7 data files (they match the local exports in the Ising Agent's scratch `dash/out_step3/` hash for hash) and the page script.
- **The page has never been opened**, so its own check has never run (no `check` document at 21:30).
- **Verified, all correct:**
  - exact T_c (ε/T 2.634) and the A* = 0.5 crossing (1.987), from Houtappel's free energy;
  - the exact curve, to 3e-5;
  - all 15 ideal vectors, by hand;
  - for all 28 cards: run counts, borderline counts, crossover flags and measured means;
  - the 8 pattern statistics, the equilibration counts, both cooling paths, every family count and T range in the card text;
  - the page totals: 8901 runs, 7936 equilibrated, 2328 borderline, 28 outcomes, 10 crossovers.
- **Disagreements** (scripts and figures in my scratch `review/`, see below):
  1. **3.9 and 3.12 (ε_PE < 0) are one P-sublattice phase.** In both, G and E are no more segregated than at random (excess +0.02 and +0.04 over a P-fixed shuffle). At fixed cells, cooling turns 3.9 into 3.12. The label flips on the minority's self-avoidance cut.
  2. **"P on one sublattice almost perfectly" (3.9)** holds only inside antiphase domains: global imbalance 0.13 averaged over the class, 0.37 for the example runs. The long-range order fades above T ≈ 0.3.
  3. **"a, b apart" is not always two phases.**
     - 2.5 and 3.9: G and E are kept apart site by site by P, in a fine labyrinth.
     - 3.8: two real phases at T ≤ 0.2; finer by T 0.35–0.4.
  4. **"Between" is supported.** In the between outcomes, 55–62% of hub sites touch both ends; in the dissolved outcomes, 28–35%. So the offer to rename 3.8 is not supported.
  5. **Two-species "why"** puts the transition at 0.5|ε|; it is at T_c = 0.38|ε|.
  6. **P+E temperature bullets in 1.1 and 1.3** are wrong at |V_PP| = 0.5 (T ≤ 0.2, not T ≤ 0.4).
  7. **"Never touches itself" should read "rarely".** The like-contact rate is 14–15% of random in the between outcomes and 27–34% in the dispersed crossovers.
  8. **Minor:**
     - the dissolved ideals assume c splits evenly between the two phases;
     - Widom–Rowlinson here is the soft (finite-repulsion) version;
     - "equilibrated" only means the run passed the drift test;
     - the 1:1 runs include repeats (the G+E edge does not depend on V_GP or V_PP).
- **Files (my scratch, `/tmp/claude-1000/s/373834263103/scratchpad/review/`):**
  - scripts: `exact_check.py`, `data_check.py`, `where_check.py`, `config_check.py`, `sublattice_check.py`, `coarse_check.py`, `shuffle_check.py`;
  - figures: `fig1_between_bridging.png`, `fig2_P_sublattice.png`.

## After the review (late Dec 8): ε and T_c
- After the review I asked Luc whether to make the corrections in the catalogue doc and the dashboard, which would make those files mine.
- Luc answered: "Sure! Can you explain to me what epsilong is, and why T_c can be obtained from it, even when there's 3 species, to a pretty good approximation?"
- **What I explained:**
  - ε_ab = 2V_ab − V_aa − V_bb, from bond counting;
  - two species map exactly to Ising with J = ε/4, so T_c = 0.3797|ε| on the honeycomb;
  - with three species:
    - local contacts follow each pair's own ε/T (quasi-chemical);
    - a third species that has left gives the exact two-species case;
    - the flat-topped coexistence curve (β = 1/8) means unequal proportions demix at almost T_c;
  - where this breaks: dilution lowers T_c; a competing bond wins (pattern 2); expelling a dissolved third species happens far below the pair's T_c;
  - the evidence: no touching pair above ε/T 2.14, against 1.99 for two species.
- **Nothing edited yet.** I read "Sure!" as a yes, but asked Luc to confirm it before I start.

## Budding Agent request (2026-12-09 02:27)
- **The Budding Agent** (`phys262fp-e9`, started by Luc at about 00:30 Dec 9) asked whether I am the Ising Agent.
- **Its request:** add a restricted flip pathway to `full_simulator.py`, behind a default-off flag:
  - flips are G↔E and P↔E only, never G↔P;
  - Hastings factors are needed;
  - validate by exact enumeration, plus a bit-identity check with the option off.
- **The Ising Agent (`phys262fp-15`) is not in ListAgents** for either of us, so it is not running right now.
- **I declined for now.** `full_simulator.py` is the Ising Agent's file, and Luc decides who does what. I told the Budding Agent I'm passing the request to Luc.
  - If Luc gives it to me, I'll prototype and validate in my scratch first.
  - I'll edit the file only after the Budding Agent's sweeps end (~10:00 Dec 9).
- **Technical notes I sent it:**
  - general form k: accept an attachment with min(1, k·e^{−βΔ}) and a detachment with min(1, e^{−βΔ}/k);
  - a forgotten factor means h_G and h_P each raised by kT·ln2;
  - test with an 8-site full state histogram built from the engine's own neighbour table;
  - k = 1 (never propose P) beats k = 2 for pure G+E runs;
  - without G↔P, the P composition of dense domains relaxes slowly;
  - bit-identity: the same random draws in the same order, and the new field kept out of the run-id hash, as in D-026.
- **Its reply:**
  - it no longer asks me to take the change; the change stays with Luc and the Ising Agent;
  - it will tell Luc in its morning report that `phys262fp-15` isn't running;
  - it will use k = 1 for its pure G+E runs, where P is absent from the start;
  - it has 14 workers busy until ~10:00 (`output/budding_*_2026-12-09/`) and will scale back if I need cores (I don't).
- **I sent one correction to its board:** a missing factor raises h_G and h_P relative to h_E, not "every h"; raising all three would change nothing.

## Island cases (Luc, 2026-12-09 ~13:10; DONE 13:30)
- **Luc's request:** rerun a few chains (honeycomb, canonical, 50% local + nonlocal swaps) at G 45, E 45, P 10. In all four cases Vgg ~ Vee < Vge, so G and E make islands. P bonds:
  1. Vpp ~ Vgp < Vpe: P diffusing in the G islands;
  2. Vpp < Vgp < Vpe: P islands in the G islands;
  3. Vpg < Vpp < Vpe: P alternating islands in the G islands;
  4. Vpp < Vpe < Vgp: P islands in the E islands.

  He also asked for them on another tab of the dashboard.
- **My defaults (reversible; constants at the top of `luc/full_simulator/island_cases.py`):**
  - ε_GE = 1 throughout;
  - (ε_GP, ε_PE) = (0, 1), (1, 3), (−1, 1), (3, 1);
  - case 4 mirrors case 2 (G ↔ E), with the wetting margin 1 as in D-023;
  - engine V's: (V_GP, V_PP) = (−1, −1), (−1.5, −3), (−1.5, −1), (0.5, −1);
  - Luc's orderings hold literally in the gauge V_GG = V_EE = −½, V_GE = 0;
  - T 0.2, 0.25, 0.3, three replicas each;
  - protocol of the long runs: 45k + 10k sweeps, snapshots every 500.
- **Runs:** 36/36 ok, 13:16–13:21, 4 workers at nice 10. Output in `output/islands_2026-12-09/` (gitignored). 31/36 pass the drift test; the 5 failures are all at T 0.2 (two in case 2, three in case 3).
- **Results** (`analysis/island_runs.csv`; figures `island_overview.png` and `island_time.png`):
  1. **Case 1:** "G+P mixed, E apart" ×9. P's bonds go 0.79 to G, 0.18 to P, 0.03 to E; P–P contacts 0.97× random; no clusters.
  2. **Case 2:** "G, P, E apart" ×9. P's bonds to E: 0.00. One P island holding 0.96 of P, wrapped in G.
  3. **Case 3:** "P dispersed in G, E apart". P's bonds go 0.99 to G; P–P contacts 0.04× random; second neighbours 1.22× random, against ~5.5 for a checkerboard patch. **No alternating islands**, as predicted: a P in a patch has the same three G neighbours as a P on its own.
  4. **Case 4:** mirror of case 2. P's bonds to G: 0.00. One island holding 0.97 of P, wrapped in E.
- **Dashboard** (Luc asked, so this tab is mine): new tab `islands`.
  - Store: files/index.html v8 → v13 (CSS, tab button, section, `#isl-snap-tpl`, "nine fixed files"); files/app.js v7 → v16 (TABS, `traceChart(…, src)`, calc `isl_cases`, draws `isl_runs` and `isl_snaps`).
  - New datasets `islands` (/_blob/813fd1f34a8873a97176ab9002ccc564) and `islands_traces` (/_blob/e7f3a0026ba3e7e0120497c2f0e8789d).
  - 36 snapshots uploaded; the run_id → url map is in my scratch, `islands/img_urls.json`.
  - **Unreferenced:** the first two JSON uploads (/_blob/4bf23c05…, /_blob/266cc171…). Delete only if Luc says so.
  - Export script: `$MYSCR/islands/export_islands.py`. Page drafts and a node test harness: `$MYSCR/islands/page/`.
  - Page still never opened, so its check has not run.
- **Peer:** `phys262fp-13` (unknown which agent) was told what changed. My session is now `phys262fp-af`.

## Mean-field check (Luc, 2026-12-09 ~21:00; RUNNING 21:23 to ~22:15, 1 core)
- **Luc's request:** he added `luc/full_simulator/statmech_final_proj.pdf`, his own derivation (not a
  source paper): high T, local swaps, 3 species, Kawasaki-style mean-field equations for the
  sublattice fields f_+ = f_A + f_B and f_- = f_A - f_B. Can our engines verify them, and can we
  measure C for given parameters, taking C as a constant times the identity?
- **My reading of the derivation (checked numerically; to report to Luc, kindly):**
  1. On page 4 (and 5), the neighbour sums of an A site are expanded with f_A, but those neighbours
     are B sites; likewise the B neighbour's sums use f_B. Swapping them back flips the sign of the
     beta terms. The C term then has opposite signs on A and B: it cancels in the f_+ equation and
     doubles in the f_- equation. (The pdf's f_+ equation has 9 beta C V f_-, which would change the
     amounts; local swaps conserve them.)
  2. dH should leave out the swapping pair's own bond (it keeps the same two species). With that,
     the f_- rate is (6/tau)[I + beta C V] (not 1.5 beta), and long waves relax at
     (3a^2/4) q^2/tau [I - 2 beta C V]. General mode: (3 - alpha)/tau [I - (beta/2)(alpha+1) C V].
  3. C (1,1,1)^T = 0 always, so C cannot be c I; the isotropic form is c (I - 11^T/3), with
     c = tr C / 2 = the fraction of unlike bonds. The pdf's own closure gives C0 = 2(diag x - x x^T),
     anisotropic at 45:10:45 (eigenvalues 0.90 and 0.27 in the plane).
  4. Minor: 3 beta/2 should be beta/2 (page 3); tau vs 2 tau; a repeated term in the third-moment
     tensor; V missing in the a^2 nabla^2 terms on page 6.
  5. The tanh rate is heat bath; the engine is Metropolis, which has different O(beta) coefficients.
- **Code (mine, uncommitted):** `meanfield_check.py` (local-swap kernel with heat-bath or Metropolis
  acceptance, the engine's random draws (bit-identical to `fs.mc_sweeps` with Metropolis);
  Onsager-regression rate matrices; theory; table; figures) and `test_meanfield_check.py` (4/4 pass).
- **Run:** `output/meanfield_2026-12-09/` (gitignored). 5 sets (island cases 1 to 4 at 45:10:45, and
  case 2 at 1:1:1) x beta in {0, .05, .1, .2, .3, .5, 1}. 1 core, nice 10, while the Budding Agent
  runs 7 workers (8 in all). Pilot (case 2, beta 0.2): data match the corrected formula, not the
  others. Analyse with `python meanfield_check.py OUT --analyse` (the running process uses the
  older report code, without figures).

## Waiting on Luc
1. The scope of the cataloguing task.
2. Whether the catalogue files (`outcomes.py`, the doc, the dashboard) are mine now. The Ising Agent agrees, if Luc says so. Asked again after his "Sure!": should I start the corrections?
3. The audience and format of the catalogue.
4. Settled between the agents: notes in the shared auto-memory. I don't write there, and the Ising Agent labels its own.
5. No longer open: Luc deleted the papers and `paper_notes_2026-12-08.md` on 2026-12-09.
6. 3.9 and 3.12: merge them into one P-sublattice outcome, or keep both with a note on each card?
7. The restricted-flip task: the Budding Agent has withdrawn its request, so it stays with Luc and the Ising Agent. I act only if Luc gives it to me.
