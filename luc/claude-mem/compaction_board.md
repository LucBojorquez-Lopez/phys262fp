# Compaction board (read this first after any context compaction)
Keep this file SHORT (under about 6 KB): the post-compaction hook only shows a 2 KB preview of
longer output. History goes in `run_log_2026-12-04.md`, decisions in `decision_board.md`.

## POST-COMPACTION MESSAGE
You are the **Ising Agent**, working with Luc on phys262fp (Stat Mech final project). Your context was just compacted.
1. **Read this whole file**; where it and your summary disagree, trust this file. Then skim `working_board.md` and the top of `decision_board.md` (all in `luc/claude-mem/`).
2. **If the run below is ACTIVE, check it first** (commands below), then re-arm the watcher.
3. **Rules:**
   - Never `git commit` or `git push`; Luc does that.
   - Never edit teammates' code (`abv_mc.py`, `latticemodel.py`, `main.py`, the TIFFs) without Luc's review.
   - Ask when unsure; verify before claiming; keep the boards and this file current.
   - **NO RUSH** (Luc). Log every design decision in `decision_board.md`, keep it reversible, and tell Luc.
   - My own work stays light: 1 thread, `nice -n 10`, run from scratch with `PYTHONDONTWRITEBYTECODE=1` and `NUMBA_CACHE_DIR=<scratch>/numba_cache`.
   - Scratch (may be wiped by a reboot): `/tmp/claude-1000/-home-bojorquezluc-Harvard-phys262fp/d0316f67-03b7-46e4-b5fc-b121a9d37c33/scratchpad`
4. **Don't kill or restart the run** unless it crashed, misbehaves, or Luc asks.

## Current state (updated 2026-12-04 15:25 EST)
- **Run: ACTIVE, day mode.** Resumed 15:21 with Luc's OK ("Okay, we may resume with 8 cores!").
  - Launcher PID **10583**, **8 workers**, deadline **18:00** (D-019; no new runs start after it).
  - Doing pass **B1**: 4332 grand canonical runs left (the rest of T = 0.45, then T = 1.4). **ETA about 17:15** (0.63 runs/s measured at 15:37).
  - Watcher: `bash <scratch>/watch_run.sh 60`, run in the background. It wakes me on launcher exit, status change, or after 60 min. Re-arm it after each wake-up.
- **Done and analysed:**
  - canonical: A0 + A1 = 7875 runs, 9 temperatures;
  - grand canonical: B0 = 5250 runs (T = 0.25, 0.8).
- **Report:** `overnight_report_2026-12-04.md` is near-final; only the B1 section is "(pending)".
- **Output:** `luc/full_simulator/output/overnight_2026-12-04/` (git-ignored). It holds `overnight.log`, `status.json`, `pid`, `canonical/`, `grand_canonical/` and `analysis/`.
- **Uncommitted, for Luc's review:** `sweep.py` + `test_sweep.py` (deadline option), `overnight.py`, `observables.py` + test, `analyze_overnight.py` + test, `luc/claude-mem/`.

## How to check the run
```
O=/home/bojorquezluc/Harvard/phys262fp/luc/full_simulator/output/overnight_2026-12-04
cat $O/status.json; tail -2 $O/overnight.log; kill -0 $(cat $O/pid) && echo alive
ps -eo ppid | grep -c "^ *$(cat $O/pid)$"                       # number of workers (8)
grep -i -E 'error|FAILED|Traceback' $O/overnight.log | head     # problems?
uptime                                                           # "up 1 min" = WSL restarted
```

## If the launcher is found dead
1. Look at the end of the log for a traceback.
2. If there is none and `uptime` is short, the WSL instance restarted. `dmesg | grep rtc_cmos` gives the boot time in UTC.
   - This happened at 03:29 (the VM stayed down until 09:39) and at 10:38:34.
   - PC sleep is **not** the cause: the VM survived about 26 min of sleep during Luc's move (14:01–15:11).
   - Suspects: a Windows restart (Windows Update), or WSL shutting down after the last session closed.
3. Note it here and in `run_log`.
4. Resume only if Luc's day-mode OK still holds (before 18:00). Otherwise wait for Luc.
5. **Resume command.** Keep the `&` on the python line alone; a backgrounded `cd && … &` chain leaves `$OUT` empty for the pid line.
   ```
   cd /home/bojorquezluc/Harvard/phys262fp/luc/full_simulator
   OUT=output/overnight_2026-12-04
   echo "##### RESUMED $(date '+%F %T') <why>" >> $OUT/overnight.log
   setsid nohup python3 overnight.py $OUT --deadline 18:00 --workers 8 >> $OUT/overnight.log 2>&1 < /dev/null &
   echo $! > $OUT/pid
   ```
   Finished runs are skipped automatically.

## After B1 finishes (status.json state "finished")
1. **Grand canonical analysis** (1 thread, about 4 min):
   ```
   cd <scratch> && OMP_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1 NUMBA_CACHE_DIR=<scratch>/numba_cache PYTHONPATH=/home/bojorquezluc/Harvard/phys262fp/luc/full_simulator nice -n 10 python3 /home/bojorquezluc/Harvard/phys262fp/luc/full_simulator/analyze_overnight.py $O --stage grand_canonical
   ```
2. **Look at** `analysis/grand_canonical_phases_T0.45.png` and `_T1.4.png`.
   - Check them against the exact binary-edge T_c = 0.3797·|ε|, with ε_GE = 1, ε_PE = −V_PP, ε_GP = 1 − V_PP + 2V_GP.
   - Alternation and hysteresis should appear only where T_c > T.
3. **Fill the "(pending B1)" section of the report**; update its Short version and timeline.
4. **Update the boards** and this file ("run finished; waiting on Luc"), then tell Luc.

## Key facts (for answering Luc without re-deriving)
- **Validation.** On binary edges at 50:50, A* equals the exact honeycomb Ising nn correlation (`analyze_overnight.honeycomb_nn_corr`).
  - It matches to ≤ 0.0086 above 1.2 T_c.
  - The A* = 0.5 crossing is at 1.326 T_c, so the 0.5 onsets are short-range-order onsets. A* = 0.7698 at T_c.
  - The box-local alternation measure crosses 0.5 at 1.02–1.14 T_c.
- **A\* blind spot:** it misses separation into mixed phases (e.g. dense G+P vs empty). That is why `seg_species` = max_X A*_X exists (D-018 item 13).
- **Drift flag** by T (canonical): 0.15 → 42%, 0.2 → 31%, 0.3 → 13%, ≥ 0.75 → ≤ 2%. Grand canonical overall: 1.4%.
- **Tests** (run from scratch; all pass): `test_observables.py` (5), `test_analyze_overnight.py` (6), `test_sweep.py` (5).
- **Throughput:** 8 workers give about 0.52 runs/s canonical and 0.56–0.58 grand canonical; 14 workers about 0.78 and 0.83–1.01.

## Progress log (since 15:17; earlier history in run_log_2026-12-04.md)
- **15:21** Resumed after the compaction: PID 10583, 8 workers, deadline 18:00.
- **15:31** Checked the interior structure at V_PP = 1 (`<scratch>/check_vpp1_structure.py`): a P-sublattice phase (P on one sublattice, G and E sharing the other) for V_GP ≤ −0.5; a G condensate + P/E-alternating coexistence for V_GP ≥ 0. Report corrected.
- **15:37** Watcher: healthy, 608/4332, 0.63 runs/s, 0 errors; ETA about 17:15. Re-armed for 60 min.
