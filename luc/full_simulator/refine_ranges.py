"""
Canonical runs on a finer grid, to narrow the limits of each outcome (Luc, 2026-12-08).

    python refine_ranges.py OUT_DIR [--workers 14] [--deadline HH:MM] [--dry-run]

Compositions: 1:1:1 and 2:2:1 with each species in turn as the minority (1:1 is solved
exactly, so it is left out). Same protocol as the overnight canonical passes
(overnight.CANONICAL_BASE: 64x64 honeycomb, 50% local / 50% nonlocal swaps, 15000 + 10000
sweeps, samples every 20 sweeps, snapshots every 500).

Phase "dense" -> OUT_DIR/canonical/
    V_GP from -2 to 1 and V_PP from -1 to 1 in steps of 0.25 (13 x 9 = 117 cells, the old 35
    included), at the 9 old temperatures plus 8 between them (17 in all). Points already run
    on Dec 4 (1:1:1) and Dec 7 (2:2:1) are skipped; the same parameters would give the same
    seed and the same run.
Phase "long" -> OUT_DIR/canonical_long/
    The three lowest temperatures (0.15, 0.175, 0.2) at every cell and composition, with
    3x the equilibration (45000 + 10000 sweeps), to recover runs whose energy still drifts.

Runs go to the same layout as the overnight output, so analyze_overnight.collect reads them.
Resumable: re-running the same command skips finished runs.
"""
import argparse
import datetime as dt
import json
import os
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

import extra_compositions
import overnight
import sweep

COMPOSITIONS = [(1 / 3, 1 / 3)] + list(extra_compositions.COMPOSITIONS_221)  # 1:1:1, 2:2:1 (E, P, G)
V_GP_FINE = [float(v) for v in np.round(np.arange(-2.0, 1.0 + 1e-9, 0.25), 2)]
V_PP_FINE = [float(v) for v in np.round(np.arange(-1.0, 1.0 + 1e-9, 0.25), 2)]
T_OLD = sorted(overnight.T_CANONICAL[0] + overnight.T_CANONICAL[1])
T_NEW = [0.175, 0.25, 0.35, 0.475, 0.65, 0.875, 1.2, 1.65]     # one between each pair of old T
T_FINE = sorted(T_OLD + T_NEW)
T_LONG = [0.15, 0.175, 0.2]
EQUIL_LONG = 45000


def _key(v):
    return round(float(v), 6)


def dense_jobs():
    old = {(_key(a), _key(b), _key(t)) for a in overnight.V_GP for b in overnight.V_PP for t in T_OLD}
    jobs = sweep.grid(overnight.CANONICAL_BASE, {"T": T_FINE, "V_GP": V_GP_FINE, "V_PP": V_PP_FINE,
                                                 ("x_G", "x_P"): COMPOSITIONS})
    return [p for p in jobs if (_key(p.V_GP), _key(p.V_PP), _key(p.T)) not in old]


def long_jobs():
    base = replace(overnight.CANONICAL_BASE, equil_sweeps=EQUIL_LONG)
    return sweep.grid(base, {"T": T_LONG, "V_GP": V_GP_FINE, "V_PP": V_PP_FINE,
                             ("x_G", "x_P"): COMPOSITIONS})


def write_status(out, **info):
    info["updated"] = dt.datetime.now().isoformat(timespec="seconds")
    (out / "status.json").write_text(json.dumps(info, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--deadline", default=None, help="HH:MM; no new runs start after it")
    ap.add_argument("--dry-run", action="store_true", help="only print the plan")
    args = ap.parse_args()
    out = Path(args.out_dir)
    phases = [("dense", "canonical", dense_jobs()), ("long", "canonical_long", long_jobs())]
    total = sum(len(j) for _, _, j in phases)
    print(f"refine_ranges: {', '.join(f'{n} {len(j)}' for n, _, j in phases)} runs "
          f"({total} in all), {args.workers} workers, pid {os.getpid()}", flush=True)
    if args.dry_run:
        return
    deadline = overnight.parse_clock(args.deadline) if args.deadline else None
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    done = {}
    for name, sub, jobs in phases:
        write_status(out, pid=os.getpid(), state=f"running {name}", runs_total=total,
                     done_before_this_phase=done,
                     started=dt.datetime.fromtimestamp(t0).isoformat(timespec="seconds"))
        print(f"refine_ranges: phase {name}, {len(jobs)} runs -> {out / sub}", flush=True)
        rows = sweep.run_sweep(jobs, out / sub, n_workers=args.workers, deadline=deadline)
        done[name] = len(rows)
        print(f"refine_ranges: phase {name}: {len(rows)}/{len(jobs)} runs, "
              f"{time.time() - t0:.0f} s since start", flush=True)
        if len(rows) < len(jobs):
            break
    finished = all(done.get(n) == len(j) for n, _, j in phases)
    write_status(out, pid=os.getpid(), state="finished" if finished else "stopped at deadline",
                 runs_done=done, runs_total=total, seconds=round(time.time() - t0))
    print(f"refine_ranges: {'finished' if finished else 'stopped at deadline'}, {done}, "
          f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
