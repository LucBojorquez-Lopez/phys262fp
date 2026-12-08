"""
Canonical runs at unequal amounts, to look for the nested "onion" (Luc, 2026-12-08): a scarce
core species entirely inside a shell species, with the pair inside an abundant third species.

    python onion_runs.py OUT_DIR [--workers 6] [--dry-run]

Why: at 1:1:1 and 2:2:1 every species fills at least 20% of the 55.4 x 96 periodic box. A round
domain has less boundary than a stripe across the short side only below about 18% of the area,
so stripes win there (2 closed onions among 7105 equilibrated runs, the rest striped).

Core P, shell E, matrix G. E sits between G and P when eps_GP >= eps_GE + eps_PE; in this gauge
eps_GP - eps_GE - eps_PE = 2 V_GP, so when V_GP >= 0.
  Compositions (x_G, x_P; E is the rest):
    (0.85, 0.05)  P 5%, E 10%, G 85%: core + shell 15%, below the 18% estimate -> onion expected
    (0.75, 0.05)  P 5%, E 20%, G 75%: core + shell 25%, above it -> the shell should be a stripe
  Couplings: V_PP = -1 (eps_GE = eps_PE = 1) and V_GP = 0.5, 0, -0.5 (eps_GP = 3, 2, 1:
    complete wetting, the Antonow equality, partial wetting; the last is the control).
  T: 0.15 and 0.25.
Protocol: overnight.CANONICAL_BASE (64x64 honeycomb, 50% local / 50% nonlocal swaps, samples every
20 sweeps, snapshots every 500) with the long equilibration of refine_ranges (45000 + 10000 sweeps).
Output: OUT_DIR/canonical/, the same layout as the sweeps. Re-running skips finished runs.
"""
import argparse
import datetime as dt
import json
import os
import time
from dataclasses import replace
from pathlib import Path

import overnight
import refine_ranges
import sweep

COMPOSITIONS = [(0.85, 0.05), (0.75, 0.05)]   # (x_G, x_P); E = 1 - x_G - x_P
V_GP_ONION = [0.5, 0.0, -0.5]
V_PP_ONION = [-1.0]
T_ONION = [0.15, 0.25]


def jobs():
    base = replace(overnight.CANONICAL_BASE, equil_sweeps=refine_ranges.EQUIL_LONG)
    return sweep.grid(base, {"T": T_ONION, "V_GP": V_GP_ONION, "V_PP": V_PP_ONION,
                             ("x_G", "x_P"): COMPOSITIONS})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--dry-run", action="store_true", help="only print the plan")
    args = ap.parse_args()
    out = Path(args.out_dir)
    js = jobs()
    print(f"onion_runs: {len(js)} runs, {args.workers} workers, pid {os.getpid()}", flush=True)
    for p in js:
        print(f"  x_G {p.x_G:g} x_P {p.x_P:g} V_GP {p.V_GP:+g} V_PP {p.V_PP:+g} T {p.T:g} "
              f"sweeps {p.equil_sweeps}+{p.measure_sweeps}", flush=True)
    if args.dry_run:
        return
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    status = dict(pid=os.getpid(), state="running", runs_total=len(js),
                  started=dt.datetime.fromtimestamp(t0).isoformat(timespec="seconds"))
    (out / "status.json").write_text(json.dumps(status, indent=1))
    rows = sweep.run_sweep(js, out / "canonical", n_workers=args.workers)
    status.update(state="finished" if len(rows) == len(js) else "incomplete", runs_done=len(rows),
                  seconds=round(time.time() - t0),
                  updated=dt.datetime.now().isoformat(timespec="seconds"))
    (out / "status.json").write_text(json.dumps(status, indent=1))
    print(f"onion_runs: {status['state']}, {len(rows)}/{len(js)} runs, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
