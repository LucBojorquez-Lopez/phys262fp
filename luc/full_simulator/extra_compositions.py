"""
Canonical runs at extra compositions, on the overnight grid of couplings and temperatures.

    python extra_compositions.py OUT_DIR [--workers 14] [--deadline HH:MM] [--dry-run]

Default compositions: 2:2:1, with each species in turn as the minority,
(x_G, x_P) = (0.4, 0.4), (0.4, 0.2), (0.2, 0.4). Same protocol as the overnight canonical
passes (overnight.CANONICAL_BASE): 64x64, 15000 + 10000 sweeps, snapshots every 500 sweeps,
all 35 (V_GP, V_PP) couplings and all 9 temperatures. Runs go to OUT_DIR/canonical/, in
the same layout as the overnight output, so analyze_overnight.collect reads them unchanged.
Resumable: re-running the same command skips finished runs.
"""
import argparse
import datetime as dt
import json
import os
import time
from pathlib import Path

import overnight
import sweep

COMPOSITIONS_221 = [(0.4, 0.4), (0.4, 0.2), (0.2, 0.4)]      # minority E, P, G


def jobs(compositions=COMPOSITIONS_221):
    temps = sorted(overnight.T_CANONICAL[0] + overnight.T_CANONICAL[1])
    return sweep.grid(overnight.CANONICAL_BASE, {"T": temps, "V_GP": overnight.V_GP,
                                                 "V_PP": overnight.V_PP,
                                                 ("x_G", "x_P"): compositions})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--deadline", default=None, help="HH:MM; no new runs start after it")
    ap.add_argument("--dry-run", action="store_true", help="only print the plan")
    args = ap.parse_args()
    out = Path(args.out_dir)
    todo = jobs()
    deadline = overnight.parse_clock(args.deadline) if args.deadline else None
    print(f"extra_compositions: {len(todo)} canonical runs, {args.workers} workers, "
          f"pid {os.getpid()}", flush=True)
    if args.dry_run:
        return
    out.mkdir(parents=True, exist_ok=True)
    (out / "status.json").write_text(json.dumps(
        {"pid": os.getpid(), "state": "running", "runs_total": len(todo),
         "started": dt.datetime.now().isoformat(timespec="seconds")}, indent=1))
    t0 = time.time()
    rows = sweep.run_sweep(todo, out / "canonical", n_workers=args.workers, deadline=deadline)
    state = "finished" if len(rows) == len(todo) else "stopped at deadline"
    (out / "status.json").write_text(json.dumps(
        {"pid": os.getpid(), "state": state, "runs_done": len(rows), "runs_total": len(todo),
         "seconds": round(time.time() - t0),
         "updated": dt.datetime.now().isoformat(timespec="seconds")}, indent=1))
    print(f"extra_compositions: {state}, {len(rows)}/{len(todo)} runs, "
          f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
