"""
Overnight phase-boundary sweep (protocol: luc/claude-mem/overnight_protocol.md).

    python overnight.py OUT_DIR --deadline 08:20 [--workers 14] [--dry-run] [--test]

Four passes, coarse first, so that a night cut short still leaves complete coarse maps:
    A0  canonical,        coarse temperatures
    B0  grand canonical,  coarse temperatures (3 starts per point)
    A1  canonical,        remaining temperatures
    B1  grand canonical,  remaining temperatures
Each pass is a resumable sweep (sweep.run_sweep): re-running the same command after a crash
continues where it stopped. After the deadline no new runs start. Snapshots are saved every
500 sweeps so that order parameters can be computed from them afterwards.
Progress: stdout (redirect it to a log) and OUT_DIR/status.json.
"""
import argparse
import datetime as dt
import json
import os
import time
from dataclasses import replace
from pathlib import Path

import full_simulator as fs
import sweep

V_GP = [-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0]
V_PP = [-1.0, -0.5, 0.0, 0.5, 1.0]
T_CANONICAL = {0: [0.15, 0.3, 0.55, 1.0, 1.9], 1: [0.2, 0.4, 0.75, 1.4]}
T_GC = {0: [0.25, 0.8], 1: [0.45, 1.4]}
H_VALUES = [-1.5, -0.375, 0.75, 1.875, 3.0]
STARTS = [(0.02, 0.02), (0.90, 0.05), (0.05, 0.90)]       # dilute, G-rich, P-rich (GC only)

CANONICAL_BASE = fs.Params(n_rows=64, n_cols=64, ensemble="canonical", p_flip=0.0,
                           p_local_swap=0.5, p_nonlocal_swap=0.5, equil_sweeps=15000,
                           measure_sweeps=10000, sample_every=20, snapshot_every=500,
                           check_every=1000, box=8)
GC_BASE = fs.Params(n_rows=64, n_cols=64, ensemble="grand_canonical", p_flip=0.4,
                    p_local_swap=0.3, p_nonlocal_swap=0.3, equil_sweeps=10000,
                    measure_sweeps=10000, sample_every=20, snapshot_every=500,
                    check_every=1000, box=8)


def build_passes(test=False):
    """[(name, out_subdir, jobs)] in run order. A1/B1 include A0/B0 so that their summary
    covers the whole stage (finished runs are skipped)."""
    can, gc, vgp, vpp, h = CANONICAL_BASE, GC_BASE, V_GP, V_PP, H_VALUES
    t_can, t_gc, comps = T_CANONICAL, T_GC, sweep.ternary_grid(1 / 6)
    if test:   # tiny rehearsal of the same code path
        small = dict(n_rows=16, n_cols=16, equil_sweeps=200, measure_sweeps=200,
                     snapshot_every=100, check_every=100, box=4)
        can, gc = replace(can, **small), replace(gc, **small)
        vgp, vpp, h = [-1.0, 0.5], [-1.0], [0.75, 1.875]
        t_can, t_gc, comps = {0: [0.3], 1: [1.0]}, {0: [0.25], 1: [0.8]}, comps[:3]

    def canonical(level):
        return sweep.grid(can, {"T": t_can[level], "V_GP": vgp, "V_PP": vpp,
                                ("x_G", "x_P"): comps})

    def grand_canonical(level):
        return sweep.grid(gc, {"T": t_gc[level], "V_GP": vgp, "V_PP": vpp, "h_G": h, "h_P": h,
                               ("x_G", "x_P"): STARTS})

    a0, b0 = canonical(0), grand_canonical(0)
    return [("A0", "canonical", a0), ("B0", "grand_canonical", b0),
            ("A1", "canonical", a0 + canonical(1)), ("B1", "grand_canonical", b0 + grand_canonical(1))]


def parse_clock(hhmm):
    """'08:20' -> Unix time of the next 08:20 (today if still ahead, else tomorrow)."""
    h, m = map(int, hhmm.split(":"))
    now = dt.datetime.now()
    t = now.replace(hour=h, minute=m, second=0, microsecond=0)
    if t <= now:
        t += dt.timedelta(days=1)
    return t.timestamp()


def write_status(out, **info):
    info["updated"] = dt.datetime.now().isoformat(timespec="seconds")
    (out / "status.json").write_text(json.dumps(info, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--deadline", default="08:20", help="HH:MM; no new runs start after it")
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--dry-run", action="store_true", help="only print the plan")
    ap.add_argument("--test", action="store_true", help="tiny rehearsal of the same pipeline")
    args = ap.parse_args()

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    deadline = parse_clock(args.deadline)
    passes = build_passes(args.test)
    rate = 7.0e7          # attempted moves per second with 14 workers (measured 7.7e7; margin)
    print(f"overnight: deadline {dt.datetime.fromtimestamp(deadline):%Y-%m-%d %H:%M}, "
          f"{args.workers} workers, pid {os.getpid()}", flush=True)
    seen = set()
    for name, sub, jobs in passes:
        new = [p for p in jobs if sweep.run_id(p) not in seen]
        seen |= {sweep.run_id(p) for p in jobs}
        cost = sum((p.equil_sweeps + p.measure_sweeps) * p.n_rows * p.n_cols for p in new)
        print(f"  pass {name}: {len(new):5d} new runs -> {sub}/   (~{cost / rate / 3600:.2f} h)",
              flush=True)
    if args.dry_run:
        return

    done = []
    for name, sub, jobs in passes:
        write_status(out, pid=os.getpid(), state="running", current_pass=name,
                     passes_done=done, deadline=dt.datetime.fromtimestamp(deadline).isoformat())
        t0 = time.time()
        print(f"\n=== pass {name} started {dt.datetime.now():%H:%M:%S}", flush=True)
        rows = sweep.run_sweep(jobs, out / sub, n_workers=args.workers, deadline=deadline)
        print(f"=== pass {name} ended {dt.datetime.now():%H:%M:%S} after {time.time() - t0:.0f} s; "
              f"{len(rows)}/{len(jobs)} runs in the summary", flush=True)
        done.append({"pass": name, "runs_done": len(rows), "runs_total": len(jobs),
                     "seconds": round(time.time() - t0)})
        if time.time() >= deadline:
            break
    state = "finished" if all(d["runs_done"] == d["runs_total"] for d in done) and \
        len(done) == len(passes) else "stopped at deadline"
    write_status(out, pid=os.getpid(), state=state, current_pass=None, passes_done=done,
                 deadline=dt.datetime.fromtimestamp(deadline).isoformat())
    print(f"\novernight: {state} at {dt.datetime.now():%H:%M:%S}", flush=True)


if __name__ == "__main__":
    main()
