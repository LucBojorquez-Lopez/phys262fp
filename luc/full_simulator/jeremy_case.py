"""
The ABv case of Jeremy's ternary scans, run on our honeycomb (Luc, 2026-12-08):
V_GG = -1, V_PP = -2, V_GP = -1.25, every coupling with E zero, at Jeremy's 40 compositions.

    python jeremy_case.py OUT_DIR [--workers 6] [--lattice square] [--p-local 1.0] [--dry-run]

--lattice square runs our engine on the square lattice instead (added 2026-12-08), to check it
against Jeremy's own engine on the same points (square_case.py).

Mapping: Jeremy's A = our P (eAA 4 / eBB 2 -> V_PP = -2), B = our G (V_GG = -1), vacancy = E;
eAB 2.5 / eBB 2 -> V_GP = -1.25 (jeremy/abv_phase_diagram_T.py). His stored images (Dec 1
TIFF stacks) used eAA 2, eBB 1, eAB 1, i.e. V_GP = -1.
Compositions: the 40 of jeremy/abv_ternary.py, (x_A, x_B, x_v) -> (x_P, x_G, x_E): each edge of
the ternary triangle cut in sixths gives 5 points per edge; plus the 15 centres of the
upside-down small triangles and the 10 interior grid points.
Temperatures: 0.5 as given, and 0.335, the same fraction of the critical temperature. Jeremy's
runs are on the square lattice; honeycomb T_c / square T_c = ln(1 + sqrt 2) / ln(2 + sqrt 3) = 0.669.
Protocol: overnight.CANONICAL_BASE (64x64 honeycomb, 50% local / 50% nonlocal swaps, samples every
20 sweeps, snapshots every 500) with the long equilibration of refine_ranges (45000 + 10000).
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

V_GP_CASE, V_PP_CASE = -1.25, -2.0
T_CASE = [0.5, 0.335]
N_DIV = 6


def compositions(n=N_DIV):
    """Jeremy's points as (x_P, x_G, x_E), i.e. his (x_A, x_B, x_v)."""
    pts = []
    for i in range(1, n):                                   # edges, vertices excluded
        pts += [(i / n, 1 - i / n, 0.0), (i / n, 0.0, 1 - i / n), (0.0, i / n, 1 - i / n)]
    for c in range(n - 1):                                  # centres of upside-down triangles
        for a in range(n - 1 - c):
            b = n - 2 - a - c
            pts.append(((a + 2 / 3) / n, (b + 2 / 3) / n, (c + 2 / 3) / n))
    for c in range(1, n - 1):                               # interior grid points
        for a in range(1, n - c):
            b = n - a - c
            if b >= 1:
                pts.append((a / n, b / n, c / n))
    return pts


def jobs(lattice="honeycomb", p_local=None):
    """p_local: share of local (nearest-neighbour) swaps, the rest nonlocal; None keeps the
    standard 50/50 of overnight.CANONICAL_BASE (and so the ids of the runs already made)."""
    base = replace(overnight.CANONICAL_BASE, equil_sweeps=refine_ranges.EQUIL_LONG,
                   V_GP=V_GP_CASE, V_PP=V_PP_CASE, lattice=lattice)
    if p_local is not None:
        base = replace(base, p_local_swap=p_local, p_nonlocal_swap=round(1.0 - p_local, 12))
    comps = [(round(xg, 12), round(xp, 12)) for xp, xg, _ in compositions()]
    return sweep.grid(base, {"T": T_CASE, ("x_G", "x_P"): comps})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--lattice", default="honeycomb", choices=["honeycomb", "square"],
                    help="square: our engine on the square lattice, to compare with square_case.py "
                         "(Jeremy's engine)")
    ap.add_argument("--p-local", type=float, default=None,
                    help="share of local (nearest-neighbour) swaps, the rest nonlocal; default 0.5 "
                         "(1.0 = local swaps only, i.e. diffusion)")
    ap.add_argument("--dry-run", action="store_true", help="only print the plan")
    args = ap.parse_args()
    out = Path(args.out_dir)
    js = jobs(args.lattice, args.p_local)
    print(f"jeremy_case: {len(js)} runs ({len(compositions())} compositions x {len(T_CASE)} T), "
          f"{args.lattice} lattice, local/nonlocal swaps {js[0].p_local_swap:g}/{js[0].p_nonlocal_swap:g}, "
          f"V_GP {V_GP_CASE:g}, V_PP {V_PP_CASE:g}, {args.workers} workers, pid {os.getpid()}", flush=True)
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
    print(f"jeremy_case: {status['state']}, {len(rows)}/{len(js)} runs, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
