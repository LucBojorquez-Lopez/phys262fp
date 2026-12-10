"""
Jeremy's ABv case on the SQUARE lattice, to compare with jeremy_case.py on our honeycomb
(Luc, 2026-12-08). Same couplings (V_GG -1, V_PP -2, V_GP -1.25, couplings with E zero), same
40 compositions, same temperatures (0.5 and 0.335), same size (4096 sites), same run length.

    python square_case.py OUT_DIR [--workers 14] [--dry-run]

Engine: Jeremy's jeremy/abv_mc.py, imported and run unmodified (run_simulation): square lattice,
periodic, nonlocal swaps only. Our honeycomb runs use 50% local / 50% nonlocal swaps; the
equilibrium is the same, only the speed of reaching it differs.
His A = our P (eAA 2), B = our G (eBB 1), vacancy = our E, and eAB 1.25. Energies are in units
of eBB = |V_GG| = 1, so T needs no conversion.
Our defaults: L = 64 (4096 sites, like our 64x64 honeycomb; Jeremy uses 128); 55000 sweeps (our
45000 + 10000, the drift test on the last 10000); energy kept every 20 sweeps (our sampling);
snapshots every 5000 sweeps.
Output: OUT_DIR/runs/<run_id>.npz, holding:
    - the final state in our species codes (G 0, P 1, E 2), flat, index x * L + y;
    - the energy per site with its sweep numbers;
    - the parameters as JSON.
OUT_DIR/summary.csv lists the runs. Re-running skips finished runs.
"""
import argparse
import datetime as dt
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np

import jeremy_case            # the 40 compositions and the two temperatures

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "jeremy"))
import abv_mc as mc  # noqa: E402  (Jeremy's engine, used as is)

L_SQ = 64
N_SWEEPS = 55000
EQUIL = 45000
SAMPLE_EVERY = 20
SAVE_EVERY = 5000
E_AA, E_BB, E_AB = 2.0, 1.0, 1.25            # = -V_PP, -V_GG, -V_GP
TO_OURS = np.array([2, 1, 0], np.int8)       # Jeremy's VAC 0, A 1, B 2 -> our E 2, P 1, G 0


def jobs():
    out = []
    for T in jeremy_case.T_CASE:
        for xp, xg, _ in jeremy_case.compositions():
            p = mc.Params(L=L_SQ, eAA=E_AA, eBB=E_BB, eAB=E_AB, frac_A=round(xp, 12),
                          frac_B=round(xg, 12), T=T, n_sweeps=N_SWEEPS, save_interval=SAVE_EVERY,
                          check_interval=1000, verbose=False)
            key = json.dumps({k: v for k, v in asdict(p).items() if k not in ("seed", "verbose")},
                             sort_keys=True)
            seed = int.from_bytes(hashlib.sha256(key.encode()).digest()[:4], "little") & 0x7FFFFFFF
            out.append(replace(p, seed=seed))
    return out


def run_id(p):
    return hashlib.sha256(json.dumps(asdict(p), sort_keys=True).encode()).hexdigest()[:12]


def run_one(task):
    p, path = task
    res = mc.run_simulation(p)
    sweeps = np.arange(0, p.n_sweeps + 1, SAMPLE_EVERY)
    final = TO_OURS[mc.physical_config(res["t"], res["s"]).ravel()]
    snaps = TO_OURS[res["snapshots"].reshape(len(res["snapshots"]), -1)]
    params = dict(asdict(p), engine="jeremy/abv_mc.py run_simulation (unmodified): square lattice, "
                                    "nonlocal swaps only",
                  lattice="square", V_GG=-p.eBB, V_PP=-p.eAA, V_GP=-p.eAB, x_P=p.frac_A,
                  x_G=p.frac_B, equil_sweeps=EQUIL, sample_every=SAMPLE_EVERY)
    tmp = path.with_name(path.stem + ".tmp.npz")
    np.savez_compressed(tmp, final_state=final, energy=res["energies"][sweeps], sample_sweeps=sweeps,
                        snapshots=snaps, snapshot_sweeps=res["snapshot_sweeps"],
                        acceptance_mean=float(np.mean(res["acceptance"])), elapsed=res["elapsed"],
                        params_json=json.dumps(params))
    os.replace(tmp, path)                     # a killed run never leaves a complete-looking file
    return path.name, res["elapsed"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--dry-run", action="store_true", help="only print the plan")
    args = ap.parse_args()
    out = Path(args.out_dir)
    js = jobs()
    ids = [run_id(p) for p in js]
    if len(set(ids)) != len(ids):
        raise ValueError("two runs share a run id")
    print(f"square_case: {len(js)} runs ({len(jeremy_case.compositions())} compositions x "
          f"{len(jeremy_case.T_CASE)} T), L {L_SQ}, {N_SWEEPS} sweeps, eAA {E_AA:g} eBB {E_BB:g} "
          f"eAB {E_AB:g}, {args.workers} workers, pid {os.getpid()}", flush=True)
    if args.dry_run:
        return
    mc.test_delta_U(replace(js[0], L=32))     # Jeremy's own check of his energy differences
    runs = out / "runs"
    runs.mkdir(parents=True, exist_ok=True)
    todo = [(p, runs / f"{rid}.npz") for p, rid in zip(js, ids) if not (runs / f"{rid}.npz").exists()]
    t0 = time.time()
    status = dict(pid=os.getpid(), state="running", runs_total=len(js), runs_to_do=len(todo),
                  started=dt.datetime.fromtimestamp(t0).isoformat(timespec="seconds"))
    (out / "status.json").write_text(json.dumps(status, indent=1))
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futures = [ex.submit(run_one, task) for task in todo]
        for k, f in enumerate(as_completed(futures), 1):
            name, elapsed = f.result()
            print(f"  [{k:3d}/{len(todo)}] {name} {elapsed:.0f} s ({time.time() - t0:.0f} s since start)",
                  flush=True)
    rows = ["run_id,T,x_P,x_G,x_E,seed"]
    for p, rid in zip(js, ids):
        rows.append(f"{rid},{p.T},{p.frac_A},{p.frac_B},{1 - p.frac_A - p.frac_B:.12g},{p.seed}")
    (out / "summary.csv").write_text("\n".join(rows) + "\n")
    done = sum((runs / f"{rid}.npz").exists() for rid in ids)
    status.update(state="finished" if done == len(js) else "incomplete", runs_done=done,
                  seconds=round(time.time() - t0), updated=dt.datetime.now().isoformat(timespec="seconds"))
    (out / "status.json").write_text(json.dumps(status, indent=1))
    print(f"square_case: {status['state']}, {done}/{len(js)} runs, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
