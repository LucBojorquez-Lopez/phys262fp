"""
Parallel parameter sweeps for full_simulator: many independent runs on a pool of processes.

    import full_simulator as fs
    import sweep

    base = fs.Params(ensemble="canonical", p_flip=0.0, p_local_swap=0.5, p_nonlocal_swap=0.5,
                     V_GP=-0.5, V_PP=-1.0, equil_sweeps=2000, measure_sweeps=8000)
    jobs = sweep.grid(base, {"T": [0.2, 0.3, 0.4], ("x_G", "x_P"): sweep.ternary_grid(1 / 6)})
    rows = sweep.run_sweep(jobs, "output/demix_scan", replicas=2)
    table = sweep.load_summary("output/demix_scan")       # dict of columns

Output folder:
    runs/<run_id>.npz    full result of one run (read it with sweep.load_run or fs.load)
    runs/<run_id>.json   that run's summary row (status, parameters, averages, timing)
    summary.csv          one row per run, in job order

Seeds: every run gets its own seed, derived from its parameters, the base seed in the job's
Params and its replica number. Results therefore do not depend on job order or worker
count, and replicas of the same point are independent.

Resuming: running the same sweep again skips every run that already finished successfully,
so an interrupted sweep can simply be restarted. Failed runs are retried.

Kinetics: use replicas > 1 and average the saved time series (energy, fractions,
snapshots) over the replicas of each parameter point.
"""
import csv
import hashlib
import itertools
import json
import os
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, fields, replace
from pathlib import Path

import numpy as np

import full_simulator as fs

# Luc (2026-12-04): use 14 of the 16 hardware threads, leaving 2 free for the system.
# (Measured: throughput is flat from 13 to 16 workers, about 9x one worker.)
DEFAULT_WORKERS = max(1, (os.cpu_count() or 2) - 2)

PARAM_NAMES = [f.name for f in fields(fs.Params)]
RESULT_COLUMNS = (["mean_energy", "mean_energy_err", "heat_capacity"]
                  + [f"{stat}_x_{s}" for s in "GPE" for stat in ("mean", "err", "fluct")]
                  + [f"acc_{m}" for m in fs.MOVE_NAMES] + ["elapsed_s", "wall_s"])
CSV_COLUMNS = ["run_id", "point", "replica", "status"] + PARAM_NAMES + RESULT_COLUMNS


# =============================================================================
# Building job lists
# =============================================================================

def _plain(v):
    """numpy scalars -> Python scalars, so parameters stay JSON-friendly."""
    return v.item() if hasattr(v, "item") else v


def grid(base, axes):
    """Every combination of the given parameter values, as a list of Params.

    axes maps a Params field to a list of values, e.g. {"T": [0.2, 0.3]}, or a tuple of
    fields to a list of tuples for parameters that vary together, e.g.
    {("x_G", "x_P"): ternary_grid(1/6)}. Combinations that fail fs.validate (such as
    x_G + x_P > 1) are dropped, with a printed count."""
    keys = list(axes)
    jobs, dropped = [], []
    for combo in itertools.product(*(axes[k] for k in keys)):
        changes = {}
        for k, v in zip(keys, combo):
            if isinstance(k, tuple):
                changes.update({name: _plain(x) for name, x in zip(k, v)})
            else:
                changes[k] = _plain(v)
        p = replace(base, **changes)
        try:
            fs.validate(p)
        except ValueError as err:
            dropped.append((changes, str(err)))
            continue
        jobs.append(p)
    if dropped:
        print(f"grid: dropped {len(dropped)} invalid combinations "
              f"(first: {dropped[0][0]} -> {dropped[0][1]})")
    if not jobs:
        raise ValueError("grid: no valid parameter combinations")
    return jobs


def ternary_grid(step, corners=False, edges=True):
    """(x_G, x_P) pairs for which x_G, x_P and x_E = 1 - x_G - x_P are all multiples of
    `step` (step = 1/n). corners=False leaves out the three pure states; edges=False also
    leaves out compositions where one species is absent."""
    n = int(round(1 / step))
    if abs(n * step - 1) > 1e-9:
        raise ValueError("step must be 1/n for an integer n")
    out = []
    for i in range(n + 1):
        for j in range(n + 1 - i):
            missing = (i == 0) + (j == 0) + (n - i - j == 0)
            if (missing == 2 and not corners) or (missing == 1 and not edges):
                continue
            out.append((i / n, j / n))
    return out


def _identity(p):
    """The parameters that identify a run. `lattice` (added 2026-12-08) is left out while it
    is "honeycomb", so every honeycomb run keeps the id and seed it had before the field existed."""
    d = asdict(p)
    if d.get("lattice") == "honeycomb":
        d.pop("lattice")
    return d


def derive_seed(p, replica):
    """Seed for one run: a hash of its parameters (without the seed), the base seed in
    p.seed, and the replica number. Fits numba's 32-bit seed."""
    d = _identity(p)
    base_seed = d.pop("seed")
    key = json.dumps([d, base_seed, replica], sort_keys=True).encode()
    return int.from_bytes(hashlib.sha256(key).digest()[:4], "little")


def run_id(p):
    """Short identifier from all parameters, the seed included."""
    return hashlib.sha256(json.dumps(_identity(p), sort_keys=True).encode()).hexdigest()[:12]


# =============================================================================
# Running
# =============================================================================

def _summary_fields(res):
    out = {"mean_energy": res["mean_energy"], "mean_energy_err": res["mean_energy_err"],
           "heat_capacity": res["heat_capacity"], "elapsed_s": res["elapsed_s"]}
    for a, s in enumerate("GPE"):
        out[f"mean_x_{s}"] = res["mean_fractions"][a]
        out[f"err_x_{s}"] = res["mean_fractions_err"][a]
        out[f"fluct_x_{s}"] = res["composition_fluct"][a]
    for m in fs.MOVE_NAMES:
        out[f"acc_{m}"] = res["acceptance"][m]["accepted_of_non_null"]
    return out


def _run_one(p, npz_path, json_path, row):
    """Worker: run one simulation, save it, return (and save) its summary row.
    Errors are caught and reported in the row, so one bad run cannot stop a sweep."""
    t0 = time.time()
    try:
        res = fs.run(p, verbose=False)
        fs.save(res, npz_path)
        row = {**row, "status": "ok", **_summary_fields(res)}
    except Exception as err:                       # noqa: BLE001 - reported, not hidden
        row = {**row, "status": f"error: {type(err).__name__}: {err}",
               "traceback": traceback.format_exc()}
    row["wall_s"] = time.time() - t0
    Path(json_path).write_text(json.dumps(row))
    return row


def _warm_up():
    """Compile the numba kernels once in the parent, so forked workers inherit them."""
    fs.run(fs.Params(n_rows=4, n_cols=2, equil_sweeps=0, measure_sweeps=10, sample_every=10,
                     snapshot_every=10, check_every=10, box=2), verbose=False)


def run_sweep(jobs, out_dir, replicas=1, n_workers=None, overwrite=False, verbose=True,
              deadline=None):
    """Run every job (a list of Params) `replicas` times on a process pool.
    Returns the summary rows (dicts) in job order and writes out_dir/summary.csv.

    deadline: optional Unix time. Once it passes, runs that have not started are cancelled
    (runs already in progress finish), and the summary covers the completed runs only.
    Calling again later with the same jobs picks up the rest."""
    out_dir = Path(out_dir)
    runs_dir = out_dir / "runs"
    runs_dir.mkdir(parents=True, exist_ok=True)
    n_workers = n_workers or DEFAULT_WORKERS

    tasks = []                                       # (run_id, point, replica, params)
    for i, p in enumerate(jobs):
        fs.validate(p)
        for r in range(replicas):
            pr = replace(p, seed=derive_seed(p, r))
            tasks.append((run_id(pr), i, r, pr))
    ids = [t[0] for t in tasks]
    if len(set(ids)) != len(ids):
        raise ValueError("the job list contains the same parameter point more than once")

    rows, todo = {}, []
    for rid, i, r, pr in tasks:
        jpath, npath = runs_dir / f"{rid}.json", runs_dir / f"{rid}.npz"
        if not overwrite and jpath.exists() and npath.exists():
            row = json.loads(jpath.read_text())
            if row.get("status") == "ok":
                rows[rid] = row
                continue
        todo.append((rid, i, r, pr))
    if verbose:
        plan = (f"{len(todo)} to run on {min(n_workers, len(todo))} workers" if todo
                else "nothing left to run")
        print(f"sweep: {len(tasks)} runs ({len(jobs)} parameter points x {replicas} "
              f"replica{'s' if replicas != 1 else ''}); {len(rows)} already done, {plan} "
              f"-> {out_dir}")

    if todo and deadline is not None and time.time() >= deadline:
        if verbose:
            print(f"sweep: deadline already passed; {len(todo)} runs not started")
        todo = []
    if todo:
        _warm_up()
        t0 = time.time()
        with ProcessPoolExecutor(max_workers=min(n_workers, len(todo))) as pool:
            futures = [pool.submit(_run_one, pr, str(runs_dir / f"{rid}.npz"),
                                   str(runs_dir / f"{rid}.json"),
                                   {"run_id": rid, "point": i, "replica": r, **asdict(pr)})
                       for rid, i, r, pr in todo]
            n_done, stopped = 0, False
            for fut in as_completed(futures):
                if fut.cancelled():
                    continue
                row = fut.result()
                rows[row["run_id"]] = row
                n_done += 1
                if deadline is not None and not stopped and time.time() >= deadline:
                    stopped = True
                    n_cancel = sum(f.cancel() for f in futures)
                    print(f"sweep: deadline reached; {n_cancel} runs not started were cancelled",
                          flush=True)
                if verbose:
                    el = time.time() - t0
                    eta = el / n_done * (len(todo) - n_done)
                    msg = (f"<E/N> = {row['mean_energy']:+.4f}" if row["status"] == "ok"
                           else row["status"])
                    print(f"  [{n_done:4d}/{len(todo)}  {el:6.0f} s, ~{eta:5.0f} s left]  "
                          f"point {row['point']:3d} replica {row['replica']}: {msg}", flush=True)

    ordered = [rows[rid] for rid, *_ in tasks if rid in rows]
    if len(ordered) < len(tasks):
        print(f"sweep: {len(tasks) - len(ordered)} of {len(tasks)} runs not done "
              f"(deadline); run the same sweep again to continue")
    with open(out_dir / "summary.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=CSV_COLUMNS, extrasaction="ignore", restval="")
        writer.writeheader()
        writer.writerows(ordered)
    failed = [r for r in ordered if r["status"] != "ok"]
    if failed:
        print(f"sweep: {len(failed)} of {len(ordered)} runs FAILED, e.g. run {failed[0]['run_id']}: "
              f"{failed[0]['status']} (traceback in runs/<run_id>.json)")
    elif verbose:
        print(f"sweep: all {len(ordered)} runs ok; summary in {out_dir / 'summary.csv'}")
    return ordered


# =============================================================================
# Reading results back
# =============================================================================

STRING_COLUMNS = {"run_id", "status", "ensemble", "lattice"}
INT_COLUMNS = {"point", "replica"} | {f.name for f in fields(fs.Params) if f.type is int}


def load_summary(out_dir):
    """summary.csv as a dict of numpy columns: text columns as strings, integer
    parameters as ints, everything else as floats (empty cells, e.g. the acceptance of
    an unused move, as nan)."""
    with open(Path(out_dir) / "summary.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    cols = {}
    for key in CSV_COLUMNS:
        if key == "lattice" and rows and key not in rows[0]:   # written before 2026-12-08
            cols[key] = np.array(["honeycomb"] * len(rows))
            continue
        vals = [r[key] for r in rows]
        if key in STRING_COLUMNS:
            cols[key] = np.array(vals)
        elif key in INT_COLUMNS:
            cols[key] = np.array([int(v) for v in vals])
        else:
            cols[key] = np.array([float(v) if v != "" else np.nan for v in vals])
    return cols


def load_run(out_dir, rid):
    """Full result of one run, as returned by fs.run."""
    return fs.load(Path(out_dir) / "runs" / f"{rid}.npz")


if __name__ == "__main__":
    # Small demonstration: a canonical composition scan at two temperatures.
    import sys
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else \
        Path(__file__).resolve().parent / "output" / "sweep_demo"
    base = fs.Params(ensemble="canonical", p_flip=0.0, p_local_swap=0.5, p_nonlocal_swap=0.5,
                     V_GP=-0.5, V_PP=-1.0, n_rows=32, n_cols=32, equil_sweeps=1000,
                     measure_sweeps=3000)
    run_sweep(grid(base, {"T": [0.25, 0.5], ("x_G", "x_P"): ternary_grid(1 / 6)}), out)
