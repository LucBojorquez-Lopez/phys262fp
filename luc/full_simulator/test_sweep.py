"""
Tests for sweep.py.

    python test_sweep.py        # or: pytest -q test_sweep.py
"""
import sys
import tempfile
import time
from dataclasses import fields, replace
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import full_simulator as fs  # noqa: E402
import sweep  # noqa: E402

SMALL = fs.Params(n_rows=16, n_cols=16, ensemble="canonical", p_flip=0.0, p_local_swap=0.5,
                  p_nonlocal_swap=0.5, V_GP=-0.5, equil_sweeps=100, measure_sweeps=300,
                  sample_every=10, snapshot_every=100, check_every=100, box=4)


def test_grid_and_ternary():
    assert len(sweep.ternary_grid(1 / 6)) == 25                      # 28 minus 3 corners
    assert len(sweep.ternary_grid(1 / 6, corners=True)) == 28
    assert len(sweep.ternary_grid(1 / 6, edges=False)) == 10         # all three species present
    pts = sweep.ternary_grid(1 / 4, corners=True)
    assert all(a >= 0 and b >= 0 and a + b <= 1 + 1e-12 for a, b in pts)
    jobs = sweep.grid(SMALL, {"T": [0.5, 1.0], ("x_G", "x_P"): [(0.2, 0.2), (0.7, 0.5)]})
    assert len(jobs) == 2 and {j.T for j in jobs} == {0.5, 1.0}      # x_G + x_P > 1 dropped
    assert all(isinstance(j.T, float) for j in
               sweep.grid(SMALL, {"T": np.array([0.5, 1.0])}))       # numpy -> plain floats
    print("grid helpers: products, joint axes, ternary grids and invalid-combination dropping")


def test_seeds_and_ids():
    p = replace(SMALL, T=0.5)
    s0 = sweep.derive_seed(p, 0)
    assert s0 == sweep.derive_seed(replace(SMALL, T=0.5), 0)          # deterministic
    assert s0 != sweep.derive_seed(p, 1)                               # replicas differ
    assert s0 != sweep.derive_seed(replace(p, seed=1), 0)             # base seed matters
    assert s0 != sweep.derive_seed(replace(p, T=0.6), 0)              # parameters matter
    assert 0 <= s0 < 2 ** 32
    assert sweep.run_id(p) == sweep.run_id(replace(SMALL, T=0.5))
    assert sweep.run_id(p) != sweep.run_id(replace(p, T=0.6))
    print("seeds and run ids: deterministic, and distinct across replicas, base seeds and parameters")


def test_ids_unchanged_by_lattice_field():
    """Params.lattice (added 2026-12-08) must not change the id or seed of a honeycomb run:
    compare with the formulas as they were before the field existed."""
    import hashlib
    import json
    from dataclasses import asdict
    p = replace(SMALL, T=0.5)
    old = {k: v for k, v in asdict(p).items() if k != "lattice"}
    old_id = hashlib.sha256(json.dumps(old, sort_keys=True).encode()).hexdigest()[:12]
    base = old.pop("seed")
    old_seed = int.from_bytes(hashlib.sha256(json.dumps([old, base, 0], sort_keys=True).encode())
                              .digest()[:4], "little")
    assert sweep.run_id(p) == old_id and sweep.derive_seed(p, 0) == old_seed
    sq = replace(p, lattice="square")
    assert sweep.run_id(sq) != old_id and sweep.derive_seed(sq, 0) != old_seed
    print("lattice field: honeycomb run ids and seeds unchanged; square runs get their own")


def test_old_summary_without_lattice_column():
    """A summary.csv written before the lattice field existed still loads, as honeycomb."""
    import csv
    jobs = sweep.grid(SMALL, {"T": [0.5]})
    with tempfile.TemporaryDirectory() as tmp:
        sweep.run_sweep(jobs, tmp, n_workers=1, verbose=False)
        path = Path(tmp) / "summary.csv"
        with open(path, newline="") as f:
            rows = list(csv.DictReader(f))
        old_cols = [c for c in sweep.CSV_COLUMNS if c != "lattice"]
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=old_cols, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        table = sweep.load_summary(tmp)
        assert list(table["lattice"]) == ["honeycomb"] and table["T"][0] == 0.5
    print("old summaries (no lattice column) load, as honeycomb")


def test_parallel_matches_serial_and_resumes():
    jobs = sweep.grid(SMALL, {"T": [0.3, 0.6], ("x_G", "x_P"): [(0.3, 0.1), (0.2, 0.2)]})
    with tempfile.TemporaryDirectory() as tmp:
        rows = sweep.run_sweep(jobs, tmp, replicas=2, n_workers=3, verbose=False)
        assert len(rows) == 8 and all(r["status"] == "ok" for r in rows)
        assert [(r["point"], r["replica"]) for r in rows] == [(i, k) for i in range(4) for k in range(2)]
        for r in rows:                         # each parallel run equals a serial run
            p = fs.Params(**{f.name: r[f.name] for f in fields(fs.Params)})
            serial = fs.run(p, verbose=False)
            saved = sweep.load_run(tmp, r["run_id"])
            assert np.array_equal(saved["energy"], serial["energy"])
            assert np.array_equal(saved["final_state"], serial["final_state"])
        assert rows[0]["seed"] != rows[1]["seed"]
        assert not np.array_equal(sweep.load_run(tmp, rows[0]["run_id"])["energy"],
                                  sweep.load_run(tmp, rows[1]["run_id"])["energy"])

        runs = Path(tmp) / "runs"
        mtimes = {f.name: f.stat().st_mtime_ns for f in runs.iterdir()}
        t0 = time.time()
        rows2 = sweep.run_sweep(jobs, tmp, replicas=2, n_workers=3, verbose=False)
        assert [r["run_id"] for r in rows2] == [r["run_id"] for r in rows]
        assert {f.name: f.stat().st_mtime_ns for f in runs.iterdir()} == mtimes  # nothing rerun
        assert time.time() - t0 < 5

        table = sweep.load_summary(tmp)
        assert len(table["run_id"]) == 8 and np.all(table["status"] == "ok")
        assert table["point"].dtype.kind == "i" and table["run_id"].dtype.kind == "U"
        assert np.allclose(table["mean_energy"], [r["mean_energy"] for r in rows])
        assert np.all(np.isnan(table["acc_flip"]))                    # flips unused (canonical)
    print("run_sweep: parallel results equal serial runs; replicas differ; "
          "a second call reruns nothing; summary.csv loads with the right types")


def test_failed_run_is_reported():
    with tempfile.TemporaryDirectory() as tmp:
        row = sweep._run_one(replace(SMALL, T=-1.0), str(Path(tmp) / "x.npz"),
                             str(Path(tmp) / "x.json"), {"run_id": "x", "point": 0, "replica": 0})
        assert row["status"].startswith("error: ValueError") and "traceback" in row
        assert (Path(tmp) / "x.json").exists() and not (Path(tmp) / "x.npz").exists()
    print("failure handling: an error inside a run is caught and reported, not raised")


def test_deadline_stops_and_resumes():
    jobs = sweep.grid(replace(SMALL, measure_sweeps=20000), {"T": [0.3, 0.4, 0.5, 0.6, 0.7, 0.8]})
    with tempfile.TemporaryDirectory() as tmp:
        rows = sweep.run_sweep(jobs, tmp, replicas=3, n_workers=2, verbose=False,
                               deadline=time.time() - 1)
        assert rows == [] and sweep.load_summary(tmp)["run_id"].size == 0
        rows = sweep.run_sweep(jobs, tmp, replicas=3, n_workers=2, verbose=False,
                               deadline=time.time() + 1.0)
        assert 0 < len(rows) < 18 and all(r["status"] == "ok" for r in rows)
        rows2 = sweep.run_sweep(jobs, tmp, replicas=3, n_workers=2, verbose=False)
        assert len(rows2) == 18 and all(r["status"] == "ok" for r in rows2)
        done_first = {r["run_id"] for r in rows}
        assert done_first <= {r["run_id"] for r in rows2}
    print(f"deadline: past deadline runs nothing; a 1 s deadline stopped after {len(rows)} of 18 "
          f"runs; a second call finished the rest")


if __name__ == "__main__":
    t_all = time.time()
    for test in (test_grid_and_ternary, test_seeds_and_ids, test_ids_unchanged_by_lattice_field,
                 test_old_summary_without_lattice_column, test_failed_run_is_reported, test_parallel_matches_serial_and_resumes,
                 test_deadline_stops_and_resumes):
        t0 = time.time()
        test()
        print(f"  [{test.__name__} passed in {time.time() - t0:.1f} s]\n")
    print(f"All sweep tests passed in {time.time() - t_all:.0f} s")
