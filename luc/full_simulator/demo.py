"""
Two short demo runs (about 5 s each) with summary figures.

    python demo.py              # writes to ./output/ next to this file
    python demo.py some/dir     # or to a directory of your choice
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import full_simulator as fs
import plotting

DEMOS = {
    # Canonical: G and P each prefer their own kind (eps_GP = 0.5 < 1), below both T_c's.
    # Expect separate G, P and empty domains that slowly coarsen.
    "canonical_demix": fs.Params(
        ensemble="canonical", p_flip=0.0, p_local_swap=0.5, p_nonlocal_swap=0.5,
        V_GP=-0.5, V_PP=-1.0, x_G=0.40, x_P=0.10, T=0.25,
        equil_sweeps=2000, measure_sweeps=8000, seed=1),
    # Grand canonical: G and P interact identically; chemical potentials favour the dense
    # phase. Expect one dense mixed phase with x_P / x_G = exp(-(h_P - h_G) / T) = 0.42.
    "gc_condensing": fs.Params(
        ensemble="grand_canonical", p_flip=0.5, p_local_swap=0.5,
        V_GP=-1.0, V_PP=-1.0, h_G=1.55, h_P=1.85, x_G=0.2, x_P=0.05, T=0.35,
        equil_sweeps=2000, measure_sweeps=8000, seed=2),
}

if __name__ == "__main__":
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent / "output"
    out.mkdir(parents=True, exist_ok=True)
    for name, p in DEMOS.items():
        res = fs.run(p)
        fs.save(res, out / f"{name}.npz")
        plotting.plot_summary(res, out / f"{name}.png")
        print(f"   -> {out / name}.png")
