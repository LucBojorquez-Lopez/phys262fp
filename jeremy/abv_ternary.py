"""
Ternary composition scan of the ABv model at a single temperature.

Uses the Monte Carlo engine in abv_mc.py. Compositions (x_A, x_B, x_v) are laid out
on the ternary triangle with each edge divided into sixths:

    edges     5 points on each edge (A-B, A-v, B-v), vertices excluded     -> 15 runs
    interior  centers of the 15 upside-down small triangles of the 1/6 grid:
              (a + 2/3, b + 2/3, c + 2/3) / 6   with a + b + c = 4          -> 15 runs
              plus the 10 interior points of the 1/6 grid itself:
              (a, b, c) / 6   with a, b, c >= 1, a + b + c = 6              -> 10 runs

The vertices (pure A, pure B, pure v) are not simulated: a single species has no
different-type pairs to swap, and pure vacancy has zero energy.

Usage:
    python abv_ternary.py
Outputs go to ./export/ternary_<energies>_T<T>/:
    snapshots.png   final configuration for every composition
    data.npz        compositions, E/N vs sweep, final lattices, acceptance, seeds
"""

import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace

import numpy as np
import matplotlib.pyplot as plt

import abv_mc as mc


# =============================================================================
# PARAMETERS  --  edit these
# =============================================================================

BASE = mc.Params(
    L=128,
    eAA=2.0, eBB=1.0, eAB=1.0,   # units of J (k_B = 1)
    T=0.5,
    n_sweeps=25000,
    save_interval=25000,         # only the final snapshot is needed
    check_interval=500,
    verbose=False,
)

N_DIV = 6        # each edge is divided into N_DIV parts (5 points per edge)
INCLUDE_GRID_INTERIOR = True   # also run the interior points of the 1/N_DIV grid
N_WORKERS = mc.N_WORKERS


# =============================================================================
# COMPOSITIONS
# =============================================================================

def edge_compositions(n=N_DIV):
    """Points strictly inside each edge, as (group, x_A, x_B, x_v)."""
    pts = []
    for i in range(1, n):
        pts.append(("A-B edge", i / n, 1 - i / n, 0.0))
    for i in range(1, n):
        pts.append(("A-v edge", i / n, 0.0, 1 - i / n))
    for i in range(1, n):
        pts.append(("B-v edge", 0.0, i / n, 1 - i / n))
    return pts


def interior_compositions(n=N_DIV, include_grid=INCLUDE_GRID_INTERIOR):
    """Centers of the upside-down small triangles of the 1/n grid, optionally plus
    the grid's own interior points. Ordered from the vacancy vertex downward
    (decreasing x_v), A-rich to B-rich within a row."""
    pts = []
    for c in range(n - 2, -1, -1):
        for a in range(n - 2 - c, -1, -1):
            b = n - 2 - a - c
            pts.append(("interior",
                        (a + 2 / 3) / n, (b + 2 / 3) / n, (c + 2 / 3) / n))
    if include_grid:
        for c in range(1, n - 1):
            for a in range(1, n - c):
                b = n - a - c
                if b >= 1:
                    pts.append(("interior", a / n, b / n, c / n))
    pts.sort(key=lambda q: (-round(q[3], 9), -round(q[1], 9)))
    return pts


def all_compositions():
    return edge_compositions() + interior_compositions()


# =============================================================================
# PLOTTING
# =============================================================================

def plot_snapshot_grid(results, filename, ncols=5):
    """All final snapshots, one row per group (edges first, then interior)."""
    n = len(results)
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(2.5 * ncols + 1.2, 2.75 * nrows + 1.0),
                             squeeze=False, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.03, h_pad=0.04, wspace=0.02, hspace=0.02)
    for ax in axes.flat[n:]:
        ax.axis("off")

    for idx, (ax, res) in enumerate(zip(axes.flat, results)):
        xA, xB, xv = res["composition"]
        ax.imshow(res["snapshots"][-1].T, origin="lower", cmap=mc.type_colormap(),
                  vmin=0, vmax=2, interpolation="nearest")
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color("#999999")
            spine.set_linewidth(0.6)
        ax.set_title(f"{xA:.2f} : {xB:.2f} : {xv:.2f}", fontsize=9, pad=3)
        if idx % ncols == 0:
            ax.set_ylabel(res["group"], fontsize=10, labelpad=6)

    p = results[0]["params"]
    fig.suptitle(f"Final configurations after {p.n_sweeps} sweeps,  $T = {p.T:g}$,  "
                 f"$L = {p.L}$\n{mc.energy_label(p)}      "
                 r"panel titles: $x_A : x_B : x_v$", fontsize=12)
    fig.legend(handles=mc.type_legend_handles(), loc="outside lower center", ncol=3)
    fig.savefig(filename)
    plt.close(fig)
    return filename


def save_scan_data(results, filename):
    """Save one temperature's composition scan. results: list of run_job outputs
    with "group" and "composition" added, in composition order."""
    p = results[0]["params"]
    np.savez_compressed(
        filename,
        group=np.array([r["group"] for r in results]),
        composition=np.array([r["composition"] for r in results]),    # (n, 3): xA, xB, xv
        energies=np.array([r["energies"] for r in results]),          # (n, n_sweeps+1), E/N
        final_configs=np.array([r["snapshots"][-1] for r in results]),  # 0=vac, 1=A, 2=B
        acceptance_mean=np.array([r["acceptance_mean"] for r in results]),
        seeds=np.array([r["params"].seed for r in results]),
        eAA=p.eAA, eBB=p.eBB, eAB=p.eAB, T=p.T, L=p.L, n_sweeps=p.n_sweeps,
    )
    return filename


# =============================================================================
# MAIN
# =============================================================================

def main():
    comps = all_compositions()
    tag = (f"ternary_eAA{mc.fmt_num(BASE.eAA)}_eBB{mc.fmt_num(BASE.eBB)}"
           f"_eAB{mc.fmt_num(BASE.eAB)}_T{BASE.T:.2f}_n{BASE.n_sweeps}")
    out = mc.EXPORT_DIR / tag
    out.mkdir(parents=True, exist_ok=True)

    mc.test_delta_U(replace(BASE, L=32))

    jobs = []
    for k, (group, xA, xB, xv) in enumerate(comps):
        p = replace(BASE, frac_A=xA, frac_B=xB, seed=k)
        jobs.append((k, group, (xA, xB, xv), p))

    print(f"Ternary scan: {len(jobs)} compositions, T = {BASE.T}, L = {BASE.L}, "
          f"{BASE.n_sweeps} sweeps, {N_WORKERS} workers")

    results = [None] * len(jobs)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=N_WORKERS) as pool:
        futures = {pool.submit(mc.run_job, p): (k, group, comp)
                   for k, group, comp, p in jobs}
        for n_done, fut in enumerate(as_completed(futures), start=1):
            k, group, comp = futures[fut]
            res = fut.result()
            res["group"] = group
            res["composition"] = comp
            results[k] = res
            print(f"[{n_done:2d}/{len(jobs)}  {time.time() - t0:5.0f} s]  {group:9s}  "
                  f"xA:xB:xv = {comp[0]:.3f}:{comp[1]:.3f}:{comp[2]:.3f}  "
                  f"E/N = {res['energies'][-1]:.4f}  acc = {res['acceptance_mean']:.3f}",
                  flush=True)

    plot_snapshot_grid(results, out / "snapshots.png")

    save_scan_data(results, out / "data.npz")
    print(f"Done in {time.time() - t0:.0f} s. Saved snapshots.png and data.npz to {out}")


if __name__ == "__main__":
    main()
