"""
Ternary phase-diagram scan of the ABv model over a range of temperatures.

For every temperature in TEMPERATURES, runs the same 40 compositions as
abv_ternary.py (5 per edge + 25 interior) and writes, in
export/<energy set>_phase_diagram/T<T>/:
    data.npz                         compositions, E/N vs sweep, final lattices, ...
    box_counts_8x8.npz               A, B, v counts in every 8x8 box
    box_phase_diagram_8x8_binned.png coarse-grained box compositions on the diagram
    snapshot_phase_diagram.png       final lattices on the diagram

All runs (temperatures x compositions) share one process pool; each temperature's
files are written as soon as its last run finishes. At the end, each figure type is
also collected into a multi-page TIFF stack (one page per temperature, low T first):
    export/<energy set>_phase_diagram/stack_<figure name>.tif

Usage:
    python abv_phase_diagram_T.py            # run everything, then build the stacks
    python abv_phase_diagram_T.py --stacks   # only rebuild the stacks from saved PNGs
"""

import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path

import numpy as np
from PIL import Image

import abv_mc as mc
import abv_ternary as tern
import abv_blocks as blocks


# =============================================================================
# PARAMETERS  --  edit these
# =============================================================================

BASE = replace(tern.BASE, eAA=4, eBB=2, eAB=2.5, n_sweeps=25000,
               save_interval=25000)
TEMPERATURES = [round(T, 2) for T in np.arange(0.1, 5 + 1e-9, 0.1)]
# TEMPERATURES = [round(T, 2) for T in np.arange(0.1, 1.5 + 1e-9, 0.1)]
OUTPUTS = ("binned_phase", "snapshot_phase")    # figures made for each temperature
N_WORKERS = mc.N_WORKERS


def out_root(p=BASE):
    return mc.EXPORT_DIR / (f"eAA{mc.fmt_num(p.eAA)}_eBB{mc.fmt_num(p.eBB)}"
                            f"_eAB{mc.fmt_num(p.eAB)}_phase_diagram")


def temp_dirname(T):
    return f"T{T:.2f}"


STACK_FIGURES = ("box_phase_diagram_8x8_binned.png", "snapshot_phase_diagram.png")


def make_tiff_stacks(root=None, figures=STACK_FIGURES):
    """Combine each figure across temperatures into a multi-page TIFF (one page per
    temperature, in increasing T). Pages are padded with white to a common size."""
    root = root or out_root()
    t_dirs = sorted((d for d in root.iterdir() if d.is_dir() and d.name.startswith("T")),
                    key=lambda d: float(d.name[1:]))
    written = []
    for name in figures:
        paths = [d / name for d in t_dirs if (d / name).exists()]
        if not paths:
            continue
        frames = [Image.open(p).convert("RGB") for p in paths]
        W = max(f.width for f in frames)
        H = max(f.height for f in frames)
        pages = []
        for f in frames:
            page = Image.new("RGB", (W, H), "white")
            page.paste(f, ((W - f.width) // 2, (H - f.height) // 2))
            pages.append(page)
        out = root / f"stack_{Path(name).stem}.tif"
        pages[0].save(out, save_all=True, append_images=pages[1:],
                      compression="tiff_deflate", dpi=(200, 200))
        written.append(out)
        print(f"stack: {out.name}  ({len(pages)} pages, {W}x{H}, "
              f"T = {', '.join(p.parent.name[1:] for p in paths)})")
    return written


def main():
    comps = tern.all_compositions()
    root = out_root()
    root.mkdir(parents=True, exist_ok=True)
    mc.test_delta_U(replace(BASE, L=32))

    jobs = []
    for i, T in enumerate(TEMPERATURES):
        for k, (group, xA, xB, xv) in enumerate(comps):
            p = replace(BASE, T=T, frac_A=xA, frac_B=xB, seed=1000 * i + k)
            jobs.append(((T, k), group, (xA, xB, xv), p))

    n_total = len(jobs)
    print(f"Phase-diagram scan: {len(TEMPERATURES)} temperatures x {len(comps)} "
          f"compositions = {n_total} runs, L = {BASE.L}, {BASE.n_sweeps} sweeps, "
          f"{N_WORKERS} workers -> {root}", flush=True)

    per_T = {T: [None] * len(comps) for T in TEMPERATURES}
    n_left = {T: len(comps) for T in TEMPERATURES}
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=N_WORKERS) as pool:
        futures = {pool.submit(mc.run_job, p): (key, group, comp)
                   for key, group, comp, p in jobs}
        for n_done, fut in enumerate(as_completed(futures), start=1):
            (T, k), group, comp = futures[fut]
            res = fut.result()
            res["group"] = group
            res["composition"] = comp
            per_T[T][k] = res
            n_left[T] -= 1
            if n_done % 20 == 0 or n_done == n_total:
                print(f"[{n_done:3d}/{n_total}  {time.time() - t0:6.0f} s]", flush=True)
            if n_left[T] == 0:
                out = root / temp_dirname(T)
                out.mkdir(exist_ok=True)
                tern.save_scan_data(per_T[T], out / "data.npz")
                blocks.analyze(out, outputs=OUTPUTS, verbose=False)
                per_T[T] = None        # free memory
                print(f"      T = {T:.1f} done -> {out.relative_to(mc.EXPORT_DIR)}",
                      flush=True)

    print(f"Done in {time.time() - t0:.0f} s.")
    make_tiff_stacks(root)


if __name__ == "__main__":
    if "--stacks" in sys.argv:
        make_tiff_stacks()
    else:
        main()
