"""
Block (box) occupation analysis of saved ternary-scan results.

Reads data.npz written by abv_ternary.py, splits every final lattice into
BOX x BOX boxes, counts A, B and vacancies in each box and normalizes by BOX^2,
so each box has local fractions (x_A, x_B, x_v) between 0 and 1.
Coexisting phases show up as separate peaks in these histograms.

Usage:
    python abv_blocks.py                      # uses DEFAULT_RUN below
    python abv_blocks.py export/<run folder>  # any folder containing data.npz
Outputs (in the same folder):
    box_histograms_<BOX>x<BOX>.png        one panel per composition, same layout as snapshots.png
    box_ternary_<BOX>x<BOX>.png           each run's boxes as dots on a ternary triangle, 5x8 grid
    box_phase_diagram_<BOX>x<BOX>.png     the same triangles placed at each run's composition
                                          on one big ternary diagram
    *_binned.png                          the same two plots, coarse-grained: boxes counted in
                                          triangular cells, cell opacity = fraction of boxes
    snapshot_phase_diagram.png            each run's final lattice placed at its composition
    box_counts_<BOX>x<BOX>.npz            per-box counts, shape (n_runs, n_boxes, 3) = (A, B, v)

Ternary coordinates: A bottom-left, B bottom-right, v top. Dot color mixes red (A),
blue (B) and gray (v) by the box's composition; dot area grows with the number of
boxes that have exactly that composition.
"""

import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch

import abv_mc as mc


# =============================================================================
# PARAMETERS  --  edit these
# =============================================================================

BOX = 8                      # box side length in lattice sites (must divide L)
BIN_WIDTH_SITES = 2          # histogram bin width in sites (2 -> bins of 2/64)

# Coarse-grained ternary plots: the triangle is cut into COARSE_N^2 small triangular
# cells; each cell is filled with the color of its composition, with opacity set by
# the fraction of boxes that fall in it (fully opaque at ALPHA_FULL or more).
COARSE_N = 8
ALPHA_FULL = 0.25            # cell holding >= 25% of a run's boxes is fully opaque
ALPHA_MIN = 0.12             # faintest nonempty cell (a single box)
DEFAULT_RUN = mc.EXPORT_DIR / "ternary_eAA2_eBB1_eAB1_T0.50_n25000"

# Histogram colors: A, B, vacancy. The snapshot vacancy color is too light for
# a line, so the histograms use a mid gray for vacancies.
HIST_COLORS = {"A": mc.COLOR_A, "B": mc.COLOR_B, "v": "#7a7a7a"}

# Ternary dot colors: a box with fractions (xA, xB, xv) gets
# xA * TERN_A + xB * TERN_B + xv * TERN_V (mixed in RGB).
TERN_A = np.array(matplotlib.colors.to_rgb("#e0303f"))
TERN_B = np.array(matplotlib.colors.to_rgb("#1f7fd1"))
TERN_V = np.array(matplotlib.colors.to_rgb("#8f8f8f"))
SQRT3_2 = np.sqrt(3) / 2


# =============================================================================
# BOX COUNTS
# =============================================================================

def box_counts(config, box=BOX):
    """Counts of (A, B, vacancy) in each box x box block of one lattice.
    config: (L, L) array of physical types (0 = vac, 1 = A, 2 = B).
    Returns an (n_boxes, 3) integer array, columns A, B, v."""
    L = config.shape[0]
    if L % box:
        raise ValueError(f"box size {box} does not divide L = {L}")
    nb = L // box
    # (nb, box, nb, box) -> one row of box*box sites per block
    blocks = config.reshape(nb, box, nb, box).swapaxes(1, 2).reshape(nb * nb, box * box)
    nA = np.sum(blocks == mc.TYPE_A, axis=1)
    nB = np.sum(blocks == mc.TYPE_B, axis=1)
    nv = np.sum(blocks == mc.VAC, axis=1)
    return np.stack([nA, nB, nv], axis=1)


# =============================================================================
# PLOTTING
# =============================================================================

def plot_box_histograms(fractions, compositions, groups, meta, filename, ncols=5):
    """fractions: (n_runs, n_boxes, 3) local fractions (A, B, v).
    One panel per run; species absent from a run are not drawn."""
    n = len(fractions)
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(2.5 * ncols + 1.2, 2.0 * nrows + 1.2),
                             squeeze=False, sharex=True, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.03, h_pad=0.04, wspace=0.03, hspace=0.03)
    for ax in axes.flat[n:]:
        ax.axis("off")

    npts = BOX * BOX
    edges = (np.arange(-0.5, npts + BIN_WIDTH_SITES, BIN_WIDTH_SITES)) / npts
    n_boxes = fractions.shape[1]

    for idx, ax in enumerate(axes.flat[:n]):
        comp = compositions[idx]
        for s, name in enumerate(["A", "B", "v"]):
            if comp[s] == 0:          # species not present in this run
                continue
            w = np.full(n_boxes, 1.0 / n_boxes)    # y = fraction of boxes
            ax.hist(fractions[idx, :, s], bins=edges, weights=w,
                    histtype="stepfilled", color=HIST_COLORS[name], alpha=0.25, lw=0)
            ax.hist(fractions[idx, :, s], bins=edges, weights=w,
                    histtype="step", color=HIST_COLORS[name], lw=1.2)
        ax.set_xlim(0, 1)
        ax.set_xticks([0, 0.5, 1])
        ax.set_ylim(bottom=0)
        ax.tick_params(labelsize=8)
        ax.grid(axis="y", color="#e6e6e6", lw=0.5)
        ax.set_title(f"{comp[0]:.2f} : {comp[1]:.2f} : {comp[2]:.2f}", fontsize=9, pad=3)
        if idx % ncols == 0:
            ax.set_ylabel(f"{groups[idx]}\nfraction of boxes", fontsize=9)

    for ax in axes[-1]:
        ax.set_xlabel("box occupation  $n / %d$" % npts, fontsize=9)

    fig.suptitle(f"Local composition histograms: {BOX}x{BOX} boxes "
                 f"({n_boxes} per lattice),  T = {meta['T']:g},  L = {meta['L']},  "
                 f"{meta['n_sweeps']} sweeps\n"
                 rf"$\epsilon_{{AA}}={meta['eAA']:g},\ \epsilon_{{BB}}={meta['eBB']:g},"
                 rf"\ \epsilon_{{AB}}={meta['eAB']:g}$      panel titles: $x_A : x_B : x_v$"
                 f"      bin width {BIN_WIDTH_SITES}/{npts}",
                 fontsize=12)
    handles = [Patch(facecolor=HIST_COLORS[k], alpha=0.6, label=lbl)
               for k, lbl in [("A", "A"), ("B", "B"), ("v", "vacancy")]]
    fig.legend(handles=handles, loc="outside lower center", ncol=3)
    fig.savefig(filename)
    plt.close(fig)
    return filename


# =============================================================================
# TERNARY PLOTS
# =============================================================================

def ternary_xy(frac):
    """(..., 3) fractions (A, B, v) -> (x, y) with A=(0,0), B=(1,0), v=(1/2, sqrt3/2)."""
    frac = np.asarray(frac, dtype=float)
    return frac[..., 1] + 0.5 * frac[..., 2], SQRT3_2 * frac[..., 2]


def ternary_color(frac):
    """RGB color for each composition by mixing the A, B and v colors."""
    frac = np.asarray(frac, dtype=float)
    return np.clip(frac[..., 0:1] * TERN_A + frac[..., 1:2] * TERN_B
                   + frac[..., 2:3] * TERN_V, 0, 1)


def unique_compositions(counts):
    """Merge boxes with identical (nA, nB, nv). Returns (fractions, multiplicity)."""
    uniq, mult = np.unique(counts, axis=0, return_counts=True)
    return uniq / (BOX * BOX), mult


def ternary_cells(frac, n=COARSE_N):
    """Coarse-grain compositions into the n^2 triangular cells of a 1/n ternary grid.
    Returns (vertices, cell_compositions, fraction_of_points) for nonempty cells;
    vertices are (n_cells, 3, 3) compositions of each cell's corners."""
    frac = np.asarray(frac, dtype=float)
    # nudge every point a hair toward an off-center interior point, so points exactly
    # on grid lines or corners (including the exact center) fall inside one cell
    eps = 1e-9
    q = np.array([0.5, 0.3, 0.2])
    g = (frac * (1 - eps) + eps * q) * n
    ijk = np.floor(g).astype(int)
    uniq, mult = np.unique(ijk, axis=0, return_counts=True)
    verts = []
    for i, j, k in uniq:
        if i + j + k == n - 1:     # upward cell
            v = [(i + 1, j, k), (i, j + 1, k), (i, j, k + 1)]
        else:                      # downward cell (i + j + k == n - 2)
            v = [(i + 1, j + 1, k), (i + 1, j, k + 1), (i, j + 1, k + 1)]
        verts.append(np.array(v, dtype=float) / n)
    verts = np.array(verts)
    return verts, verts.mean(axis=1), mult / len(frac)


def draw_box_triangle(ax, counts, center, side, overall=None, size_scale=1.0,
                      size_floor=5.0, outline_color="#555555", fill_color="white",
                      lw=0.8, style="dots"):
    """Draw one run's boxes inside an up-pointing triangle of side `side` whose
    centroid is at `center` (data coordinates of `ax`).
    style="dots":   one dot per distinct box composition, area ~ number of boxes.
    style="binned": coarse-grained cells, opacity ~ fraction of boxes in the cell."""
    cx, cy = center
    # corners of the small triangle, positioned so its centroid is at center
    ox, oy = cx - side / 2, cy - side * SQRT3_2 / 3
    corners = np.array([[0, 0], [1, 0], [0.5, SQRT3_2], [0, 0]]) * side + [ox, oy]
    ax.fill(corners[:, 0], corners[:, 1], color=fill_color, zorder=2, lw=0)
    ax.plot(corners[:, 0], corners[:, 1], color=outline_color, lw=lw,
            zorder=3 if style == "dots" else 5, solid_joinstyle="miter")

    if style == "binned":
        verts, cell_comp, cell_frac = ternary_cells(counts / (BOX * BOX))
        vx, vy = ternary_xy(verts)
        polys = np.stack([ox + side * vx, oy + side * vy], axis=-1)
        alpha = np.clip(np.sqrt(cell_frac / ALPHA_FULL), ALPHA_MIN, 1.0)
        rgba = np.concatenate([ternary_color(cell_comp), alpha[:, None]], axis=1)
        ax.add_collection(PolyCollection(polys, facecolors=rgba, edgecolors="none",
                                         zorder=4))
    else:
        frac, mult = unique_compositions(counts)
        x, y = ternary_xy(frac)
        n_boxes = counts.shape[0]
        # area proportional to number of boxes, floor keeps single boxes visible
        sizes = size_scale * (size_floor + 900 * mult / n_boxes)
        order = np.argsort(mult)              # big dots drawn last, on top
        ax.scatter(ox + side * x[order], oy + side * y[order], s=sizes[order],
                   c=ternary_color(frac[order]), edgecolors="white", linewidths=0.3,
                   alpha=1.0, zorder=4)
    if overall is not None:
        px, py = ternary_xy(overall)
        ax.scatter([ox + side * px], [oy + side * py], marker="x", s=22 * size_scale,
                   color="black", linewidths=1.1, zorder=5)
    return corners


def draw_color_key(ax):
    """Filled triangle showing the dot color for every composition."""
    n = 220
    xs, ys = np.meshgrid(np.linspace(0, 1, n), np.linspace(0, SQRT3_2, n))
    xv = ys / SQRT3_2
    xB = xs - 0.5 * xv
    xA = 1 - xB - xv
    inside = (xA >= 0) & (xB >= 0) & (xv >= 0)
    rgb = ternary_color(np.stack([xA, xB, xv], axis=-1))
    rgba = np.concatenate([rgb, inside[..., None].astype(float)], axis=-1)
    ax.imshow(rgba, origin="lower", extent=(0, 1, 0, SQRT3_2), interpolation="bilinear")
    tri = np.array([[0, 0], [1, 0], [0.5, SQRT3_2], [0, 0]])
    ax.plot(tri[:, 0], tri[:, 1], color="#444444", lw=0.8)
    ax.text(-0.04, -0.04, "A", ha="right", va="top", fontsize=15, fontweight="bold",
            color=TERN_A)
    ax.text(1.04, -0.04, "B", ha="left", va="top", fontsize=15, fontweight="bold",
            color=TERN_B)
    ax.text(0.5, SQRT3_2 + 0.05, "v", ha="center", va="bottom", fontsize=15,
            fontweight="bold", color=TERN_V)
    ax.set_xlim(-0.15, 1.15)
    ax.set_ylim(-0.15, SQRT3_2 + 0.2)
    ax.set_aspect("equal")
    ax.axis("off")


def draw_ternary_frame(ax, n_div=6, labels=True, fontsize=16):
    """Big triangle outline, 1/n_div gridlines and corner labels."""
    tri = np.array([[0, 0], [1, 0], [0.5, SQRT3_2], [0, 0]])
    ax.plot(tri[:, 0], tri[:, 1], color="#333333", lw=1.2, zorder=1)
    for i in range(1, n_div):
        f = i / n_div
        for a, b in [((f, 1 - f, 0), (f, 0, 1 - f)),      # constant x_A
                     ((1 - f, f, 0), (0, f, 1 - f)),      # constant x_B
                     ((1 - f, 0, f), (0, 1 - f, f))]:     # constant x_v
            (x0, y0), (x1, y1) = ternary_xy(a), ternary_xy(b)
            ax.plot([x0, x1], [y0, y1], color="#e4e4e4", lw=0.7, zorder=0)
    if labels:
        ax.text(-0.03, -0.03, "A", ha="right", va="top", fontsize=fontsize + 6,
                fontweight="bold", color=TERN_A)
        ax.text(1.03, -0.03, "B", ha="left", va="top", fontsize=fontsize + 6,
                fontweight="bold", color=TERN_B)
        ax.text(0.5, SQRT3_2 + 0.03, "v", ha="center", va="bottom", fontsize=fontsize + 6,
                fontweight="bold", color=TERN_V)
        # tick labels, pushed out past the small triangles that sit on the edges
        for i in range(1, n_div):
            f = i / n_div
            x, y = ternary_xy((1 - f, f, 0))                      # bottom edge: x_B
            ax.text(x, y - 0.065, f"{f:.2f}", ha="center", va="top", fontsize=14,
                    color="black")
            x, y = ternary_xy((1 - f, 0, f))                      # left edge: x_v
            ax.text(x - 0.075, y, f"{f:.2f}", ha="right", va="center", fontsize=14,
                    color="black")
            x, y = ternary_xy((0, 1 - f, f))                      # right edge: x_v
            ax.text(x + 0.075, y, f"{f:.2f}", ha="left", va="center", fontsize=14,
                    color="black")
        ax.text(0.5, -0.115, r"$x_B$  (A–B edge)", ha="center", va="top",
                fontsize=17, color="black")
        ax.text(0.08, 0.50, r"$x_v$  (A–v edge)", ha="center", va="center",
                fontsize=17, color="black", rotation=60)
        ax.text(0.92, 0.50, r"$x_v$  (B–v edge)", ha="center", va="center",
                fontsize=17, color="black", rotation=-60)


def title_lines(meta):
    return (f"T = {meta['T']:g},  L = {meta['L']},  {meta['n_sweeps']} sweeps,  "
            rf"$\epsilon_{{AA}}={meta['eAA']:g},\ \epsilon_{{BB}}={meta['eBB']:g},"
            rf"\ \epsilon_{{AB}}={meta['eAB']:g}$")


def plot_phase_diagram(counts, compositions, meta, filename, side=0.098, style="dots"):
    """Big ternary diagram with one small box-composition triangle at each run's
    overall composition. side: small-triangle side as a fraction of the big one
    (0.111 is the largest that avoids overlaps on the 1/6 grid + centroid layout)."""
    fig = plt.figure(figsize=(16, 14.6))
    ax = fig.add_axes([0.04, 0.05, 0.92, 0.86])
    draw_ternary_frame(ax)
    for cnt, comp in zip(counts, compositions):
        draw_box_triangle(ax, cnt, ternary_xy(comp), side, overall=comp,
                          size_scale=0.4, size_floor=18, fill_color="white", lw=0.7,
                          style=style)
    ax.set_xlim(-0.14, 1.14)
    ax.set_ylim(-0.15, SQRT3_2 + 0.07)
    ax.set_aspect("equal")
    ax.axis("off")

    key = fig.add_axes([0.03, 0.70, 0.17, 0.17])
    draw_color_key(key)
    key.set_title("cell color = composition" if style == "binned"
                  else "dot color = box composition", fontsize=14, pad=4, color="black")

    if style == "binned":
        how = (f"Each small triangle is cut into {COARSE_N}x{COARSE_N} cells; a cell is\n"
               f"colored by its composition and is more opaque the more\n"
               f"{BOX}x{BOX} boxes fall in it (opaque at {ALPHA_FULL:.0%} of "
               f"{counts.shape[1]} boxes).\n")
    else:
        how = (f"Each dot: {BOX}x{BOX} boxes with that local composition\n"
               f"(area grows with number of boxes, {counts.shape[1]} boxes per run).\n")
    fig.text(0.97, 0.86,
             f"Each small triangle: one run, placed at its overall composition.\n"
             + how +
             f"x = the run's overall composition.\n"
             f"Bright spots / piles = coexisting phases.",
             ha="right", va="top", fontsize=14, color="black", linespacing=1.5)
    fig.suptitle(f"Ternary phase diagram from {BOX}x{BOX} box compositions\n"
                 + title_lines(meta), fontsize=19, y=0.99)
    fig.savefig(filename, dpi=200)
    plt.close(fig)
    return filename


def plot_snapshot_phase_diagram(configs, compositions, meta, filename, side=0.08):
    """Big ternary diagram with each run's final lattice drawn as a square image
    centered at its overall composition. side: image width as a fraction of the big
    triangle's side (0.083 is the largest that avoids overlaps on this layout)."""
    fig = plt.figure(figsize=(16, 14.6))
    ax = fig.add_axes([0.04, 0.05, 0.92, 0.86])
    draw_ternary_frame(ax)
    for cfg, comp in zip(configs, compositions):
        cx, cy = ternary_xy(comp)
        h = side / 2
        ax.imshow(cfg.T, origin="lower", cmap=mc.type_colormap(), vmin=0, vmax=2,
                  interpolation="nearest", extent=(cx - h, cx + h, cy - h, cy + h),
                  zorder=3)
        ax.add_patch(plt.Rectangle((cx - h, cy - h), side, side, fill=False,
                                   ec="#555555", lw=0.7, zorder=4))
        ax.scatter([cx], [cy], s=6, color="black", zorder=5)   # exact sampling point
    ax.set_xlim(-0.14, 1.14)
    ax.set_ylim(-0.15, SQRT3_2 + 0.07)
    ax.set_aspect("equal")
    ax.axis("off")

    fig.legend(handles=mc.type_legend_handles(), loc="upper left",
               bbox_to_anchor=(0.04, 0.86), fontsize=15, title="lattice sites",
               title_fontsize=15)
    fig.text(0.97, 0.86,
             "Each square: final configuration of one run,\n"
             "centered at its overall composition (black dot).",
             ha="right", va="top", fontsize=14, color="black", linespacing=1.5)
    fig.suptitle("Final configurations on the ternary diagram\n" + title_lines(meta),
                 fontsize=19, y=0.99)
    fig.savefig(filename, dpi=200)
    plt.close(fig)
    return filename


def plot_ternary_grid(counts, compositions, groups, meta, filename, ncols=5,
                      style="dots"):
    """Same box-composition triangles as plot_phase_diagram, one large panel per run
    in the same order as snapshots.png."""
    n = len(counts)
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(2.9 * ncols + 1.0, 2.75 * nrows + 1.6),
                             squeeze=False, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.02, h_pad=0.03, wspace=0.01, hspace=0.02)
    for ax in axes.flat[n:]:
        ax.axis("off")
    for idx, ax in enumerate(axes.flat[:n]):
        comp = compositions[idx]
        center = (0.5, SQRT3_2 / 3)                    # centroid of the unit triangle
        draw_box_triangle(ax, counts[idx], center, 1.0, overall=comp, size_scale=1.0,
                          fill_color="#fbfbfb", lw=0.8, style=style)
        ax.text(-0.02, -0.03, "A", ha="right", va="top", fontsize=9, fontweight="bold",
                color=TERN_A)
        ax.text(1.02, -0.03, "B", ha="left", va="top", fontsize=9, fontweight="bold",
                color=TERN_B)
        ax.text(0.5, SQRT3_2 + 0.02, "v", ha="center", va="bottom", fontsize=9,
                fontweight="bold", color=TERN_V)
        ax.set_xlim(-0.1, 1.1)
        ax.set_ylim(-0.08, SQRT3_2 + 0.1)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"{comp[0]:.2f} : {comp[1]:.2f} : {comp[2]:.2f}", fontsize=10, pad=1)
        if idx % ncols == 0:
            ax.text(-0.2, SQRT3_2 / 2, groups[idx], rotation=90, ha="center",
                    va="center", fontsize=10)
    how = (f"coarse-grained into {COARSE_N}x{COARSE_N} cells, opacity ~ fraction of boxes"
           if style == "binned" else
           "one dot per distinct composition, area ~ number of boxes")
    fig.suptitle(f"{BOX}x{BOX} box compositions on the ternary triangle "
                 f"({how}, x = overall composition)\n" + title_lines(meta)
                 + r"      panel titles: $x_A : x_B : x_v$", fontsize=12)
    fig.savefig(filename)
    plt.close(fig)
    return filename


# =============================================================================
# MAIN
# =============================================================================

ALL_OUTPUTS = ("histograms", "snapshot_phase", "dots_grid", "dots_phase",
               "binned_grid", "binned_phase")


def analyze(run_dir, outputs=ALL_OUTPUTS, verbose=True):
    """Box-count one scan folder (containing data.npz), save box_counts_<BOX>x<BOX>.npz
    and the requested figures. Returns the list of files written."""
    run_dir = Path(run_dir)
    d = np.load(run_dir / "data.npz")
    configs = d["final_configs"]
    compositions = d["composition"]
    groups = d["group"]
    meta = {k: d[k].item() for k in ["T", "L", "n_sweeps", "eAA", "eBB", "eAB"]}

    counts = np.array([box_counts(c) for c in configs])          # (n_runs, n_boxes, 3)
    assert np.all(counts.sum(axis=2) == BOX * BOX)
    fractions = counts / (BOX * BOX)

    tag = f"{BOX}x{BOX}"
    saved = [run_dir / f"box_counts_{tag}.npz"]
    np.savez_compressed(saved[0], counts=counts, box=BOX, composition=compositions,
                        group=groups, columns=np.array(["A", "B", "v"]))
    if "histograms" in outputs:
        saved.append(plot_box_histograms(fractions, compositions, groups, meta,
                                         run_dir / f"box_histograms_{tag}.png"))
    if "snapshot_phase" in outputs:
        saved.append(plot_snapshot_phase_diagram(configs, compositions, meta,
                                                 run_dir / "snapshot_phase_diagram.png"))
    for style, suffix in [("dots", ""), ("binned", "_binned")]:
        if f"{style}_grid" in outputs:
            saved.append(plot_ternary_grid(counts, compositions, groups, meta,
                                           run_dir / f"box_ternary_{tag}{suffix}.png",
                                           style=style))
        if f"{style}_phase" in outputs:
            saved.append(plot_phase_diagram(counts, compositions, meta,
                                            run_dir / f"box_phase_diagram_{tag}{suffix}.png",
                                            style=style))
    if verbose:
        print(f"{len(configs)} runs, {counts.shape[1]} boxes each. Saved "
              f"{', '.join(Path(f).name for f in saved)} to {run_dir}")
    return saved


def main():
    run_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_RUN
    analyze(run_dir)


if __name__ == "__main__":
    main()
