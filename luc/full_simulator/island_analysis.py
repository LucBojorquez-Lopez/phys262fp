"""
Analysis of Luc's four island cases (island_cases.py; 2026-12-09, Catalog Agent).

    python island_cases.py OUT_DIR --analyse

For every run: the catalogue's own classification (outcomes.describe_run, on the observables
of analyze_overnight.collect, measurement window only), plus what the catalogue's contact
ratios cannot say about the minority P:
  q_G, q_P, q_E   where P's bonds go: the fraction of P's bonds that end on G, P or E
                  (measurement-window average). P inside G islands: q_E ~ 0; inside E: q_G ~ 0.
  pp_vs_random    q_P / (x_P / (x_P + x_host)): P-P contacts relative to P placed at random
                  among the sites of its host phase (host G, or E in case 4). 1 = random,
                  0 = P never touches P.
  p_cluster       largest connected P cluster / N_P (final state); p_islands = number of P
                  clusters of 10 or more sites (final state).
  p2_vs_random    how often a P's six second neighbours (two bonds away, same sublattice) are
                  P, relative to random placement in the host phase. Inside a checkerboard
                  (alternating) patch of P and G it is 1 / (P share of the host), about 5.5 here;
                  for scattered P about 1. Tests for alternating islands, which P-P clusters
                  cannot see (P in a checkerboard never touches P).
Writes OUT_DIR/analysis/island_runs.csv, island_overview.png (final states: one row per case,
temperature by replica across) and island_time.png (one run per case through time).
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import analyze_overnight as an
import full_simulator as fs
import island_cases as ic
import outcomes as oc

G, P, E = fs.G, fs.P, fs.E
MIN_ISLAND = 10
TIME_T = 0.25                       # temperature of the time strips
TIME_SWEEPS = [0, 500, 1000, 2500, 5000, 15000, 55000]
LABEL_W = 2.2                       # inches kept left of the snapshots for the case labels


def bond_fractions(lat, snaps):
    """Mean fraction of P's bonds that end on G, P, E over the given snapshots."""
    b0, b1 = lat.bonds[:, 0], lat.bonds[:, 1]
    out = []
    for s in snaps:
        a, b = s[b0], s[b1]
        n_p = np.count_nonzero(s == P)
        pg = np.count_nonzero(((a == P) & (b == G)) | ((a == G) & (b == P)))
        pe = np.count_nonzero(((a == P) & (b == E)) | ((a == E) & (b == P)))
        pp = np.count_nonzero((a == P) & (b == P))
        z = 3 * n_p
        out.append((pg / z, 2 * pp / z, pe / z))
    return np.mean(out, axis=0)


def second_neighbours(lat):
    """(N, 6) sites two bonds away (honeycomb: neighbours of neighbours, minus the site)."""
    nn = lat.nbr[lat.nbr].reshape(len(lat.nbr), -1)
    out = np.array([[j for j in row if j != i] for i, row in enumerate(nn)])
    assert out.shape[1] == 6 and all(len(set(r)) == 6 for r in out)
    return out


def p2_share(n2, snaps):
    """Mean share of P among the second neighbours of P sites, over the given snapshots."""
    return float(np.mean([(s[n2[s == P]] == P).mean() for s in snaps]))


def p_clusters(lat, s):
    mask = s == P
    b0, b1 = lat.bonds[:, 0], lat.bonds[:, 1]
    sel = mask[b0] & mask[b1]
    N = len(s)
    g = coo_matrix((np.ones(sel.sum()), (b0[sel], b1[sel])), shape=(N, N))
    _, labels = connected_components(g, directed=False)
    sizes = np.bincount(labels[mask])
    sizes = sizes[sizes > 0]
    return sizes.max() / mask.sum(), int(np.sum(sizes >= MIN_ISLAND))


def collect(out_dir):
    out_dir = Path(out_dir)
    ana = out_dir / "analysis"
    ana.mkdir(parents=True, exist_ok=True)
    df = an.collect(out_dir, ana / "observables.csv")
    lat = fs.build_lattice(64, 64)
    n2 = second_neighbours(lat)
    rows = []
    for _, r in df.iterrows():
        row = oc.describe_run(r)
        res = fs.load(out_dir / "runs" / f"{r.run_id}.npz")
        p = res["params"]
        meas = res["snapshots"][res["snapshot_sweeps"] > p["equil_sweeps"]]
        qG, qP, qE = bond_fractions(lat, meas)
        case = ic.case_of(p["V_GP"], p["V_PP"])
        host = E if case == 4 else G
        x = np.bincount(res["final_state"], minlength=3) / len(res["final_state"])
        largest, n_isl = p_clusters(lat, res["final_state"])
        row.update(case=case, replica=int(r.replica), equilibrated=bool(abs(r.drift_z_energy) <= 3),
                   q_G=qG, q_P=qP, q_E=qE, pp_vs_random=qP / (x[P] / (x[P] + x[host])),
                   p2_vs_random=p2_share(n2, meas) / (x[P] / (x[P] + x[host])),
                   p_cluster=largest, p_islands=n_isl,
                   sk_norm_G=r.sk_norm_G, sk_norm_E=r.sk_norm_E, cluster_G=r.cluster_G,
                   cluster_E=r.cluster_E, equil_sweeps=int(p["equil_sweeps"]))
        rows.append(row)
    out = pd.DataFrame(rows).sort_values(["case", "T", "replica"]).reset_index(drop=True)
    out.to_csv(ana / "island_runs.csv", index=False)
    return out


def _draw(ax, s):
    an._state_image(ax, s, 64, 64, style="triangles")


def overview(out_dir, runs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out_dir = Path(out_dir)
    Ts = sorted(runs["T"].unique())
    reps = sorted(runs.replica.unique())
    ncol = len(Ts) * len(reps)
    w = 0.95
    fig, axes = plt.subplots(4, ncol, figsize=(LABEL_W + ncol * w, 0.6 + 4 * (w * oc.SNAP_ASPECT + 0.55)),
                             squeeze=False)
    fig.subplots_adjust(left=(LABEL_W - 0.1) / (LABEL_W + ncol * w), right=0.995, top=0.93, bottom=0.01,
                        wspace=0.06, hspace=0.45)
    for i, case in enumerate(sorted(ic.CASES)):
        eps_GP, eps_PE, order, want = ic.CASES[case]
        for j, (T, rep) in enumerate([(T, rep) for T in Ts for rep in reps]):
            ax = axes[i, j]
            q = runs[(runs.case == case) & (abs(runs["T"] - T) < 1e-9) & (runs.replica == rep)]
            if q.empty:
                ax.set_axis_off()
                continue
            q = q.iloc[0]
            res = fs.load(out_dir / "runs" / f"{q.run_id}.npz")
            _draw(ax, res["final_state"])
            flag = "" if q.equilibrated else " ✱"
            ax.set_title(f"T {T:g}{flag}\nq_E {q.q_E:.2f}  q_G {q.q_G:.2f}", fontsize=6.5, pad=2)
        axes[i, 0].text(-0.12, 0.5, f"Case {case}\n{order}\n{want}\n"
                        f"ε_GP {eps_GP:g}, ε_PE {eps_PE:g}", transform=axes[i, 0].transAxes,
                        ha="right", va="center", fontsize=7)
    fig.suptitle("Luc's island cases: G 45%, E 45%, P 10%; canonical, 64×64 honeycomb, "
                 "45k + 10k sweeps; final states, three replicas per temperature "
                 "(✱ = drift |z| > 3)", fontsize=8.5)
    path = out_dir / "analysis" / "island_overview.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def time_strips(out_dir, runs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out_dir = Path(out_dir)
    n = len(TIME_SWEEPS)
    w = 1.0
    fig, axes = plt.subplots(4, n, figsize=(LABEL_W + n * w, 0.5 + 4 * (w * oc.SNAP_ASPECT + 0.35)),
                             squeeze=False)
    fig.subplots_adjust(left=(LABEL_W - 0.1) / (LABEL_W + n * w), right=0.995, top=0.93, bottom=0.01,
                        wspace=0.06, hspace=0.3)
    for i, case in enumerate(sorted(ic.CASES)):
        q = runs[(runs.case == case) & (abs(runs["T"] - TIME_T) < 1e-9) & (runs.replica == 0)].iloc[0]
        res = fs.load(out_dir / "runs" / f"{q.run_id}.npz")
        sw = list(res["snapshot_sweeps"])
        for j, t in enumerate(TIME_SWEEPS):
            ax = axes[i, j]
            _draw(ax, res["snapshots"][sw.index(t)])
            if i == 0:
                ax.set_title(f"sweep {t:,}", fontsize=7, pad=2)
        eps_GP, eps_PE, order, want = ic.CASES[case]
        axes[i, 0].text(-0.12, 0.5, f"Case {case}\n{want}", transform=axes[i, 0].transAxes,
                        ha="right", va="center", fontsize=7)
    fig.suptitle(f"One run per case through time, T = {TIME_T:g} (replica 0)", fontsize=8.5)
    path = out_dir / "analysis" / "island_time.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def main(out_dir):
    runs = collect(out_dir)
    cols = ["case", "T", "replica", "equilibrated", "drift_z", "detail", "borderline",
            "A_star_G", "A_star_P", "A_star_E", "rho_GP", "rho_GE", "rho_PE",
            "q_G", "q_P", "q_E", "pp_vs_random", "p2_vs_random", "p_cluster", "p_islands", "alt_P"]
    with pd.option_context("display.width", 250, "display.max_columns", 40,
                           "display.float_format", "{:.3f}".format):
        print(runs[cols].to_string(index=False))
    print(overview(out_dir, runs))
    print(time_strips(out_dir, runs))
