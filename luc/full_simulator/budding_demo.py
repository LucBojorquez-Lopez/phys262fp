"""
Budding demonstration (Luc, 2026-12-08). DEMONSTRATION ONLY -- see the caveats at the bottom.

    python budding_demo.py OUT_DIR [--sweeps 6000] [--seed 1] [--no-budding]

The idea (Luc's, with the corrections in luc/claude-mem/paper_notes_2026-12-08.md): an assembling
island on a membrane carries curvature, so as it grows it wraps towards a closed shell. Here that
is done parametrically: the lattice stays flat, and each connected island is *interpreted* as a
spherical cap whose area is the island's area.

Geometry. One site = one assembly unit on the triangular array it really forms.
A complete shell is N_SHELL sites, so an island of n sites covers a fraction f = n / N_SHELL of
the sphere and subtends a solid angle 4*pi*f. The cap angle follows from cos(theta) = 1 - 2f, and
the rim of the cap has length

    L(n) = 2*pi*R0*sin(theta) = 4*pi*R0*sqrt(f*(1-f)),     R0 = sqrt(N_SHELL*sqrt(3)/(8*pi))

in units of the lattice spacing. L rises like sqrt(n) while the island is small (where it reduces
exactly to the circumference of a flat disc of the same area -- checked in rim_length), is largest
at half coverage, and falls back to zero as the shell closes. So the free energy of an island,

    F(n) = -dmu * n + sigma * L(n),

has its maximum near half coverage: THAT is the budding barrier. The bending term is deliberately
absent from F: for a cap held at its preferred radius the Helfrich energy is (kappa/2)*(2/R0)^2*A,
which is LINEAR in the area and therefore only shifts dmu. It cannot by itself make a barrier.
(A quadratic cost appears only for the *mismatch* between the curvature a patch adopts and the one
it prefers, which this demonstration does not model.)

Budding rule: once an island passes F_BUD coverage it is released -- its sites are emptied and the
event is recorded. Structural work reports that the assembled layer covers only about 40-67% of
the sphere and keeps a permanent gap, which brackets the half-coverage default used here.

Species: G and P with P held near 1:20 of G by a fixed difference of site energies (grand
canonical, so islands grow from a reservoir, with the ratio set externally rather than by
equilibrium). Interaction ordering |V_GG| > |V_GP| > |V_PP| is the ordering Luc supplied.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import full_simulator as fs

# ---- parameters (all reversible; see the module docstring for where they come from) ----------
N_SHELL = 690           # sites in one complete closed shell (4*pi*R0^2 / area per unit)
F_BUD = 0.50            # coverage at which an island is released; data bracket 0.40-0.67
T_DEMO = 0.60           # about 0.66 of the triangular-lattice T_c = 0.910 |eps|
V_GP_DEMO = -0.64       # supplied ordering: |V_GG| > |V_GP| > |V_PP|
V_PP_DEMO = -0.45
H_G = 2.70              # site energy of G; coexistence is near 3, so this is a mild supersaturation
P_FRACTION = 1 / 20     # target P:G ratio, imposed as h_P - h_G = T*ln(1/P_FRACTION)
N_ROWS = N_COLS = 64    # 4096 sites, about six shells' worth
CHUNK = 10              # sweeps between budding checks; islands grow fast, so this must be short
                        # or they overshoot F_BUD before being caught
R0 = float(np.sqrt(N_SHELL * np.sqrt(3) / (8 * np.pi)))     # shell radius, in lattice spacings


def rim_length(n, n_shell=N_SHELL):
    """Rim of the spherical cap of area n, in lattice spacings. Reduces to the circumference of a
    flat disc of the same area when n << n_shell."""
    f = np.clip(np.asarray(n, float) / n_shell, 0.0, 1.0)
    return 4 * np.pi * R0 * np.sqrt(f * (1 - f))


def free_energy(n, dmu, sigma, n_shell=N_SHELL):
    """F(n) = -dmu*n + sigma*L(n). The bending term is linear in n and is absorbed into dmu."""
    return -dmu * np.asarray(n, float) + sigma * rim_length(n, n_shell)


def label_islands(s, bonds):
    """Connected components of the occupied (non-empty) sites. Returns (labels, sizes); labels is
    -1 on empty sites."""
    dense = s != fs.E
    keep = dense[bonds[:, 0]] & dense[bonds[:, 1]]
    g = coo_matrix((np.ones(keep.sum(), np.int8), (bonds[keep, 0], bonds[keep, 1])),
                   shape=(s.size, s.size))
    lab = connected_components(g, directed=False)[1]
    lab = np.where(dense, lab, -1)
    sizes = np.bincount(lab[dense], minlength=lab.max() + 1) if dense.any() else np.zeros(0, int)
    return lab, sizes


def measure_line_tension(s, bonds, V, min_size=50):
    """Energy per unit rim length, in units of |V_GG|, measured on the islands big enough to be
    caps. An island of n sites has 3n - B_rim/2 internal bonds (check: an isolated site has
    B_rim = 6 and 3 - 3 = 0), so it is missing B_rim/2 bonds relative to the bulk -- each rim bond
    counts as HALF a missing bond. The rim length is the cap value L(n), so the result already
    carries the roughness of the real edge: a smooth close-packed edge has 2 rim bonds per lattice
    spacing and therefore sigma = |V_GG|, while a rough one gives more.
    This is an ENERGY per length. The free energy per length that belongs in F(n) is lower,
    because a rough rim also carries entropy; at T = 0.66 T_c that correction is not small."""
    lab, sizes = label_islands(s, bonds)
    big = sizes >= min_size
    a, b = s[bonds[:, 0]], s[bonds[:, 1]]
    edge = (a == fs.E) != (b == fs.E)
    if not edge.any() or not big.any():
        return float("nan")
    occ_site = np.where(a[edge] == fs.E, bonds[edge, 1], bonds[edge, 0])
    keep = big[lab[occ_site]]
    if not keep.any():
        return float("nan")
    sp = s[occ_site[keep]]
    missing = -V[sp, sp].sum() / 2.0                            # B_rim/2 unmade bonds
    return float(missing / rim_length(sizes[big]).sum())


def run(out_dir, sweeps, seed, budding=True, verbose=True):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    h_P = H_G + T_DEMO * np.log(1 / P_FRACTION)
    p = fs.Params(n_rows=N_ROWS, n_cols=N_COLS, lattice="triangular", ensemble="grand_canonical",
                  V_GP=V_GP_DEMO, V_PP=V_PP_DEMO, h_G=H_G, h_P=h_P, T=T_DEMO,
                  p_flip=0.4, p_local_swap=0.6, p_nonlocal_swap=0.0,
                  x_G=0.0, x_P=0.0, equil_sweeps=0, measure_sweeps=sweeps,
                  sample_every=10, snapshot_every=CHUNK, check_every=CHUNK, box=8, seed=seed)
    fs.validate(p)
    lat = fs.build_lattice(p.n_rows, p.n_cols, p.lattice)
    V, h = fs.energy_tables(p)
    ptr, idx = fs.swap_partner_table(lat.nbr, p.swap_d_min, p.swap_d_max)
    rng = np.random.default_rng(seed)
    s = fs.initial_state(p, rng)                      # starts empty: x_G = x_P = 0
    fs.seed_numba(seed)
    counts = np.bincount(s, minlength=3).astype(np.int64)
    acc = np.zeros((3, 3), np.int64)
    beta = 1.0 / p.T

    hist, buds, snaps, snap_sweeps = [], [], [], []
    n_chunks = sweeps // CHUNK
    for k in range(n_chunks):
        fs.mc_sweeps(s, lat.nbr, ptr, idx, V, h, beta, p.p_flip, p.p_local_swap, CHUNK, counts, acc)
        sweep = (k + 1) * CHUNK
        lab, sizes = label_islands(s, lat.bonds)
        released = []
        if budding and sizes.size:
            for c in np.nonzero(sizes >= F_BUD * N_SHELL)[0]:
                m = lab == c
                nG = int((s[m] == fs.G).sum())
                nP = int((s[m] == fs.P).sum())
                released.append(dict(sweep=sweep, n=int(sizes[c]), n_G=nG, n_P=nP,
                                     coverage=float(sizes[c] / N_SHELL),
                                     x_P=nP / max(1, nG + nP)))
                s[m] = fs.E                            # release the bud
            if released:
                counts[:] = np.bincount(s, minlength=3)
                buds += released
        occupied = int((s != fs.E).sum())
        after = label_islands(s, lat.bonds)[1] if released else sizes
        hist.append(dict(sweep=sweep, occupied=occupied,
                         n_P=int((s == fs.P).sum()), n_G=int((s == fs.G).sum()),
                         largest=int(after.max()) if after.size else 0,          # after release
                         largest_before=int(sizes.max()) if sizes.size else 0,
                         n_islands=int((after >= 5).sum()), released=len(released)))
        if k % max(1, n_chunks // 8) == 0 or k == n_chunks - 1:
            snaps.append(s.copy())
            snap_sweeps.append(sweep)
        if verbose and (k + 1) % max(1, n_chunks // 5) == 0:
            print(f"  sweep {sweep:6d}: occupied {occupied:5d}, largest {hist[-1]['largest']:4d} "
                  f"({hist[-1]['largest'] / N_SHELL:.2f} shell), buds so far {len(buds)}", flush=True)

    sigma = measure_line_tension(s, lat.bonds, V)
    res = dict(params=fs.asdict(p), budding=budding, N_SHELL=N_SHELL, F_BUD=F_BUD, R0=R0,
               sigma_measured=sigma, history=hist, buds=buds, snapshot_sweeps=snap_sweeps)
    tag = "budding" if budding else "control"
    (out / f"{tag}.json").write_text(json.dumps(res))
    np.save(out / f"{tag}_snapshots.npy", np.array(snaps, dtype=np.int8))
    if verbose:
        print(f"{tag}: {len(buds)} buds released; measured line tension {sigma:.3f} per spacing; "
              f"R0 = {R0:.2f} spacings")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--sweeps", type=int, default=6000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--no-budding", action="store_true", help="control run: never release a bud")
    args = ap.parse_args()
    run(args.out_dir, args.sweeps, args.seed, budding=not args.no_budding)


if __name__ == "__main__":
    main()

# ---- WHAT THIS DEMONSTRATION DOES NOT DO ------------------------------------------------------
# 1. Curvature does not feed back into the Monte Carlo moves. The lattice gas runs flat and the
#    cap is an interpretation applied between chunks, so an island feels no force from its own
#    curvature. Fixing this needs a per-site field updated each sweep from the island sizes.
# 2. No membrane. kappa never appears: as argued above the bending term for a cap at its preferred
#    radius is linear in area, so it only shifts dmu. A real treatment needs the curvature a patch
#    adopts as a degree of freedom (a height field), which is the next tier of model.
# 3. No fission. Releasing a bud by emptying its sites skips the neck closure entirely. That step
#    is a change of topology (the Gaussian-curvature term) and is outside any flat-lattice model.
# 4. The species ratio is only imposed in the dilute limit; inside an island P is further
#    disfavoured because it binds more weakly, which is a result rather than an input.
# 5. Single seed, single parameter point. Nothing here is a parameter scan or a converged average.
