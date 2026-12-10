"""
Test of Luc's mean-field equations for the sublattice fields f_+ and f_-
(statmech_final_proj.pdf, 2026-12-09), and a measurement of C. Catalog Agent.

    python meanfield_check.py OUT_DIR                     # run every point (one core), analyse
    python meanfield_check.py OUT_DIR --analyse           # tables and figures from saved runs
    python meanfield_check.py OUT_DIR --sets case2 --betas 0 0.2 --sweeps-scale 0.1   # a pilot

THE QUESTION. The pdf linearises local-swap (Kawasaki) dynamics at high temperature and closes
the averages with  <d d^T V mu_j> ~ (<d><d>^T + C) V <mu_j>,  d = mu_k - mu_k' the difference
across a bond and C its covariance. It predicts how the sublattice imbalance f_- = f_A - f_B
and the composition f_+ = f_A + f_B relax. Both relaxations can be measured, so the equations
can be tested and C read off.

HOW. In equilibrium a mode's fluctuations decay, on average, as a small imposed deviation
would (Onsager regression). Each point equilibrates a 64 x 64 honeycomb at (V, T, x) with
local + nonlocal swaps (the engine's kernel), then runs local swaps only (the kernel here) and
records
  "opt" runs: f_- at q = 0, every N // 20 proposals (~1/20 sweep; heat bath and Metropolis);
  "ac" runs:  the composition wave along x with index m = 4 and 8, every 1/2 sweep, and the
              species pair of every bond (heat bath only).
A mode y (a 3-vector whose entries sum to 0, written in the basis W below) obeys
dy/dt = -M y; M comes from R(l) = <y(t+l) y(t)^T> as M = -logm(R(l) R(0)^-1) / l.

CONVENTIONS (the pdf's, mapped onto the engine's)
  Species order G, P, E = 0, 1, 2; mu_i is the one-hot vector of site i.
  The pdf's H = -1/2 sum_ij mu_i^T V mu_j: its V is MINUS the engine's V (engine: a bond costs
  V_ab, V_GG = -1, bonds touching E cost 0). Below, V means the pdf's V.
  Sublattice A = sites with r + c even (neighbours at (0, 1) and (+-sqrt3/2, -1/2): the pdf's
  delta^A); B = r + c odd.
  The pdf's rate (1/2tau)[1 - tanh(beta dH/2)] is heat-bath exchange: rule "glauber" accepts a
  proposed swap with probability 1/(1 + e^{beta dH}). A proposal is a random site and one of
  its 3 neighbours, N proposals per sweep, so a bond swaps at rate 1/3 per sweep at beta = 0:
  tau = 3 sweeps (1/tau = a bond's swap rate at beta = 0). The engine's rule, "metropolis"
  (min(1, e^{-beta dH})), has tau = 1.5 sweeps and differs from heat bath at first order in beta.

PREDICTIONS, linear in the deviation from a uniform state x and first order in beta. For a mode
whose adjacency eigenvalue is alpha (alpha = -3 for f_- at q = 0; alpha = 1 + 2 cos(2 pi m /
n_rows) for the composition wave along x):
  "exact O(beta)"  M = (3 - alpha)/tau [I - (beta/2)(alpha + 1) C V]
                   f_-:  (6/tau) [I + beta C V];   long waves:  (3a^2/4) q^2/tau [I - 2 beta C V]
                   What the pdf's steps give once (i) the neighbours of an A site are taken on
                   B (page 4 uses f_A for them) and (ii) dH leaves out the swapping pair's own
                   bond (it keeps the same two species, so it cannot change).
  "partner kept"   (ii) undone: M = (3 - alpha)/tau [I - (beta/2) alpha C V]; f_-: 1.5 beta C V.
  "as written"     the pdf's final equations: no linear beta term in either mode.
  C0 = 2 (diag(x) - x x^T) is C with the intersite covariance dropped (the pdf's own step) and
  makes "exact O(beta)" exact at first order in beta. C(T) is C measured in the run:
  C = sum_{a<b} q_ab (e_a - e_b)(e_a - e_b)^T, q_ab = the fraction of bonds joining a and b.
  "mean field, exact rate" (f_- only): the same closure without linearising the rate in beta,
  by enumerating the six sites a swap's dH depends on; it also covers Metropolis.
"""
import argparse
import hashlib
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import full_simulator as fs  # noqa: E402
import island_cases as ic  # noqa: E402

delta_swap = fs.delta_swap   # module-level name, so the jitted kernel below can call it

# The parameter sets: Luc's four island cases at their composition (G 45%, P 10%, E 45%), and
# case 2 at equal amounts, where C0 is a multiple of the projector P = I - 11^T/3.
SETS = {
    "case1": (1, (0.45, 0.10)),
    "case2": (2, (0.45, 0.10)),
    "case3": (3, (0.45, 0.10)),
    "case4": (4, (0.45, 0.10)),
    "case2_equal": (2, (1 / 3, 1 / 3)),
}
BETAS = [0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0]
N_ROWS = N_COLS = 64
EQUIL_SWEEPS = 2000            # engine kernel, local + nonlocal swaps, Metropolis
OPT_SWEEPS, OPT_PER_SWEEP, OPT_LAGS = 30000, 20, 40
AC_SWEEPS, AC_PER_SWEEP, AC_LAGS = 40000, 2, 160
AC_M = (4, 8)
N_BLOCKS = 20
TAU = {"glauber": 3.0, "metropolis": 1.5}       # sweeps
RUNS = (("opt", "glauber"), ("opt", "metropolis"), ("ac", "glauber"))

# Orthonormal basis of the plane of 3-vectors whose entries sum to 0 (every f_-, every
# composition wave and the range of C lie in it): G vs E, and P vs G + E.
W = np.array([[1.0, 0.0, -1.0], [1.0, -2.0, 1.0]]).T
W /= np.linalg.norm(W, axis=0)


# =============================================================================
# 1. KERNEL (numba)
# =============================================================================

@njit(cache=True)
def local_swap_block(s, nbr, part_ptr, part_idx, V, beta, glauber, n_attempts, sub, nA, K,
                     ph_c, ph_s, F):
    """n_attempts local-swap proposals, as in fs.mc_sweeps with p_flip = 0, p_local = 1 (the
    same random draws in the same order, so a Metropolis run is identical to the engine's).
    glauber: accept with 1/(1 + e^{beta dE}) instead of min(1, e^{-beta dE}).
    Updated in place: nA[c] = sites of state c on sublattice A (sub == 0); K[a, b] = bonds with
    states (a, b), each bond counted in both orders; F[m, X, 0/1, c] = sum of cos/sin(q_m . r)
    over the sites of sublattice X in state c."""
    N = s.shape[0]
    z = nbr.shape[1]
    n_q = ph_c.shape[0]
    n_acc = 0
    for _ in range(n_attempts):
        u = np.random.random()            # the engine's move-type draw (always "local" here)
        i = np.random.randint(0, N)
        j = part_idx[part_ptr[i] + np.random.randint(0, part_ptr[i + 1] - part_ptr[i])]
        a = s[i]
        b = s[j]
        if a == b or u < 0.0:
            continue
        dE = delta_swap(i, j, s, nbr, V)
        if glauber:
            if not np.random.random() < 1.0 / (1.0 + np.exp(beta * dE)):
                continue
        elif not (dE <= 0.0 or np.random.random() < np.exp(-beta * dE)):
            continue
        for k in range(z):                # bonds of i (but not i-j) go a -> b, of j go b -> a
            m = nbr[i, k]
            if m != j:
                c = s[m]
                K[a, c] -= 1
                K[c, a] -= 1
                K[b, c] += 1
                K[c, b] += 1
            m = nbr[j, k]
            if m != i:
                c = s[m]
                K[b, c] -= 1
                K[c, b] -= 1
                K[a, c] += 1
                K[c, a] += 1
        s[i] = b
        s[j] = a
        n_acc += 1
        if sub[i] == 0:
            nA[a] -= 1
            nA[b] += 1
        if sub[j] == 0:
            nA[b] -= 1
            nA[a] += 1
        for q in range(n_q):
            F[q, sub[i], 0, a] -= ph_c[q, i]
            F[q, sub[i], 0, b] += ph_c[q, i]
            F[q, sub[i], 1, a] -= ph_s[q, i]
            F[q, sub[i], 1, b] += ph_s[q, i]
            F[q, sub[j], 0, b] -= ph_c[q, j]
            F[q, sub[j], 0, a] += ph_c[q, j]
            F[q, sub[j], 1, b] -= ph_s[q, j]
            F[q, sub[j], 1, a] += ph_s[q, j]
    return n_acc


@njit(cache=True)
def run_recorded(s, nbr, part_ptr, part_idx, V, beta, glauber, block, sub, nA, K, ph_c, ph_s, F,
                 rec_nA, rec_K, rec_F):
    """rec_nA.shape[0] blocks of `block` proposals; after each, store nA (and K, F when their
    record arrays have that many rows). Returns the number of accepted swaps."""
    n_rec = rec_nA.shape[0]
    n_acc = 0
    for r in range(n_rec):
        n_acc += local_swap_block(s, nbr, part_ptr, part_idx, V, beta, glauber, block, sub, nA,
                                  K, ph_c, ph_s, F)
        rec_nA[r, :] = nA
        if rec_K.shape[0] == n_rec:
            rec_K[r] = K
        if rec_F.shape[0] == n_rec:
            rec_F[r] = F
    return n_acc


# =============================================================================
# 2. GEOMETRY AND BOOKKEEPING
# =============================================================================

def geometry(n_rows, n_cols, ms):
    """Lattice, nearest-neighbour partner table, sublattice of each site, and cos/sin of q.r
    for the waves along x with index m (q.r = 2 pi m r / n_rows; x = r sqrt3/2)."""
    lat = fs.build_lattice(n_rows, n_cols)
    part_ptr, part_idx = fs.swap_partner_table(lat.nbr, 1, 1)
    r, c = np.divmod(np.arange(n_rows * n_cols), n_cols)
    sub = ((r + c) % 2).astype(np.int64)
    theta = 2 * np.pi * np.outer(np.asarray(ms, float), r) / n_rows
    return lat, part_ptr, part_idx, sub, np.cos(theta), np.sin(theta)


def tallies(s, lat, sub, ph_c, ph_s):
    """nA, K, F of local_swap_block, from scratch."""
    nA = np.bincount(s[sub == 0], minlength=3).astype(np.int64)
    K = np.zeros((3, 3), np.int64)
    a, b = s[lat.bonds[:, 0]], s[lat.bonds[:, 1]]
    np.add.at(K, (a, b), 1)
    np.add.at(K, (b, a), 1)
    F = np.zeros((ph_c.shape[0], 2, 2, 3))
    for X in (0, 1):
        for c in range(3):
            mask = (sub == X) & (s == c)
            F[:, X, 0, c] = ph_c[:, mask].sum(axis=1)
            F[:, X, 1, c] = ph_s[:, mask].sum(axis=1)
    return nA, K, F


def C_from_pairs(K):
    """C = sum_{a<b} q_ab (e_a - e_b)(e_a - e_b)^T from bond counts K (each bond in both
    orders): the Laplacian of K divided by the number of bonds."""
    K = np.asarray(K, float)
    n_bonds = K.sum() / 2
    return (np.diag(K.sum(axis=1)) - K) / n_bonds


def C0(x):
    """C with the intersite covariance dropped, uniform composition x: 2 (diag x - x x^T)."""
    x = np.asarray(x, float)
    return 2 * (np.diag(x) - np.outer(x, x))


def couplings(name):
    """(the pdf's V = -engine V as a 3x3 array, engine Params) for a parameter set."""
    case, (x_G, x_P) = SETS[name]
    V_GP, V_PP = ic.engine_couplings(*ic.CASES[case][:2])
    p = fs.Params(ensemble="canonical", p_flip=0.0, p_local_swap=0.5, p_nonlocal_swap=0.5,
                  x_G=x_G, x_P=x_P, V_GP=V_GP, V_PP=V_PP, n_rows=N_ROWS, n_cols=N_COLS)
    V_engine, _ = fs.energy_tables(p)
    return -V_engine, p


def alpha_of(m, n_rows=N_ROWS):
    """Adjacency eigenvalue of the acoustic branch for the wave along x with index m."""
    return 1 + 2 * np.cos(2 * np.pi * m / n_rows)


def derive_seed(name, beta):
    h = hashlib.sha256(f"meanfield|{name}|{beta:.6g}".encode()).hexdigest()
    return int(h[:8], 16) % (2 ** 31 - 1)


# =============================================================================
# 3. RUNS
# =============================================================================

def corr_blocks(y, n_lags, n_blocks):
    """y: (n, k, d), k independent copies of a d-vector series. Returns (n_blocks, n_lags + 1,
    d, d): R_b(l) = mean over t and copies of y[t + l] y[t]^T inside block b."""
    n = y.shape[0] // n_blocks * n_blocks
    yb = y[:n].reshape(n_blocks, -1, *y.shape[1:])
    m = yb.shape[1]
    out = np.empty((n_blocks, n_lags + 1, y.shape[2], y.shape[2]))
    for lag in range(n_lags + 1):
        out[:, lag] = (np.einsum("btki,btkj->bij", yb[:, lag:], yb[:, :m - lag])
                       / ((m - lag) * y.shape[1]))
    return out


def run_point(name, beta, out_dir, scale=1.0, verbose=True):
    """Equilibrate one (set, beta) and do the three measurement runs; save one .npz."""
    path = Path(out_dir) / "runs" / f"{name}_b{beta:.3f}.npz"
    if path.exists():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    V_pdf, p = couplings(name)
    V_engine = -V_pdf
    lat, part_ptr, part_idx, sub, ph_c, ph_s = geometry(p.n_rows, p.n_cols, AC_M)
    N = p.n_rows * p.n_cols
    N_A = int((sub == 0).sum())
    seed = derive_seed(name, beta)
    s = fs.initial_state(p, np.random.default_rng(seed))
    fs.seed_numba(seed)
    counts = np.bincount(s, minlength=3).astype(np.int64)
    acc = np.zeros((3, 3), np.int64)
    t0 = time.time()
    fs.mc_sweeps(s, lat.nbr, part_ptr, part_idx, V_engine, np.zeros(3), beta, 0.0, 0.5,
                 EQUIL_SWEEPS, counts, acc)
    x = counts / N
    out = {"meta": None}
    meta = {"set": name, "case": SETS[name][0], "x": x.tolist(), "beta": beta,
            "V_pdf": V_pdf.tolist(), "n_rows": p.n_rows, "n_cols": p.n_cols, "seed": seed,
            "equil_sweeps": EQUIL_SWEEPS, "ac_m": list(AC_M), "n_blocks": N_BLOCKS, "runs": {}}
    for kind, rule in RUNS:
        sweeps = max(N_BLOCKS * 10, int(round((OPT_SWEEPS if kind == "opt" else AC_SWEEPS) * scale)))
        per = OPT_PER_SWEEP if kind == "opt" else AC_PER_SWEEP
        n_rec, block = sweeps * per, N // per
        pc, ps = (ph_c, ph_s) if kind == "ac" else (ph_c[:0], ph_s[:0])
        nA, K, F = tallies(s, lat, sub, pc, ps)
        rec_nA = np.empty((n_rec, 3), np.int64)
        rec_K = np.empty((n_rec if kind == "ac" else 0, 3, 3), np.int64)
        rec_F = np.empty((n_rec if kind == "ac" else 0, pc.shape[0], 2, 2, 3))
        t1 = time.time()
        n_acc = run_recorded(s, lat.nbr, part_ptr, part_idx, V_engine, beta, rule == "glauber",
                             block, sub, nA, K, pc, ps, F, rec_nA, rec_K, rec_F)
        nA2, K2, F2 = tallies(s, lat, sub, pc, ps)
        if not (np.array_equal(nA, nA2) and np.array_equal(K, K2) and np.allclose(F, F2)):
            raise RuntimeError(f"{name} beta {beta} {kind}/{rule}: bookkeeping drifted")
        if not np.array_equal(np.bincount(s, minlength=3), counts):
            raise RuntimeError("the amounts changed")
        fA = rec_nA / N_A
        fB = (counts - rec_nA) / (N - N_A)
        key = f"{kind}_{rule}"
        if kind == "opt":
            y = ((fA - fB) @ W)[:, None, :]
            out[f"R_{key}"] = corr_blocks(y - y.mean(axis=0), OPT_LAGS, N_BLOCKS)
            out[f"fminus_mean_{key}"] = (fA - fB).mean(axis=0)
        else:
            for q, m in enumerate(AC_M):
                wave = rec_F[:, q, 0] + rec_F[:, q, 1]             # (n, cos/sin, species)
                y = (wave @ W) / (N / 2)
                out[f"R_{key}_m{m}"] = corr_blocks(y - y.mean(axis=0), AC_LAGS, N_BLOCKS)
            nb = n_rec // N_BLOCKS * N_BLOCKS
            out["K_blocks"] = rec_K[:nb].reshape(N_BLOCKS, -1, 3, 3).mean(axis=1)
        meta["runs"][key] = {"sweeps": sweeps, "records_per_sweep": per,
                             "accept_per_proposal": n_acc / (n_rec * block),
                             "seconds": round(time.time() - t1, 1)}
    meta["seconds"] = round(time.time() - t0, 1)
    out["meta"] = json.dumps(meta)
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, **out)
    tmp.rename(path)
    if verbose:
        print(f"{name:12s} beta {beta:5.3f}: {meta['seconds']:6.1f} s  "
              + "  ".join(f"{k} acc {v['accept_per_proposal']:.3f}" for k, v in meta["runs"].items()),
              flush=True)
    return path


# =============================================================================
# 4. THEORY
# =============================================================================

def drift_A(fA, fB, V_engine, beta, rule):
    """tau d f_A / dt for uniform sublattice compositions fA, fB under the independent-site
    closure, with the exact rate (omega(0) = 1). Enumerates the swapping pair (a on A, b on B),
    the other two neighbours of the A site (on B) and of the B site (on A)."""
    cfg = np.array(list(itertools.product(range(3), repeat=4)))        # c1, c2 | d1, d2
    pr = fB[cfg[:, 0]] * fB[cfg[:, 1]] * fA[cfg[:, 2]] * fA[cfg[:, 3]]
    out = np.zeros(3)
    for a, b in itertools.permutations(range(3), 2):
        dE = (V_engine[b, cfg[:, 0]] - V_engine[a, cfg[:, 0]] + V_engine[b, cfg[:, 1]]
              - V_engine[a, cfg[:, 1]] + V_engine[a, cfg[:, 2]] - V_engine[b, cfg[:, 2]]
              + V_engine[a, cfg[:, 3]] - V_engine[b, cfg[:, 3]])
        if rule == "glauber":
            w = 2.0 / (1.0 + np.exp(np.clip(beta * dE, -700, 700)))
        else:
            w = np.minimum(1.0, np.exp(np.clip(-beta * dE, -700, 700)))
        out[b] += 3 * fA[a] * fB[b] * (pr @ w)
        out[a] -= 3 * fA[a] * fB[b] * (pr @ w)
    return out


def M_meanfield(x, V_pdf, beta, rule, h=1e-6):
    """Rate matrix of f_- at q = 0 (basis W, per sweep): independent sites, exact rate."""
    M = np.zeros((2, 2))
    for k in range(2):
        u = W[:, k] * h
        g = [2 * drift_A(x + sgn * u / 2, x - sgn * u / 2, -V_pdf, beta, rule) for sgn in (1, -1)]
        M[:, k] = -(W.T @ (g[0] - g[1])) / (2 * h)
    return M / TAU[rule]


def M_theory(C, V_pdf, beta, alpha, variant, rule="glauber"):
    """Rate matrix (basis W, per sweep) of the mode with adjacency eigenvalue alpha."""
    CV = W.T @ C @ V_pdf @ W
    shift = {"exact": 1.0, "partner": 0.0}.get(variant)
    lam0 = (3 - alpha) / TAU[rule]
    if variant == "written":
        return lam0 * np.eye(2)
    return lam0 * (np.eye(2) - 0.5 * beta * (alpha + shift) * CV)


# =============================================================================
# 5. ANALYSIS
# =============================================================================

def rate_matrix(R, lag, dt):
    import warnings
    from scipy.linalg import logm
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="logm result may be inaccurate")
        return -np.real(logm(R[lag] @ np.linalg.inv(R[0]))) / (lag * dt)


def lag_for(rate0, dt):
    """Lag (in records) at which the beta = 0 decay has reached e^-0.5."""
    return max(1, int(round(0.5 / (rate0 * dt))))


def eigs(M):
    return np.sort(np.real(np.linalg.eigvals(M)))


def analyse(out_dir):
    out_dir = Path(out_dir)
    rows = []
    for f in sorted((out_dir / "runs").glob("*.npz")):
        if f.name.endswith(".tmp.npz"):
            continue
        d = np.load(f)
        meta = json.loads(str(d["meta"]))
        x, beta, V = np.array(meta["x"]), meta["beta"], np.array(meta["V_pdf"])
        Kb = d["K_blocks"]
        Cb = np.array([C_from_pairs(k) for k in Kb])
        C_T = C_from_pairs(Kb.mean(axis=0))
        row = {"set": meta["set"], "case": meta["case"], "beta": beta, "x": x,
               "V": V, "C_T": C_T, "C_T_se": Cb.std(axis=0, ddof=1) / np.sqrt(len(Cb)),
               "C0": C0(x)}
        modes = [("opt_glauber", -3.0, "glauber", OPT_PER_SWEEP),
                 ("opt_metropolis", -3.0, "metropolis", OPT_PER_SWEEP)]
        modes += [(f"ac_glauber_m{m}", alpha_of(m, meta["n_rows"]), "glauber", AC_PER_SWEEP)
                  for m in meta["ac_m"]]
        N = meta["n_rows"] * meta["n_cols"]
        for key, alpha, rule, per in modes:
            Rb = d[f"R_{key}"]
            dt = (N // per) / N              # a record is N // per proposals (204 of 4096 for f_-)
            lag = lag_for((3 - alpha) / TAU[rule], dt)
            M = rate_matrix(Rb.mean(axis=0), lag, dt)
            Mb = np.array([rate_matrix(r, lag, dt) for r in Rb])
            ev_b = np.array([eigs(m) for m in Mb])
            row[key] = {"alpha": alpha, "rule": rule, "lag_sweeps": lag * dt, "M": M,
                        "M_blocks": Mb,
                        "M_se": Mb.std(axis=0, ddof=1) / np.sqrt(len(Mb)), "eig": eigs(M),
                        "eig_se": ev_b.std(axis=0, ddof=1) / np.sqrt(len(Mb)),
                        "M_lags": np.array([rate_matrix(Rb.mean(axis=0), k, dt)
                                            for k in range(1, Rb.shape[1])])}
        rows.append(row)
    return rows


def kappa_fit(rows, name, key, beta_max=0.5):
    """The first-order coefficient of a mode, relative to the exact-O(beta) prediction: fit
    M/lam0 - I = kappa beta A + beta^2 B over 0 < beta <= beta_max, with A the exact-O(beta)
    matrix -(alpha + 1)/2 C0 V (in basis W) and B a free 2x2 matrix, weighting each element
    by its standard error. kappa = 1: corrected equations; 1.5 (f_-) or alpha/(alpha + 1)
    (waves): pair's own bond kept in dH; 0: the pdf as written. Returns (kappa, se, chi2/dof)."""
    recs = sorted([r for r in rows if r["set"] == name and 0 < r["beta"] <= beta_max + 1e-9],
                  key=lambda r: r["beta"])
    X, y, w = [], [], []
    for r in recs:
        m, b = r[key], r["beta"]
        lam0 = (3 - m["alpha"]) / TAU[m["rule"]]
        A = -0.5 * (m["alpha"] + 1) * (W.T @ r["C0"] @ r["V"] @ W)
        Y, se = m["M"] / lam0 - np.eye(2), m["M_se"] / lam0
        for i in range(2):
            for j in range(2):
                row = np.zeros(5)
                row[0], row[1 + 2 * i + j] = b * A[i, j], b * b
                X.append(row)
                y.append(Y[i, j])
                w.append(1 / se[i, j])
    X, y, w = np.array(X), np.array(y), np.array(w)
    Xw, yw = X * w[:, None], y * w
    coef = np.linalg.lstsq(Xw, yw, rcond=None)[0]
    cov = np.linalg.inv(Xw.T @ Xw)
    chi2 = float(np.sum((Xw @ coef - yw) ** 2))
    return float(coef[0]), float(np.sqrt(cov[0, 0])), chi2 / (len(y) - X.shape[1])


KAPPA_MODES = (("opt_glauber", "f₋ (q = 0)"), ("ac_glauber_m4", "wave m = 4"),
               ("ac_glauber_m8", "wave m = 8"))


def isotropic_c(M, V, beta, alpha, rule):
    """Least-squares c in M = lam0 [I - (beta/2)(alpha + 1) c P V] (the exact-O(beta) form
    with C = c P, P = I - 11^T/3); None at beta = 0."""
    if beta == 0:
        return None
    lam0 = (3 - alpha) / TAU[rule]
    X = M / lam0 - np.eye(2)
    Y = -0.5 * beta * (alpha + 1) * (W.T @ V @ W)
    return float(np.sum(X * Y) / np.sum(Y * Y))


def report(out_dir):
    """Write analysis/summary.json, table.txt and table.md, and draw the figures."""
    out_dir = Path(out_dir)
    ana = out_dir / "analysis"
    ana.mkdir(exist_ok=True)
    rows = analyse(out_dir)
    lines, summary = [], []
    for r in sorted(rows, key=lambda r: (r["set"], r["beta"])):
        CT, C0_ = r["C_T"], r["C0"]
        ev_CT = np.linalg.eigvalsh(W.T @ CT @ W)
        ev_C0 = np.linalg.eigvalsh(W.T @ C0_ @ W)
        rec = {"set": r["set"], "beta": r["beta"], "x": r["x"].round(4).tolist(),
               "c_static": float(np.trace(CT) / 2), "c0": float(np.trace(C0_) / 2),
               "c_static_se": float(np.trace(r["C_T_se"]) / 2),
               "C_T_eig": ev_CT.round(4).tolist(), "C0_eig": ev_C0.round(4).tolist(),
               "C_T": CT.round(4).tolist(), "modes": {}}
        for key in ("opt_glauber", "opt_metropolis", "ac_glauber_m4", "ac_glauber_m8"):
            m = r[key]
            a, rule, b = m["alpha"], m["rule"], r["beta"]
            th = {"exact_C0": M_theory(C0_, r["V"], b, a, "exact", rule),
                  "exact_CT": M_theory(CT, r["V"], b, a, "exact", rule),
                  "partner_C0": M_theory(C0_, r["V"], b, a, "partner", rule),
                  "written": M_theory(C0_, r["V"], b, a, "written", rule)}
            if key.startswith("opt"):
                th["meanfield_exact_rate"] = M_meanfield(r["x"], r["V"], b, rule)
            lam0 = (3 - a) / TAU[rule]
            c_dyn = c_dyn_se = None
            if rule == "glauber" and b > 0:
                c_dyn = isotropic_c(m["M"], r["V"], b, a, rule)
                cb = [isotropic_c(Mb, r["V"], b, a, rule) for Mb in m["M_blocks"]]
                c_dyn_se = float(np.std(cb, ddof=1) / np.sqrt(len(cb)))
            rec["modes"][key] = {
                "lam0": lam0, "lag_sweeps": m["lag_sweeps"],
                "eig_over_lam0": (m["eig"] / lam0).round(4).tolist(),
                "eig_se_over_lam0": (m["eig_se"] / lam0).round(4).tolist(),
                "theory_eig_over_lam0": {k: (eigs(v) / lam0).round(4).tolist() for k, v in th.items()},
                "c_dynamic": c_dyn, "c_dynamic_se": c_dyn_se,
            }
        summary.append(rec)
        o = rec["modes"]["opt_glauber"]
        lines.append(f"{rec['set']:12s} b {rec['beta']:5.2f} | c_static {rec['c_static']:.4f} "
                     f"(c0 {rec['c0']:.4f}) | f- heat bath eig/lam0 {o['eig_over_lam0']} "
                     f"+- {o['eig_se_over_lam0']}  exact_C0 {o['theory_eig_over_lam0']['exact_C0']}"
                     f"  partner {o['theory_eig_over_lam0']['partner_C0']}")
    kappas = {key: {name: {bm: kappa_fit(rows, name, key, bm) for bm in (0.3, 0.5)}
                    for name in SETS if any(r["set"] == name for r in rows)}
              for key, _ in KAPPA_MODES}
    klines = ["First-order coefficient kappa (1 = corrected equations; 1.5 for f_- or "
              "alpha/(alpha+1) for waves = pair's own bond kept; 0 = pdf as written)",
              "fit: M/lam0 - I = kappa beta A_exact + beta^2 B over 0 < beta <= beta_max"]
    for key, label in KAPPA_MODES:
        for bm in (0.3, 0.5):
            vals = [kappas[key][n][bm] for n in kappas[key]]
            wts = np.array([1 / v[1] ** 2 for v in vals])
            mean = float(np.sum(wts * [v[0] for v in vals]) / wts.sum())
            klines.append(f"{label:12s} beta_max {bm}: " + "  ".join(
                f"{n} {v[0]:.2f}±{v[1]:.2f}" for n, v in zip(kappas[key], vals))
                + f"  | weighted mean {mean:.3f} ± {1 / np.sqrt(wts.sum()):.3f}")
    (ana / "summary.json").write_text(json.dumps({"points": summary, "kappa": {
        k: {n: {str(bm): v for bm, v in d.items()} for n, d in kk.items()}
        for k, kk in kappas.items()}}, indent=1))
    (ana / "table.txt").write_text("\n".join(lines + [""] + klines) + "\n")
    (ana / "table.md").write_text(markdown_table(summary) + "\n## kappa\n\n```\n"
                                  + "\n".join(klines) + "\n```\n")
    print("\n".join(lines + [""] + klines))
    figures(rows, ana, kappas)
    return summary


def _fmt(v, se=None, nd=3):
    if v is None:
        return "-"
    return f"{v:.{nd}f}" + (f" ± {se:.{nd}f}" if se is not None else "")


def markdown_table(summary):
    """Per set and temperature: C measured two ways, and the f_- rates against the theories."""
    out = ["# Mean-field check: C and the relaxation rates", "",
           "c = tr C / 2 = the fraction of bonds joining unlike species (static, from every bond);",
           "c0 = the same with no correlations, 1 - sum x_a^2; eig C = the two eigenvalues of C in",
           "the plane of vectors summing to 0 (equal for an isotropic C = c P); c from rates = the",
           "c in C = c P that best fits the measured rate matrix with the exact-O(beta) formula.",
           "Rates: eigenvalues of the measured rate matrix of f_- (q = 0), heat bath, in units of",
           "6/tau, against: exact O(beta) with C0 | with measured C | partner kept | as written (1).",
           ""]
    for name in SETS:
        recs = [r for r in summary if r["set"] == name]
        if not recs:
            continue
        case, (x_G, x_P) = SETS[name]
        eGP, ePE = ic.CASES[case][:2]
        out += [f"## {name}: eps_GE 1, eps_GP {eGP:g}, eps_PE {ePE:g}; G:P:E = "
                f"{x_G:.3g}:{x_P:.3g}:{1 - x_G - x_P:.3g}", "",
                "| beta | T | c | c0 | eig C | c from f_- rates | c from waves m=8 "
                "| f_- rates (sim) | exact C0 | exact C(T) | partner kept |",
                "|---|---|---|---|---|---|---|---|---|---|---|"]
        for r in recs:
            o, w8 = r["modes"]["opt_glauber"], r["modes"]["ac_glauber_m8"]
            th = o["theory_eig_over_lam0"]
            T = "inf" if r["beta"] == 0 else f"{1 / r['beta']:.3g}"
            sim = ", ".join(f"{e:.3f}±{s:.3f}" for e, s in zip(o["eig_over_lam0"],
                                                               o["eig_se_over_lam0"]))
            out.append(
                f"| {r['beta']:g} | {T} | {_fmt(r['c_static'], r['c_static_se'], 4)} | "
                f"{r['c0']:.4f} | {r['C_T_eig'][0]:.3f}, {r['C_T_eig'][1]:.3f} | "
                f"{_fmt(o['c_dynamic'], o['c_dynamic_se'])} | "
                f"{_fmt(w8['c_dynamic'], w8['c_dynamic_se'])} | {sim} | "
                + " | ".join(", ".join(f"{e:.3f}" for e in th[k])
                             for k in ("exact_C0", "exact_CT", "partner_C0")) + " |")
        out.append("")
    return "\n".join(out) + "\n"


# =============================================================================
# 6. FIGURES
# =============================================================================

INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
C_SIM, C_EXACT, C_PARTNER, C_WRITTEN = "#257de0", "#f47230", "#00b894", "#9a9a9a"


def _title(name):
    case, (x_G, x_P) = SETS[name]
    eGP, ePE = ic.CASES[case][:2]
    comp = "1:1:1" if abs(x_G - 1 / 3) < 1e-9 else "45:10:45"
    return (f"case {case}, G:P:E {comp}\n"
            rf"$\varepsilon_{{GP}}$ {eGP:g}, $\varepsilon_{{PE}}$ {ePE:g}, $\varepsilon_{{GE}}$ 1")


def _style(ax):
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
    ax.tick_params(colors=INK2, labelsize=8)


def _rate_panel(ax, recs, key, curves):
    """Measured eigenvalues of a mode's rate matrix (both branches) and theory lines, all in
    units of the beta = 0 rate."""
    recs = sorted(recs, key=lambda r: r["beta"])
    m0 = recs[0][key]
    alpha, rule = m0["alpha"], m0["rule"]
    lam0 = (3 - alpha) / TAU[rule]
    x, V, C0_ = recs[0]["x"], recs[0]["V"], recs[0]["C0"]
    betas = np.array([r["beta"] for r in recs])
    bb = np.linspace(0, betas.max(), 81)
    for variant, color, ls, label in curves:
        if variant == "exact_CT":
            ys = np.array([eigs(M_theory(r["C_T"], V, r["beta"], alpha, "exact", rule))
                           for r in recs]) / lam0
            xs = betas
        elif variant == "meanfield":
            ys = np.array([eigs(M_meanfield(x, V, b, rule)) for b in bb]) / lam0
            xs = bb
        else:
            ys = np.array([eigs(M_theory(C0_, V, b, alpha, variant, rule)) for b in bb]) / lam0
            xs = bb
        for k in range(2):
            ax.plot(xs, ys[:, k], color=color, ls=ls, lw=1.6, label=label if k == 0 else None,
                    zorder=3, solid_capstyle="round")
    ev = np.array([r[key]["eig"] for r in recs]) / lam0
    se = np.array([r[key]["eig_se"] for r in recs]) / lam0
    for k in range(2):
        ax.errorbar(betas, ev[:, k], yerr=se[:, k], fmt="o", ms=5.5, color=C_SIM, mec="white",
                    mew=1.0, elinewidth=1.0, capsize=0, zorder=5,
                    label="simulation" if k == 0 else None)
    if key.startswith("opt"):          # keep the data readable; theory lines may leave the panel
        ax.set_ylim(min(0.85, ev.min() - 0.06), max(1.3, ev.max() + 0.15))
    _style(ax)


def figures(rows, ana, kappas=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8.5, "text.color": INK, "axes.labelcolor": INK2,
                         "axes.titlesize": 8.5, "axes.titlecolor": INK})
    by_set = {n: [r for r in rows if r["set"] == n] for n in SETS}
    by_set = {n: v for n, v in by_set.items() if v}
    if not by_set:
        return
    if kappas:
        fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.6), squeeze=False, sharey=True)
        names = list(by_set)
        for j, (key, label) in enumerate(KAPPA_MODES):
            ax = axes[0, j]
            alpha = by_set[names[0]][0][key]["alpha"]
            partner = 1.5 if key.startswith("opt") else alpha / (alpha + 1)
            ax.axhline(0, color=C_WRITTEN, lw=1.6, label="pdf as written")
            ax.axhline(partner, color=C_PARTNER, lw=1.6, label="pair's own bond kept in ΔH")
            ax.axhline(1, color=C_EXACT, lw=1.6, label="corrected equations")
            for off, bm, mfc in ((-0.12, 0.3, "white"), (0.12, 0.5, C_SIM)):
                k = [kappas[key][n][bm] for n in names]
                ax.errorbar(np.arange(len(names)) + off, [v[0] for v in k], yerr=[v[1] for v in k],
                            fmt="o", ms=6, color=C_SIM, mfc=mfc, mec=C_SIM if mfc == "white" else "white",
                            mew=1.2, elinewidth=1.0, capsize=0, zorder=5,
                            label=f"simulation, fit over β ≤ {bm}")
            ax.set_xticks(range(len(names)))
            ax.set_xticklabels([n.replace("_equal", "\n1:1:1").replace("case", "case ")
                                for n in names], fontsize=8)
            ax.set_title(label, loc="left")
            if j == 0:
                ax.set_ylabel("first-order coefficient κ")
            _style(ax)
        handles, labels = axes[0, 0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="lower center", ncol=5, frameon=False, fontsize=8)
        fig.suptitle("The first-order-in-β coefficient of each relaxation rate, relative to the "
                     "corrected equations (κ = 1)", x=0.01, ha="left", fontsize=9.5, color=INK)
        fig.tight_layout(rect=(0, 0.08, 1, 0.97))
        fig.savefig(ana / "meanfield_kappa.png", dpi=150)
        plt.close(fig)
    heat = [("written", C_WRITTEN, "-", "pdf as written (no linear β term)"),
            ("partner", C_PARTNER, "-", "pair's own bond kept in ΔH"),
            ("exact", C_EXACT, "-", "corrected, C = C0 (exact to first order in β)"),
            ("exact_CT", C_EXACT, "--", "corrected, C = C(T) measured"),
            ("meanfield", C_EXACT, ":", "same closure, rate not linearised in β")]
    specs = [
        ("meanfield_fminus.png", [("opt_glauber", heat)],
         "Sublattice imbalance f₋ (q = 0), heat-bath swaps: the two relaxation rates, in units of 6/τ",
         "rate / (6/τ)"),
        ("meanfield_waves.png", [("ac_glauber_m4", heat[:4]), ("ac_glauber_m8", heat[:4])],
         "Composition waves along x (m = 4 top, m = 8 bottom), heat-bath swaps: rates in units of (3 − α)/τ",
         "rate / ((3 − α)/τ)"),
        ("meanfield_metropolis.png",
         [("opt_metropolis", [heat[0], heat[2], ("meanfield", C_EXACT, ":",
                                                 "same closure with the Metropolis rate")])],
         "f₋ with the engine's Metropolis rule: the pdf's (heat-bath) coefficients do not apply; "
         "rates in units of 6/τ, τ = 1.5 sweeps",
         "rate / (6/τ)"),
    ]
    for fname, panels, title, ylabel in specs:
        n_rows_fig, n_cols_fig = len(panels), len(by_set)
        fig, axes = plt.subplots(n_rows_fig, n_cols_fig, figsize=(2.75 * n_cols_fig,
                                                                  2.55 * n_rows_fig + 1.1),
                                 squeeze=False, sharex=True)
        for i, (key, curves) in enumerate(panels):
            for j, (name, recs) in enumerate(by_set.items()):
                ax = axes[i, j]
                _rate_panel(ax, recs, key, curves)
                if i == 0:
                    ax.set_title(_title(name), loc="left")
                if j == 0:
                    ax.set_ylabel(ylabel + (f"\nm = {key[-1]}" if key.startswith("ac") else ""))
                if i == n_rows_fig - 1:
                    ax.set_xlabel("β = 1/T")
        handles, labels = axes[0, 0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, fontsize=8)
        fig.suptitle(title, x=0.01, ha="left", fontsize=9.5, color=INK)
        fig.tight_layout(rect=(0, 0.1 if n_rows_fig == 1 else 0.06, 1, 0.97))
        fig.savefig(ana / fname, dpi=150)
        plt.close(fig)

    # C: static (every bond) and dynamic (isotropic fits to the rates)
    fig, axes = plt.subplots(1, len(by_set), figsize=(2.75 * len(by_set), 3.55), squeeze=False,
                             sharex=True)
    for j, (name, recs) in enumerate(by_set.items()):
        ax = axes[0, j]
        recs = sorted(recs, key=lambda r: r["beta"])
        b = np.array([r["beta"] for r in recs])
        evT = np.array([np.linalg.eigvalsh(W.T @ r["C_T"] @ W) for r in recs])
        ev0 = np.linalg.eigvalsh(W.T @ recs[0]["C0"] @ W)
        for k in range(2):
            ax.axhline(ev0[k], color=C_EXACT, lw=1.2, ls="--",
                       label="eigenvalues of C0" if k == 0 else None, zorder=2)
            ax.plot(b, evT[:, k], color=C_SIM, lw=1.2, label="eigenvalues of C(T)" if k == 0 else None,
                    zorder=3)
        ax.axhline(np.trace(recs[0]["C0"]) / 2, color=C_EXACT, lw=1.6, label="c0 = tr C0 / 2", zorder=2)
        ax.plot(b, [np.trace(r["C_T"]) / 2 for r in recs], "o", ms=5.5, color=C_SIM, mec="white",
                mew=1.0, label="c = tr C(T) / 2 (unlike-bond fraction)", zorder=5)
        for key, mk, lab, off in (("opt_glauber", "s", "c fitted to the f₋ rates", -0.012),
                                  ("ac_glauber_m8", "^", "c fitted to the m = 8 wave rates", 0.012)):
            pts = []
            for r in recs:
                if r["beta"] == 0:
                    continue
                m = r[key]
                c = isotropic_c(m["M"], r["V"], r["beta"], m["alpha"], "glauber")
                cb = [isotropic_c(Mb, r["V"], r["beta"], m["alpha"], "glauber") for Mb in m["M_blocks"]]
                pts.append((r["beta"] + off, c, np.std(cb, ddof=1) / np.sqrt(len(cb))))
            xs, cs, es = zip(*pts)
            ax.errorbar(xs, cs, yerr=es, fmt=mk, ms=6, mfc="white", mec=C_SIM, color=C_SIM,
                        mew=1.3, elinewidth=1.0, capsize=0, label=lab, zorder=6)
        ax.set_ylim(-0.05, 1.25)
        ax.set_title(_title(name), loc="left")
        ax.set_xlabel("β = 1/T")
        if j == 0:
            ax.set_ylabel("C (eigenvalues in the plane Σ = 0) and c")
        _style(ax)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, fontsize=8)
    fig.suptitle("C measured from every bond, and the isotropic c (C = c P) fitted to the "
                 "relaxation rates", x=0.01, ha="left", fontsize=9.5, color=INK)
    fig.tight_layout(rect=(0, 0.13, 1, 0.97))
    fig.savefig(ana / "meanfield_C.png", dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("out_dir")
    ap.add_argument("--analyse", action="store_true")
    ap.add_argument("--sets", nargs="*", default=list(SETS))
    ap.add_argument("--betas", nargs="*", type=float, default=BETAS)
    ap.add_argument("--sweeps-scale", type=float, default=1.0)
    a = ap.parse_args()
    if not a.analyse:
        for name in a.sets:
            for beta in a.betas:
                run_point(name, beta, a.out_dir, scale=a.sweeps_scale)
    report(a.out_dir)


if __name__ == "__main__":
    main()
