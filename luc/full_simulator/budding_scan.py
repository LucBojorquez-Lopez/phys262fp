"""
Budding Agent, 2026-12-09.  Gag + empty on the honeycomb, grand canonical, with a PHYSICAL CLOCK.

    python budding_scan.py OUT_DIR --plan pilot  [--workers 14] [--dry-run]

Luc's model (2026-12-09).  Two species and vacancies, but TONIGHT GagPol is switched off
(h_P = H_P_BLOCK makes it impossible), so this is Gag (G) + empty (E) only.  kT = 1 is the
reference scale, so the engine runs at T = 1 and |V_GG| is the parameter that is scanned.
Gauge: V_EE = V_EG = V_EP = 0 and h_E = 0, which is already full_simulator's convention.

MOVES ARE PHYSICAL PROCESSES, and that fixes the clock.
  local swap   G exchanges with a neighbouring E: one diffusive hop of a Gag on the membrane.
  flip         E -> G is binding from the cytosol, G -> E is detachment.
  (no nonlocal swaps: they are not a physical process.)

THE CLOCK.  A free hop is accepted with probability 1, so hops are the standard clock.
In 2D, D = Gamma a^2 / 4 with Gamma the total hop rate, so with a = 3.3 nm and
D = 0.13 um^2/s a hop takes T_HOP_S = 20.9 us.  Per sweep a given molecule is offered
2 * p_local_swap hops, NOT p_local_swap: full_simulator picks a site and then one of its 3
neighbours, so a Gag is in a proposal both when its own site is picked and when an empty
neighbour is picked and points back at it.  Hence

    t_sweep = 2 * p_local_swap * T_HOP_S        (20.9 us at the 50/50 mix)

`msd_check` verifies this by measuring the mean-square displacement of one isolated Gag and
recovering D; run it with --plan clock.

PARAMETERS.  Instead of h_G we scan the SUPERSATURATION
    Delta = 1.5 |V_GG| - h_G,
because the pure G lattice gas has its coexistence at h_G = 1.5 |V_GG| (map to the Ising model:
J = |V_GG| / 4, B = -(3 V_GG / 4 + h_G / 2)).  Delta = 0 is coexistence and Delta > 0 drives
growth.  Islands exist at all only when |V_GG| > 1 / 0.3797 = 2.634, the honeycomb T_c at kT = 1.
The third axis is p_flip, the binding/unbinding attempt rate relative to diffusion: it changes
NO equilibrium property, only how fast binding is compared with the diffusion clock, so it is
the natural knob for the overall timescale.  Note half of all flip proposals ask for GagPol and
are rejected, so the Gag binding attempt rate per site per sweep is p_flip / 2.

ENGINES.  engine="metropolis" drives full_simulator.mc_sweeps; engine="kmc" drives budding_kmc,
the rejection-free version of the same Markov chain (same trajectories in distribution, same
clock; validated in test_budding_kmc.py), 7-33x faster in the virion box because 99.5% of the
Metropolis proposals there are null.  A spec without an "engine" key is Metropolis, so every
earlier run keeps its run id.

TARGET (geometry + the accumulation measurement).  One site is 14.15 nm^2, so a sphere of
radius 64 nm holds N_SHELL = 3638 sites.  With k = 0.005/s the initial accumulation rate is
k * N_shell = 18 molecules/s, i.e. one arrival per ~900 sweeps at the 50/50 mix.
"""
import argparse
import csv
import hashlib
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import budding_kmc as bk
import full_simulator as fs

# ---------------------------------------------------------------- physical input (Luc)
A_NN_NM = 3.3           # neighbour-neighbour distance, from MA tether spacing
D_UM2_S = 0.13          # membrane diffusion coefficient of Gag
R_VIRION_NM = 64.0      # immature virion radius at ~completion (diameter 115-140 nm)
K_ACCUM_S = 0.005       # accumulation rate constant; t_90% ~ 8-9 min
H_P_BLOCK = 60.0        # site energy that forbids GagPol entirely (pure Gag + empty tonight)

HOP_RATE_S = 4.0 * (D_UM2_S * 1e6) / A_NN_NM ** 2        # hops/s; D = Gamma a^2 / 4
T_HOP_S = 1.0 / HOP_RATE_S
AREA_SITE_NM2 = 3 * np.sqrt(3) / 4 * A_NN_NM ** 2        # honeycomb area per site
T_C_HONEYCOMB = 1.0 / 0.37966                            # |V_GG| below which no islands form
KT_J = 1.380649e-23 * 310.0                              # kT at 37 C, to quote tau as a tension


# ---------------------------------------------------------------- the binding barrier E_a
# D-B07 (Luc, Dec 9 evening): p_flip is a physical quantity, written as an activation barrier.
# Binding/unbinding attempts happen at nu = e^-E_a / t_hop per site, so a lone Gag stays
# t_hop * e^E_a on the membrane (5.1 s at E_a = 12.4).  Plain MH's 50/50 is E_a = ln 4.
def Ea_from_p_flip(p_flip):
    """E_a = ln(4 p_local / p_flip), p_local = 1 - p_flip (nu = p_flip/2 per sweep,
    t_sweep = 2 p_local t_hop)."""
    return float(np.log(4.0 * (1.0 - p_flip) / p_flip))


def p_flip_from_Ea(E_a):
    """Exact inverse of Ea_from_p_flip."""
    x = 4.0 * float(np.exp(-E_a))
    return x / (1.0 + x)


def resolve_spec(spec):
    """A copy of `spec` with BOTH p_flip and E_a filled in; a spec must give exactly one.
    Run ids are always computed from the spec AS GIVEN, so every earlier run keeps its id."""
    has_pf, has_ea = spec.get("p_flip") is not None, spec.get("E_a") is not None
    if has_pf == has_ea:
        raise ValueError(f"a spec gives exactly one of p_flip and E_a: {spec}")
    out = dict(spec)
    if has_ea:
        out["p_flip"] = p_flip_from_Ea(spec["E_a"])
    else:
        out["E_a"] = Ea_from_p_flip(spec["p_flip"])
    return out


def t_sweep_s(p_local):
    """Physical seconds per sweep: a molecule is offered 2 * p_local hops per sweep."""
    return 2.0 * p_local * T_HOP_S


def n_shell(radius_nm=R_VIRION_NM, coverage=1.0):
    """Sites in a complete shell of the given radius (coverage < 1 for a partial lattice)."""
    return coverage * 4 * np.pi * radius_nm ** 2 / AREA_SITE_NM2


N_SHELL = n_shell()


# ---------------------------------------------------------------- parameters
def make_params(V_GG, Delta, p_flip, n_rows=128, n_cols=128, seed=1, V_GP=None, V_PP=None,
                pol_ratio=None, V_PE=0.0):
    """|V_GG| and the supersaturation Delta = 1.5|V_GG| - h_G, at kT = 1.

    pol_ratio None: Gag-Pol switched off (h_P = H_P_BLOCK), as in every run before Dec 9 pm.
    pol_ratio r (Luc, Dec 9): Gag-Pol on.  Same membrane binding as Gag, cytosol Gag:Gag-Pol =
    r : 1 (19 for 95:5), so h_P = h_G + ln r; V_GP, V_PP as given (negative = attractive).
    V_PE (Luc, Dec 9 evening -- Gag-Pol needs Gag to bind the membrane, co-assembly): every
    Gag-Pol--EMPTY contact costs V_PE > 0, while h_P = h_G + ln r is KEPT.  The engine's gauge
    has V_PE = 0; on the honeycomb (z = 3) only V_PP - 2 V_PE, V_GP - V_PE and h_P + 3 V_PE are
    physical, so the map below is exact (test_v_pe_gauge_exact).  V_GP, V_PP are Luc's labels."""
    V = -abs(V_GG)
    h_G = 1.5 * abs(V_GG) - Delta
    if pol_ratio is None:
        if V_PE:
            raise ValueError("V_PE needs Gag-Pol switched on (pol_ratio)")
        V_GP_, V_PP_, h_P = 0.0, 0.0, H_P_BLOCK
    else:
        c = float(V_PE or 0.0)
        V_GP_, V_PP_ = float(V_GP) - c, float(V_PP) - 2.0 * c
        h_P = h_G + float(np.log(pol_ratio)) + 3.0 * c
    return fs.Params(
        n_rows=n_rows, n_cols=n_cols, lattice="honeycomb", ensemble="grand_canonical",
        T=1.0, V_GG=V, V_GP=V_GP_, V_PP=V_PP_, h_G=h_G, h_P=h_P,
        x_G=0.0, x_P=0.0,
        p_flip=p_flip, p_local_swap=1.0 - p_flip, p_nonlocal_swap=0.0,
        swap_d_min=1, swap_d_max=1,
        equil_sweeps=0, measure_sweeps=1, sample_every=1, snapshot_every=1,
        check_every=1, box=8, seed=seed)


def run_id(spec):
    key = json.dumps(spec, sort_keys=True).encode()
    return hashlib.sha256(key).hexdigest()[:12]


# ---------------------------------------------------------------- starting states
def seed_disc(lat, n_seed, centre=None):
    """Compact blob of n_seed Gag grown by breadth-first search from the middle of the box."""
    N = lat.nbr.shape[0]
    s = np.full(N, fs.E, dtype=np.int8)
    if n_seed <= 0:
        return s
    if centre is None:
        centre = (lat.n_rows // 2) * lat.n_cols + lat.n_cols // 2
    seen = np.zeros(N, bool)
    order, head = [centre], 0
    seen[centre] = True
    while len(order) < n_seed and head < len(order):
        for v in lat.nbr[order[head]]:
            if not seen[v]:
                seen[v] = True
                order.append(v)
                if len(order) >= n_seed:
                    break
        head += 1
    s[np.array(order[:n_seed])] = fs.G
    return s


def random_state(lat, n_occ, seed):
    """n_occ Gag on sites chosen uniformly at random (no pre-formed island)."""
    N = lat.nbr.shape[0]
    s = np.full(N, fs.E, dtype=np.int8)
    if n_occ > 0:
        rng = np.random.default_rng(1_000_003 * seed + 17)
        s[rng.choice(N, size=int(n_occ), replace=False)] = fs.G
    return s


def island_sizes(s, bonds):
    """Sizes of the connected clusters of occupied sites, largest first."""
    dense = s != fs.E
    if not dense.any():
        return np.zeros(0, int)
    keep = dense[bonds[:, 0]] & dense[bonds[:, 1]]
    g = coo_matrix((np.ones(int(keep.sum()), np.int8), (bonds[keep, 0], bonds[keep, 1])),
                   shape=(s.size, s.size))
    lab = connected_components(g, directed=False)[1]
    sizes = np.bincount(lab[dense])
    return np.sort(sizes[sizes > 0])[::-1]


# ---------------------------------------------------------------- the run
def grow(p, n_seed, max_sweeps, chunk=1000, stop_n=None, island_every=25, max_snaps=40,
         verbose=False, engine="metropolis", tau=0.0, init="disc", snap_extra=(),
         log_conc=None, exchange=True):
    """Drive full_simulator's kernel in chunks, recording N_G(t) and island statistics.

    Stops early when the occupancy reaches stop_n (nothing more to learn: the island has
    outgrown the box) or when a seeded island has completely dissolved.

    tau > 0 adds the membrane-tension term tau * n^2 / N_SHELL (budding_kmc; kmc engine only),
    tau = sigma * a_site / kT: the bud's extra area 4 pi R^2 f^2 drawn in against tension.
    init: "disc" (a compact seed of n_seed Gag) or "random" (n_seed Gag on random sites).
    snap_extra: extra snapshot times in sweeps (e.g. log-spaced, to catch fast early events).
    log_conc: ln(c_X / c_Gag) per state -- Gag-Pol arrives in proportion to its concentration
    (budding_kmc); with Gag-Pol on there is never direct Gag <-> Gag-Pol conversion.
    The trace records n_G (Gag), n_P (Gag-Pol) and n_occ = n_G + n_P (what tension counts)."""
    fs.validate(p)
    lat = fs.build_lattice(p.n_rows, p.n_cols, p.lattice)
    V, h = fs.energy_tables(p)
    ptr, idx = fs.swap_partner_table(lat.nbr, p.swap_d_min, p.swap_d_max)
    if init == "disc":
        s = seed_disc(lat, n_seed)
    elif init == "random":
        s = random_state(lat, n_seed, p.seed)
    else:
        raise ValueError(f"init must be 'disc' or 'random', got {init!r}")
    fs.seed_numba(p.seed)
    counts = np.bincount(s, minlength=3).astype(np.int64)
    acc = np.zeros((3, 3), np.int64)
    beta = 1.0 / p.T
    En = fs.total_energy(s, lat.bonds, V, h)
    pol_on = p.h_P < H_P_BLOCK
    if (tau or pol_on or log_conc is not None or not exchange) and engine != "kmc":
        raise ValueError("tension, Gag-Pol (no G <-> P conversion), log_conc and exchange=False "
                         "need the kmc engine")
    if engine == "kmc":
        nu = None
        nu, _ = bk.default_rates(p, lat.nbr.shape[1])
        if not pol_on:
            # GagPol switched off: drop its channels outright.  full_simulator proposes them and
            # accepts with probability <= e^-45 here, so this changes nothing but the cost.
            nu[:, fs.P] = 0.0
            nu[fs.P, :] = 0.0
        else:
            # Gag-Pol on: binding and unbinding of each species only; a Gag never turns into a
            # Gag-Pol in place (Luc: not a physical process).  Same equilibrium.
            nu[fs.G, fs.P] = 0.0
            nu[fs.P, fs.G] = 0.0
        nsw = None
        if not exchange:
            # D-B08 (Luc): no Gag <-> Gag-Pol EXCHANGE (two molecules trading places inside the
            # lattice).  Hops into empty sites keep their prefactor, so the clock is unchanged;
            # the same equilibrium (symmetric prefactors), different kinetics.
            nsw = np.full((3, 3), 2.0 * p.p_local_swap / lat.nbr.shape[1])
            nsw[fs.G, fs.P] = nsw[fs.P, fs.G] = 0.0
        eng = bk.Engine(p, lat, s, nu_flip=nu, tau=tau, n_shell=N_SHELL, log_conc=log_conc,
                        nu_swap=nsw)
        counts = eng.counts                   # the engine updates these in place
        En = eng.energy                       # includes the tension term
    elif engine != "metropolis":
        raise ValueError(f"engine must be 'metropolis' or 'kmc', got {engine!r}")

    n_chunks = int(max_sweeps // chunk)
    snap_every = max(1, n_chunks // max_snaps)
    dt = t_sweep_s(p.p_local_swap)
    sweeps, n_G, energy = [0], [int(counts[fs.G])], [En / s.size]
    n_P, n_occ = [int(counts[fs.P])], [int(counts[fs.G] + counts[fs.P])]
    b0, b1 = lat.bonds[:, 0], lat.bonds[:, 1]

    def interface(s):                    # bonds between an occupied site and an empty one
        occ = s != fs.E
        return int((occ[b0] != occ[b1]).sum())
    isl_sweeps, isl_largest, isl_count = [0], [int(island_sizes(s, lat.bonds)[:1].sum())], [
        int((island_sizes(s, lat.bonds) >= 5).sum())]
    isl_interface = [interface(s)]
    snaps, snap_sweeps = [s.copy()], [0]
    stop_reason = "max_sweeps"
    t0 = time.time()
    extra = sorted({int(x) for x in snap_extra if 0 < int(x) < n_chunks * chunk})
    ei = 0

    def advance(n_sw):
        if engine == "kmc":
            return eng.run(n_sw)
        return fs.mc_sweeps(s, lat.nbr, ptr, idx, V, h, beta, p.p_flip, p.p_local_swap,
                            n_sw, counts, acc)

    for k in range(n_chunks):
        pos = k * chunk
        while ei < len(extra) and extra[ei] < (k + 1) * chunk:   # snapshots inside the chunk
            En += advance(extra[ei] - pos)
            pos = extra[ei]
            snaps.append(s.copy())
            snap_sweeps.append(pos)
            ei += 1
        En += advance((k + 1) * chunk - pos)
        sweep = (k + 1) * chunk
        sweeps.append(sweep)
        n_G.append(int(counts[fs.G]))
        n_P.append(int(counts[fs.P]))
        n_occ.append(int(counts[fs.G] + counts[fs.P]))
        energy.append(En / s.size)
        if k % island_every == 0 or k == n_chunks - 1:
            sz = island_sizes(s, lat.bonds)
            isl_sweeps.append(sweep)
            isl_largest.append(int(sz[0]) if sz.size else 0)
            isl_count.append(int((sz >= 5).sum()))
            isl_interface.append(interface(s))
        if k % snap_every == 0 or k == n_chunks - 1:
            snaps.append(s.copy())
            snap_sweeps.append(sweep)
        if stop_n is not None and counts[fs.G] + counts[fs.P] >= stop_n:
            stop_reason = "reached stop_n"
            break
        if n_seed > 0 and counts[fs.G] + counts[fs.P] == 0:
            stop_reason = "dissolved"
            break
        if verbose and n_chunks >= 10 and k % (n_chunks // 10) == 0:
            print(f"    sweep {sweep:9d} ({sweep * dt:7.2f} s)  N_G {counts[fs.G]:6d}", flush=True)
    if engine == "kmc":
        eng.energy = En
        eng.check()                           # counts, energy (with tension), every rate
        fs.check_consistency(s, counts, En - eng.tension_energy(), lat, V, h, sweeps[-1])
    else:
        fs.check_consistency(s, counts, En, lat, V, h, sweeps[-1])
    if acc[2, 0]:                 # the clock assumes every non-flip move is a physical hop
        raise RuntimeError(f"{acc[2, 0]} nonlocal swaps were attempted: p_flip + p_local_swap "
                           f"must be exactly 1, got {p.p_flip} + {p.p_local_swap}")

    sweeps = np.array(sweeps)
    n_G = np.array(n_G)
    n_occ_a = np.array(n_occ)
    sz = island_sizes(s, lat.bonds)
    # growth rate: least squares slope of N_G against physical time, over the run
    t = sweeps * dt
    rate = float(np.polyfit(t, n_occ_a, 1)[0]) if len(t) > 2 and t[-1] > 0 else float("nan")
    half = len(t) // 2                       # late-time slope, after any transient
    rate_late = (float(np.polyfit(t[half:], n_occ_a[half:], 1)[0])
                 if len(t) - half > 2 and t[-1] > t[half] else float("nan"))
    return dict(
        params=fs.asdict(p), n_seed=n_seed, max_sweeps=int(max_sweeps), chunk=int(chunk),
        stop_n=None if stop_n is None else int(stop_n), stop_reason=stop_reason,
        t_sweep_s=dt, n_shell=float(N_SHELL),
        sweeps=sweeps.tolist(), n_G=n_G.tolist(), n_P=n_P, n_occ=n_occ,
        energy=[float(e) for e in energy],
        island_sweeps=isl_sweeps, island_largest=isl_largest, island_count=isl_count,
        island_interface=isl_interface,
        snapshot_sweeps=snap_sweeps,
        final_n_G=int(n_G[-1]), final_n_P=int(n_P[-1]), final_n_occ=int(n_occ[-1]),
        final_largest=int(sz[0]) if sz.size else 0,
        final_islands=int((sz >= 5).sum()),
        sweeps_done=int(sweeps[-1]), seconds_physical=float(sweeps[-1] * dt),
        rate_per_s=rate, rate_late_per_s=rate_late,
        engine=engine, tau=float(tau), sigma_mN_per_m=float(tau) * KT_J / (AREA_SITE_NM2 * 1e-18) * 1e3,
        acceptance=({m: [int(v) for v in acc[i]] for i, m in enumerate(fs.MOVE_NAMES)}
                    if engine == "metropolis" else None),
        moves_done=({"flip": int(eng.events[0]), "local_swap": int(eng.events[1]),
                     "attempts": int(eng.attempts)} if engine == "kmc" else None),
        exchange=bool(exchange), rates_per_s=_physical_rates(p, dt, pol_on, log_conc, exchange),
        elapsed_s=time.time() - t0), np.array(snaps, dtype=np.int8)


def _physical_rates(p, dt, pol_on, log_conc, exchange):
    """The run's attempt rates in 1/s, as physical processes (D-B08: only physical moves).
    hop_free: a free molecule's total hop rate (= 1/t_hop, from D); flip_attempt: binding
    attempts per empty site and unbinding attempts per molecule (= e^-E_a / t_hop); lone_dwell_s:
    how long a lone Gag stays; pol_arrival_attempt: Gag-Pol binding attempts per empty site;
    exchange_free: an interior Gag-Pol's exchange rate when it costs nothing (0 if switched off).
    Every one is then multiplied by its Metropolis factor min(1, e^-dE)."""
    nu = (p.p_flip / 2.0) / dt
    ell_P = 0.0 if log_conc is None else float(log_conc[fs.P])
    return dict(hop_free=2.0 * p.p_local_swap / dt, flip_attempt=nu, lone_dwell_s=1.0 / nu,
                pol_arrival_attempt=(nu * np.exp(ell_P) if pol_on else 0.0),
                exchange_free=(2.0 * p.p_local_swap / dt if (pol_on and exchange) else 0.0))


# ---------------------------------------------------------------- clock validation
def msd_check(n_rows=64, n_cols=64, sweeps=10, seed=3, p_local=1.0, n_walk=600):
    """One isolated Gag on an empty lattice, diffusion only: measure D and compare with the
    input.  Verifies the factor 2 in t_sweep (a molecule gets 2*p_local hops per sweep).

    The walk must stay SHORT: the displacement is read with the minimum image convention, so
    once the rms displacement approaches the box the measurement saturates at the box size and
    says nothing.  `rms_over_box` in the result is the guard - keep it well under 0.25."""
    lat = fs.build_lattice(n_rows, n_cols, "honeycomb")
    ptr, idx = fs.swap_partner_table(lat.nbr, 1, 1)
    V = np.zeros((3, 3))
    h = np.zeros(3)
    rng = np.random.default_rng(seed)
    disp2 = []
    for w in range(n_walk):
        s = np.full(lat.nbr.shape[0], fs.E, dtype=np.int8)
        start = int(rng.integers(s.size))
        s[start] = fs.G
        fs.seed_numba(seed + w)
        counts = np.bincount(s, minlength=3).astype(np.int64)
        acc = np.zeros((3, 3), np.int64)
        fs.mc_sweeps(s, lat.nbr, ptr, idx, V, h, 1.0, 0.0, p_local, sweeps, counts, acc)
        end = int(np.flatnonzero(s == fs.G)[0])
        d = lat.xy[end] - lat.xy[start]                       # minimum image
        Lx, Ly = lat.box_size
        d[0] -= Lx * round(d[0] / Lx)
        d[1] -= Ly * round(d[1] / Ly)
        disp2.append(float(d @ d))
    msd_a2 = float(np.mean(disp2))                            # in units of a^2
    hops_per_sweep = msd_a2 / sweeps                          # <r^2> = n_hops * a^2
    t_phys = sweeps * t_sweep_s(p_local)
    D_measured = msd_a2 * A_NN_NM ** 2 / (4 * t_phys) / 1e6   # nm^2/s -> um^2/s
    err = float(np.std(disp2, ddof=1) / np.sqrt(n_walk) / sweeps)
    return dict(walks=n_walk, sweeps=sweeps, p_local=p_local, msd_over_a2=msd_a2,
                rms_over_box=float(np.sqrt(msd_a2) / min(lat.box_size)),
                hops_per_sweep=hops_per_sweep, hops_per_sweep_err=err,
                expected_hops_per_sweep=2 * p_local,
                D_measured_um2_s=D_measured, D_input_um2_s=D_UM2_S,
                ratio=D_measured / D_UM2_S)


# ---------------------------------------------------------------- plans
def _specs(V_list, D_list, f_list, n_rows, n_cols, n_seed, max_sweeps, chunk, stop_frac,
           seeds=(1,)):
    """n_seed may be one size or a list of sizes (to find the critical nucleus)."""
    sizes = [n_seed] if np.isscalar(n_seed) else list(n_seed)
    out = []
    for V in V_list:
        for D in D_list:
            for f in f_list:
                for ns in sizes:
                    for sd in seeds:
                        out.append(dict(V_GG=float(V), Delta=float(D), p_flip=float(f),
                                        n_rows=n_rows, n_cols=n_cols, n_seed=int(ns),
                                        max_sweeps=int(max_sweeps), chunk=int(chunk),
                                        stop_frac=stop_frac, seed=int(sd)))
    return out


PLANS = {
    # quick orientation: where does the growth rate sit in (|V_GG|, Delta, p_flip)?
    "pilot": lambda: _specs([3.0, 5.0, 8.0, 12.0], [0.25, 1.0, 2.0], [0.5, 5e-3, 5e-5],
                            64, 64, 400, 100_000, 1000, 0.80),

    # PASS A: seeded growth map in a big box, centred on the contour the pilot found
    # (V 3 / Delta 0.25 / p_flip 5e-5 gave 19.2 molecules/s against the target 18.2).
    # chunk 200 so that runaway points still leave enough samples to fit a rate.
    "growth": lambda: _specs([3.0, 4.0, 5.0, 6.0, 8.0, 10.0],
                             [0.25, 0.5, 1.0, 1.5, 2.0, 3.0],
                             [5e-6, 5e-5, 5e-4, 5e-3],
                             128, 128, 400, 300_000, 200, 0.80),

    # PASS B: does anything nucleate on its own, and how long does it take?
    "nucleate": lambda: _specs([3.0, 5.0, 8.0], [1.0, 2.0, 3.0], [5e-5, 5e-4],
                               128, 128, 0, 1_000_000, 500, 0.80),

    # VIRION BOX calibration.  64 x 56 = 3584 sites = 0.985 of a complete shell, so the box IS
    # the virion footprint.  Needed as its own pass because the growth rate is BOX-SIZE
    # DEPENDENT: the bare-adsorption channel scales with the number of free sites, so the
    # 128x128 map of PASS A overstates the rate at small |V_GG| by up to ~4.6x.  Short runs,
    # only to place the 18 molecules/s contour correctly before the long runs are spent.
    "virion_cal": lambda: _specs([3.5, 4.0, 5.0, 6.0, 8.0, 10.0], [0.5, 1.0, 2.0],
                                 [5e-6, 5e-5, 5e-4, 5e-3],
                                 64, 56, 400, 300_000, 200, 0.95),

    # PASS A2: how big must a seed be to survive?  The pilot showed a 400-site seed shrinking
    # at |V_GG| = 8, so it sat below the critical nucleus there.
    "critical": lambda: _specs([4.0, 6.0, 8.0, 10.0], [0.5, 1.0, 2.0], [5e-4],
                               96, 96, [25, 50, 100, 200, 400, 800], 200_000, 200, 0.80,
                               seeds=(1, 2)),
}


# PASS T (Luc, Dec 9): MEMBRANE TENSION ONLY.  The term tau n^2 / N_SHELL predicts that growth
# stops at f_inf ~ Delta / (2 tau), so tau is laid out to put the PREDICTED stop at
# f_inf = 2 (beyond the box: a no-effect control), 1.25, 1, 0.8, 0.63 and 0.5 of a shell.
# p_flip per (|V|, Delta): the virion_cal value whose initial rate was nearest the target.
TENSION_PF = {(4.0, 0.5): 5e-5, (4.0, 1.0): 5e-5, (4.0, 2.0): 5e-6,
              (5.0, 0.5): 5e-4, (5.0, 1.0): 5e-5, (5.0, 2.0): 5e-5,
              (6.0, 0.5): 5e-4, (6.0, 1.0): 5e-4, (6.0, 2.0): 5e-5,
              (8.0, 0.5): 5e-3, (8.0, 1.0): 5e-4, (8.0, 2.0): 5e-4}
TENSION_F_INF = (2.0, 1.25, 1.0, 0.8, 0.63, 0.5)


def _tension_specs(seconds=1200.0, seeds=(1,)):
    out = []
    for (V, D), pf in TENSION_PF.items():          # |V| 4 first: the slowest runs start first
        for f_inf in TENSION_F_INF:
            for sd in seeds:
                out.append(dict(V_GG=V, Delta=D, p_flip=pf, tau=round(D / (2 * f_inf), 6),
                                n_rows=64, n_cols=56, n_seed=400, seconds=seconds,
                                max_sweeps=0, chunk=2000, stop_frac=None, seed=sd,
                                engine="kmc"))
    return out


PLANS["tension"] = _tension_specs


def sweeps_for_seconds(seconds, p_flip):
    """Sweeps needed to cover `seconds` of physical time at this p_flip."""
    return int(round(seconds / t_sweep_s(1.0 - p_flip)))


def _run_spec(spec, out_dir):
    rid = run_id(spec)
    jpath = Path(out_dir) / "runs" / f"{rid}.json"
    npath = Path(out_dir) / "runs" / f"{rid}.npz"
    t0 = time.time()
    try:
        spec = resolve_spec(spec)          # p_flip <-> E_a; rid above is from the spec as given
        p = make_params(spec["V_GG"], spec["Delta"], spec["p_flip"],
                        spec["n_rows"], spec["n_cols"], spec["seed"],
                        V_GP=spec.get("V_GP"), V_PP=spec.get("V_PP"),
                        pol_ratio=spec.get("pol_ratio"), V_PE=spec.get("V_PE", 0.0))
        log_conc = None
        if spec.get("arrival") == "concentration":
            log_conc = [0.0, -float(np.log(spec["pol_ratio"])), 0.0]   # Gag-Pol arrives 1/r
        stop_n = None if spec.get("stop_frac") is None else int(spec["stop_frac"] * N_SHELL)
        # "seconds" asks for a length of PHYSICAL time; "max_sweeps" asks for sweeps directly.
        max_sweeps = (sweeps_for_seconds(spec["seconds"], spec["p_flip"])
                      if spec.get("seconds") else spec["max_sweeps"])
        res, snaps = grow(p, spec["n_seed"], max_sweeps, spec["chunk"], stop_n,
                          max_snaps=spec.get("max_snaps", 40),
                          engine=spec.get("engine", "metropolis"), tau=spec.get("tau", 0.0),
                          init=spec.get("init", "disc"), snap_extra=spec.get("snap_extra", ()),
                          log_conc=log_conc, exchange=spec.get("exchange", True))
        res.update(run_id=rid, spec=spec, status="ok")
        np.savez_compressed(npath, snapshots=snaps)
    except Exception as err:                      # noqa: BLE001 - reported, not hidden
        import traceback
        res = dict(run_id=rid, spec=spec, status=f"error: {type(err).__name__}: {err}",
                   traceback=traceback.format_exc())
    res["wall_s"] = time.time() - t0
    jpath.write_text(json.dumps(res))
    return res


SUMMARY_COLS = ["run_id", "status", "V_GG", "Delta", "p_flip", "E_a", "tau", "V_GP", "V_PP",
                "V_PE", "exchange", "pol_ratio", "arrival", "h_G", "n_rows", "n_cols",
                "n_seed", "seed", "t_sweep_s", "sweeps_done", "seconds_physical",
                "final_n_G", "final_n_P", "final_n_occ", "final_largest", "final_islands",
                "rate_per_s",
                "rate_late_per_s", "stop_reason", "wall_s"]


def _row(res):
    sp = res["spec"]
    row = {"run_id": res["run_id"], "status": res["status"], "wall_s": res.get("wall_s"),
           "V_GG": sp["V_GG"], "Delta": sp["Delta"], "p_flip": sp["p_flip"],
           "E_a": sp.get("E_a", Ea_from_p_flip(sp["p_flip"])),
           "tau": sp.get("tau", 0.0), "V_GP": sp.get("V_GP"), "V_PP": sp.get("V_PP"),
           "V_PE": sp.get("V_PE"), "exchange": sp.get("exchange", True),
           "pol_ratio": sp.get("pol_ratio"), "arrival": sp.get("arrival"),
           "h_G": 1.5 * abs(sp["V_GG"]) - sp["Delta"], "n_rows": sp["n_rows"],
           "n_cols": sp["n_cols"], "n_seed": sp["n_seed"], "seed": sp["seed"]}
    for key in ("t_sweep_s", "sweeps_done", "seconds_physical", "final_n_G", "final_n_P",
                "final_n_occ", "final_largest",
                "final_islands", "rate_per_s", "rate_late_per_s", "stop_reason"):
        row[key] = res.get(key)
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--plan", default="pilot", choices=sorted(PLANS) + ["clock", "points"])
    ap.add_argument("--points", help="JSON file holding a list of specs, for --plan points")
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--engine", choices=["metropolis", "kmc"],
                    help="set the engine of every spec (new run ids); default: as the plan or "
                         "points file says, i.e. metropolis unless a spec names kmc")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    print(f"clock: hop rate {HOP_RATE_S:.4g}/s, t_hop {T_HOP_S * 1e6:.2f} us, "
          f"area/site {AREA_SITE_NM2:.2f} nm^2, N_shell {N_SHELL:.0f}, "
          f"target rate k*N_shell {K_ACCUM_S * N_SHELL:.1f} molecules/s", flush=True)
    if args.plan == "clock":
        # Only p_local = 1 is meaningful here: full_simulator gives the LEFTOVER probability
        # 1 - p_flip - p_local to nonlocal swaps, which teleport the molecule and destroy the
        # walk.  Real runs set p_flip + p_local = 1 so there are none (grow() asserts it), and
        # the hop rate is exactly linear in p_local by construction, so one point validates it.
        print(json.dumps(msd_check(p_local=1.0), indent=1), flush=True)
        return

    out = Path(args.out_dir)
    (out / "runs").mkdir(parents=True, exist_ok=True)
    if args.plan == "points":
        if not args.points:
            ap.error("--plan points needs --points FILE")
        specs = json.loads(Path(args.points).read_text())
        for s in specs:                       # fill the optional fields the plans always set
            s.setdefault("max_sweeps", 0)
            s.setdefault("stop_frac", None)
            s.setdefault("chunk", 1000)
            s.setdefault("seed", 1)
    else:
        specs = PLANS[args.plan]()
    if args.engine == "kmc":
        for s in specs:
            s["engine"] = "kmc"
    elif args.engine == "metropolis":
        for s in specs:
            s.pop("engine", None)
    todo = [s for s in specs if not (out / "runs" / f"{run_id(s)}.json").exists()]
    print(f"plan {args.plan}: {len(specs)} runs, {len(todo)} to do, {args.workers} workers, "
          f"pid {os.getpid()} -> {out}", flush=True)
    if args.dry_run:
        for s in specs[:5]:
            s = resolve_spec(s)
            p = make_params(s["V_GG"], s["Delta"], s["p_flip"], s["n_rows"], s["n_cols"])
            print(f"  {s} h_G {p.h_G:.3f} t_sweep {t_sweep_s(p.p_local_swap) * 1e6:.2f} us "
                  f"physical {s['max_sweeps'] * t_sweep_s(p.p_local_swap):.2f} s", flush=True)
        return

    rows, t0 = [], time.time()
    if todo:
        with ProcessPoolExecutor(max_workers=min(args.workers, len(todo))) as pool:
            futs = [pool.submit(_run_spec, s, str(out)) for s in todo]
            for i, fut in enumerate(as_completed(futs), 1):
                res = fut.result()
                el = time.time() - t0
                if res["status"] == "ok":
                    print(f"  [{i:4d}/{len(todo)} {el:6.0f}s] V {res['spec']['V_GG']:5.1f} "
                          f"D {res['spec']['Delta']:4.2f} Ea {res['spec']['E_a']:5.2f}: "
                          f"N_G {res['final_n_G']:6d} rate {res['rate_per_s']:+10.3f}/s "
                          f"({res['stop_reason']})", flush=True)
                else:
                    print(f"  [{i:4d}/{len(todo)}] FAILED {res['status']}", flush=True)
    for s in specs:
        jp = out / "runs" / f"{run_id(s)}.json"
        if jp.exists():
            rows.append(_row(json.loads(jp.read_text())))
    with open(out / "summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=SUMMARY_COLS, extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    bad = [r for r in rows if r["status"] != "ok"]
    print(f"plan {args.plan}: {len(rows)} rows, {len(bad)} failed, {time.time() - t0:.0f} s "
          f"-> {out / 'summary.csv'}", flush=True)


if __name__ == "__main__":
    main()
