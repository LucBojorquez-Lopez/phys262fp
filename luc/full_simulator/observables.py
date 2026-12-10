"""
Order observables computed from lattice snapshots (states 0 = G, 1 = P, 2 = E).

    import full_simulator as fs, observables as ob
    lat = fs.build_lattice(64, 64)
    calc = ob.Observer(lat)
    values = calc(state)                  # dict of numbers for one snapshot
    table = ob.run_observables(result)    # averages over a run's measurement snapshots

Quantities (per snapshot):
  agreement        Luc's score: for each site, how many of its 3 neighbours have the same
                   species (0..3), averaged over sites. Equals 3 x (fraction of like bonds).
  agreement_norm   (A/3 - sum_a x_a^2) / (1 - sum_a x_a^2): 0 for a random arrangement at this
                   composition, 1 when no bond joins different species, negative when unlike
                   neighbours are preferred (alternation). nan for a pure (one-species) state.
  agreement_X      the score averaged over the sites of species X only (X = G, P, E).
  agreement_norm_X (A_X/3 - x_X) / (1 - x_X): same idea per species.
  sk_X             structure factor at the longest wavelengths, max over k in
                   {(2pi/Lx, 0), (0, 2pi/Ly)} of |sum_{j in X} exp(i k.r_j)|^2 / N^2.
                   About 1/N for random placement; about sin^2(pi x_X)/pi^2 (up to 0.101)
                   when species X forms one slab across the box. Marks macroscopic separation.
  sk_norm_X        sk_X / (sin^2(pi x_X)/pi^2), so a perfect slab gives about 1 (nan if x_X is
                   below 0.02 or above 0.98).
  stag_X           |N_X(even sites) - N_X(odd sites)| / (N/2): global sublattice (alternating)
                   order; 1 when species X sits entirely on one sublattice of the honeycomb.
                   Caveat: antiphase domains (regions alternating in opposite registry) cancel,
                   so a frozen multi-domain state can read near 0 while locally perfect.
  stag_box_X       the same within boxes of box x box sites (in (r, c) indices), averaged over
                   boxes: insensitive to domains larger than a box. nan if box does not divide
                   the lattice. Random arrangements give a nonzero value, so:
  stag_box_rand_X  stag_box_X of a random shuffle of the same snapshot (same composition):
                   the baseline to compare stag_box_X with.
  cluster_X        size of the largest connected cluster of species X / N_X (nan if absent).
  frac_X           fraction of sites of species X (named so it does not clash with the
                   x_G, x_P run parameters).
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import full_simulator as fs

SPECIES = ("G", "P", "E")


class Observer:
    """Precomputes lattice-dependent tables; call it on a state array."""

    def __init__(self, lat, box=8, seed=0):
        self.lat = lat
        self.N = lat.nbr.shape[0]
        idx = np.arange(self.N)
        r, c = idx // lat.n_cols, idx % lat.n_cols
        self.parity = (r + c) % 2
        self.box = box if (lat.n_rows % box == 0 and lat.n_cols % box == 0) else None
        if self.box:
            self.box_id = (r // box) * (lat.n_cols // box) + c // box
            self.n_boxes = (lat.n_rows // box) * (lat.n_cols // box)
        self.rng = np.random.default_rng(seed)     # for the shuffled baseline
        Lx, Ly = lat.box_size
        ks = np.array([[2 * np.pi / Lx, 0.0], [0.0, 2 * np.pi / Ly]])
        self.phase = np.exp(1j * lat.xy @ ks.T)                 # (N, n_k)
        self.b0, self.b1 = lat.bonds[:, 0], lat.bonds[:, 1]

    def __call__(self, s):
        s = np.asarray(s)
        N = self.N
        out = {}
        counts = np.bincount(s, minlength=3)
        x = counts / N
        same = (s[:, None] == s[self.lat.nbr]).sum(axis=1)     # 0..3 per site
        A = same.mean()
        sx2 = float((x ** 2).sum())
        out["agreement"] = float(A)
        out["agreement_norm"] = (A / 3 - sx2) / (1 - sx2) if 1 - sx2 > 1e-12 else np.nan
        like = s[self.b0] == s[self.b1]
        for a, name in enumerate(SPECIES):
            mask = s == a
            out[f"frac_{name}"] = float(x[a])
            if counts[a] == 0:
                for key in ("agreement", "agreement_norm", "sk", "sk_norm", "stag", "stag_box",
                            "stag_box_rand", "cluster"):
                    out[f"{key}_{name}"] = np.nan
                continue
            A_a = same[mask].mean()
            out[f"agreement_{name}"] = float(A_a)
            out[f"agreement_norm_{name}"] = ((A_a / 3 - x[a]) / (1 - x[a])
                                             if x[a] < 1 - 1e-12 else np.nan)
            amp = np.abs(self.phase[mask].sum(axis=0)) ** 2 / N ** 2
            sk = float(amp.max())
            out[f"sk_{name}"] = sk
            slab = np.sin(np.pi * x[a]) ** 2 / np.pi ** 2
            out[f"sk_norm_{name}"] = sk / slab if 0.02 <= x[a] <= 0.98 else np.nan
            out[f"stag_{name}"] = float(abs(np.sum(mask & (self.parity == 0))
                                            - np.sum(mask & (self.parity == 1))) / (N / 2))
            if self.box:
                out[f"stag_box_{name}"] = self._stag_box(mask)
                out[f"stag_box_rand_{name}"] = self._stag_box(self.rng.permutation(mask))
            else:
                out[f"stag_box_{name}"] = out[f"stag_box_rand_{name}"] = np.nan
            sel = like & mask[self.b0]                                # bonds inside species a
            g = coo_matrix((np.ones(sel.sum()), (self.b0[sel], self.b1[sel])), shape=(N, N))
            _, labels = connected_components(g, directed=False)
            sizes = np.bincount(labels[mask])
            out[f"cluster_{name}"] = float(sizes.max() / counts[a])
        return out


    def _stag_box(self, mask):
        even = np.bincount(self.box_id[mask & (self.parity == 0)], minlength=self.n_boxes)
        odd = np.bincount(self.box_id[mask & (self.parity == 1)], minlength=self.n_boxes)
        return float(np.mean(np.abs(even - odd)) / (self.box ** 2 / 2))


def drift_z(series, n_blocks=10):
    """(mean of second half - mean of first half) / combined standard error, with block
    averages inside each half. |z| > 3 suggests the run had not reached a plateau."""
    series = np.asarray(series, float)
    h = len(series) // 2
    if h < 2 * n_blocks:
        return np.nan
    halves = [series[:h], series[h:2 * h]]
    means, ses = [], []
    for part in halves:
        n = len(part) // n_blocks
        b = part[: n * n_blocks].reshape(n_blocks, n).mean(axis=1)
        means.append(b.mean())
        ses.append(b.std(ddof=1) / np.sqrt(n_blocks))
    se = np.hypot(*ses)
    return float((means[1] - means[0]) / se) if se > 0 else (0.0 if means[1] == means[0] else np.inf)


def run_observables(res, observer=None):
    """Average the snapshot observables over a run's measurement window (snapshots taken
    after equil_sweeps), plus drift checks on the energy (and composition) series."""
    p = res["params"]
    if observer is None:
        observer = Observer(fs.build_lattice(p["n_rows"], p["n_cols"], p.get("lattice", "honeycomb")))
    snaps = res["snapshots"][res["snapshot_sweeps"] > p["equil_sweeps"]]
    rows = [observer(s) for s in snaps]
    out = {"n_snapshots": len(rows)}
    for key in rows[0]:
        vals = np.array([r[key] for r in rows], float)
        out[key] = float(np.nanmean(vals)) if np.isfinite(vals).any() else np.nan
        if key == "agreement_norm":
            out["agreement_norm_std"] = float(np.nanstd(vals)) if np.isfinite(vals).any() else np.nan
    meas = res["sample_sweeps"] > p["equil_sweeps"]
    out["drift_z_energy"] = drift_z(res["energy"][meas])
    if p["ensemble"] == "grand_canonical":
        out["drift_z_xG"] = drift_z(res["fractions"][meas, 0])
        out["drift_z_xP"] = drift_z(res["fractions"][meas, 1])
    return out
