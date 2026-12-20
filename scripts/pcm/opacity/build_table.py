"""Variable-water correlated-k table for the Generic PCM, built with exo_k on Fir.

    python -I build_table.py DATA_DIR AXES_DIR OUT_DIR [--farir none|fill] [--extra CO2=1e-3 ...]

Line opacity comes from the ExoMolOP R=1000 k-tables (Chubb et al. 2021) for H2O, CH4 and
NH3, binned to the model's 20 thermal and 25 stellar bands, put on a T, p grid for the
model, and mixed by random overlap.  The dry background is meromixis' 100x-solar gas (H2,
He, CH4, NH3) at fixed abundance.  Water is the model's variable species (the Q.dat axis,
mol/mol), and the background is diluted by 1 - x.  H2-H2 and H2-He CIA (HITRAN 2011) are
folded in, grey within each band and scaled by n (1 - x)^2, so the model runs with
continuum_CIA = .false.

The ExoMolOP tables stop at 50 um (200 cm-1).  The first thermal bands are moved to end
there (10-100, 100-150, 150-200 cm-1 instead of 10-70-130-190-250).  Their line opacity is
either left out (--farir none: CIA only) or copied from the 200-250 cm-1 band (--farir
fill), a stand-in for water's pure-rotation band until a far-IR table is in hand.

The model reads, under OUT_DIR: p.dat (log10 mbar), T.dat, g.dat (the weights and a final
0), Q.dat (gases, then the water axis), and 20x25/{corrk_gcm_IR.dat, corrk_gcm_VI.dat,
narrowbands_IR.in, narrowbands_VI.in}.  k is in cm2 per molecule of the mixture, written in
Fortran order over (T, p, x, band, g), with zeros in the zero-weight last g-point as
exo_k's write_LMDZ does.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
import types
from pathlib import Path

import numpy as np

# exo_k imports netCDF4 at load time but needs it only for Exo-REM .nc tables.  Fir's netCDF4
# wheel is built for MPI HDF5 and clashes with h5py, so exo_k gets an empty module instead.
sys.modules.setdefault("netCDF4", types.ModuleType("netCDF4"))
import exo_k as xk  # noqa: E402

KB = 1.380649e-23  # J/K
AMU = 1.66053906660e-27  # kg
MU_H2O = 18.01528  # g/mol

# meromixis.composition.Composition(100.0): x_dry and mu_dry (g/mol)
X_DRY_100 = {"H2": 0.7651203751820502, "He": 0.1637962637652029,
             "CH4": 0.05758428664618419, "NH3": 0.013499074406562695}
MU_DRY_100 = 3.351694290044984

FILES = {"H2O": "1H2-16O__POKAZATEL__R1000_0.3-50mu.ktable.petitRADTRANS.h5",
         "CH4": "12C-1H4__MM.R1000_0.3-50mu.ktable.petitRADTRANS.h5",
         "NH3": "14N-1H3__CoYuTe.R1000_0.3-50mu.ktable.petitRADTRANS.h5",
         "CO2": "12C-16O2__UCL-4000.R1000_0.3-50mu.ktable.petitRADTRANS.h5",
         "CO": "12C-16O__Li2015.R1000_0.3-50mu.ktable.petitRADTRANS.h5"}
CIA = {"H2-H2": "H2-H2_2011.cia", "H2-He": "H2-He_2011.cia"}

# The ExoMolOP tables span 1 Pa to 100 bar and 100 to 3400 K (100-K steps below 2000 K);
# the axes stay inside them.  The model top is near 0.3 mbar, and the model holds k at the
# end nodes beyond the axes.  Nodes every 20 K up to 300 K, where the cold trap sits.
LOGP_MBAR = np.arange(-2.0, 5.001, 0.5)  # 1e-2 mbar (1 Pa) to 100 bar
T_AXIS = np.array([100, 120, 140, 160, 180, 200, 220, 240, 260, 280, 300, 350, 400,
                   500, 600, 700, 850, 1000, 1250, 1500, 2000], float)
X_AXIS = np.array([1e-7, 1e-6, 1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.2, 0.35, 0.5])
FAR_IR_OLD = (10.0, 70.0, 130.0, 190.0, 250.0)  # first thermal band edges at 20x25
FAR_IR_NEW = (10.0, 100.0, 150.0, 200.0, 250.0)  # the same count, ending at the data's 200 cm-1


def read_bands(path: Path) -> np.ndarray:
    """Contiguous band edges (cm-1) of a narrowbands_*.in file."""
    tok = path.read_text().split()
    pairs = np.asarray(tok[1: 1 + 2 * int(tok[0])], float).reshape(-1, 2)
    if not np.allclose(pairs[1:, 0], pairs[:-1, 1]):
        raise ValueError(f"{path}: bands are not contiguous")
    return np.r_[pairs[:, 0], pairs[-1, 1]]


def read_hitran_cia(path: Path):
    """HITRAN .cia blocks as (T, wn, k in cm5 molecule-2), one per temperature."""
    lines = Path(path).read_text().splitlines()
    blocks, i = [], 0
    while i < len(lines):
        tok = lines[i].split()
        if not tok:
            i += 1
            continue
        n, temp = int(tok[3]), float(tok[4])
        arr = np.loadtxt(lines[i + 1: i + 1 + n], usecols=(0, 1))
        blocks.append((temp, arr[:, 0], arr[:, 1]))
        i += 1 + n
    return blocks


def cia_band_means(blocks, edges, t_axis, n_fine=400) -> np.ndarray:
    """Band-mean CIA coefficient (cm5 molecule-2) on t_axis, shape (T, band); zero outside the data."""
    blocks = sorted(blocks, key=lambda b: b[0])
    tb = np.array([b[0] for b in blocks])
    nb = len(edges) - 1
    mean = np.zeros((len(tb), nb))
    for i, (_, wn, k) in enumerate(blocks):
        for j in range(nb):
            g = np.linspace(edges[j], edges[j + 1], n_fine)
            mean[i, j] = np.interp(g, wn, k, left=0.0, right=0.0).mean()
    # linear in T between the data's temperatures, held at the ends (no extrapolation)
    return np.stack([np.interp(t_axis, tb, mean[:, j]) for j in range(nb)], axis=1)


def kdata_cm2(table) -> np.ndarray:
    unit = str(table.kdata_unit).replace(" ", "")
    if unit.startswith("cm^2"):
        return np.asarray(table.kdata)
    if unit.startswith("m^2"):
        return np.asarray(table.kdata) * 1.0e4
    raise ValueError(f"unexpected kdata unit {table.kdata_unit!r}")


def mixed_table(db, edges, logp_pa, t_axis, x_axis, bg):
    """Binned, remapped and mixed k (cm2 per molecule of mixture), shape (p, T, x, band, g)."""
    d = db.copy()
    d.bin_down(edges, remove_zeros=True)  # zeros would turn into NaN in the log remap
    d.remap_logPT(logp_array=logp_pa, t_array=t_axis)
    k5 = d.create_mix_ktable5d(bg_comp=bg, vgas_comp={"H2O": 1.0}, x_array=x_axis)
    k = kdata_cm2(k5)
    if not np.all(np.isfinite(k)) or np.any(k < 0):
        raise SystemExit(f"non-finite or negative k in the mixed table ({np.sum(~np.isfinite(k))} bad)")
    return k, np.asarray(k5.weights, float), np.asarray(k5.ggrid, float)


def add_cia(k, cia_means, logp_mbar, t_axis, x_axis, x_dry):
    """Add H2-H2 and H2-He CIA per molecule of mixture, grey within a band (in place)."""
    p = 10.0 ** logp_mbar * 100.0  # Pa
    n = p[:, None] / (KB * t_axis[None, :]) * 1.0e-6  # cm-3, (p, T)
    dil = (1.0 - x_axis) ** 2  # (x,)
    a = (cia_means["H2-H2"] * x_dry["H2"] ** 2 + cia_means["H2-He"] * x_dry["H2"] * x_dry["He"])  # (T, band)
    k += (n[:, :, None, None] * dil[None, None, :, None] * a[None, :, None, :])[..., None]
    return k


def write_pcm(out: Path, bands: str, logp_mbar, t_axis, x_axis, weights, sets, gases=("H2_", "He_", "H2O")):
    (out / bands).mkdir(parents=True, exist_ok=True)
    (out / "p.dat").write_text(f"{len(logp_mbar)}\n" + "".join(f"{v:.4f}\n" for v in logp_mbar))
    (out / "T.dat").write_text(f"{len(t_axis)}\n" + "".join(f"{v:.1f}\n" for v in t_axis))
    (out / "g.dat").write_text(f"{len(weights) + 1}\n" + "".join(f"{float(w)!r}\n" for w in weights) + "0.0\n")
    (out / "Q.dat").write_text(f"{len(gases)}\n" + "".join(f"{g}\n" for g in gases)
                               + f"{len(x_axis)}\n" + "".join(f"{x:.6e}\n" for x in x_axis))
    for kind, (edges, k) in sets.items():
        (out / bands / f"narrowbands_{kind}.in").write_text(
            f"{len(edges) - 1}\n" + "".join(f"{a:.1f} {b:.1f}\n" for a, b in zip(edges[:-1], edges[1:])))
        tk = np.transpose(k, (1, 0, 2, 3, 4))  # (T, p, x, band, g)
        tk = np.concatenate([tk, np.zeros(tk.shape[:-1] + (1,))], axis=-1)
        np.savetxt(out / bands / f"corrk_gcm_{kind}.dat", tk.ravel(order="F"), fmt="%.6e")


def planck(wn_cm, t):
    """B_nu per cm-1 up to a constant, wn in cm-1."""
    c2 = 1.4387769  # cm K
    return wn_cm ** 3 / np.expm1(np.minimum(c2 * wn_cm / t, 700.0))


def band_weight(edges, t, deriv=False, n=200):
    w = np.zeros(len(edges) - 1)
    for j in range(len(w)):
        g = np.linspace(edges[j], edges[j + 1], n)
        if deriv:
            dt = 0.01 * t
            w[j] = np.trapezoid(planck(g, t + dt) - planck(g, t - dt), g)
        else:
            w[j] = np.trapezoid(planck(g, t), g)
    return w / w.sum()


def mean_opacities(k_ir, edges_ir, weights, ip, it, ix, t, x, mu_dry):
    """Planck and Rosseland mean opacity (m2/kg) of the thermal bands at one (p, T, x)."""
    mu = (1.0 - x) * mu_dry + x * MU_H2O
    kap = k_ir[ip, it, ix] * 1.0e-4 / (mu * 1.0e-3 / 6.02214076e23)  # (band, g), m2/kg
    kp = band_weight(edges_ir, t) @ (kap @ weights)
    with np.errstate(divide="ignore"):
        kr = 1.0 / (band_weight(edges_ir, t, deriv=True) @ ((1.0 / kap) @ weights))
    return kp, kr


def md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("data", type=Path, help="folder with exomolop/ and cia/")
    ap.add_argument("axes", type=Path, help="corrk folder whose 20x25/narrowbands_*.in to use")
    ap.add_argument("out", type=Path)
    ap.add_argument("--bands", default="20x25")
    ap.add_argument("--farir", choices=("none", "fill"), default="none")
    ap.add_argument("--extra", nargs="*", default=[], help="more background gases, MOL=dry vmr (CO2, CO)")
    a = ap.parse_args()
    if a.out.name.startswith("null"):
        raise SystemExit("a corrkdir starting with 'null' is zeroed by the model")
    t0 = time.time()
    xk.Settings().set_mks(True)
    print(f"exo_k {xk.__version__}, far IR: {a.farir}")

    bg = {"CH4": X_DRY_100["CH4"], "NH3": X_DRY_100["NH3"]}
    for item in a.extra:
        mol, val = item.split("=")
        bg[mol] = float(val)
    mols = ["H2O", *bg]
    db = xk.Kdatabase({m: str(a.data / "exomolop" / FILES[m]) for m in mols})
    for m in mols:
        k = db.ktables[m]
        print(f"{m:4s} p {k.pgrid.min():.3g}..{k.pgrid.max():.3g} {k.p_unit} ({k.Np}), "
              f"T {k.tgrid.min():.1f}..{k.tgrid.max():.1f} ({k.Nt}), wn {k.wnedges[0]:.2f}..{k.wnedges[-1]:.1f} "
              f"({k.Nw}), g {k.Ng}, sum w {np.sum(k.weights):.4f}, {k.kdata_unit}")
    wn_lo = max(db.ktables[m].wnedges[0] for m in mols)
    t_lo = max(db.ktables[m].tgrid.min() for m in mols)
    t_hi = min(db.ktables[m].tgrid.max() for m in mols)
    p_lo = max(db.ktables[m].pgrid.min() for m in mols)
    p_hi = min(db.ktables[m].pgrid.max() for m in mols)
    t_axis = np.unique(np.clip(T_AXIS, t_lo, t_hi))
    if 10 ** (LOGP_MBAR[0] + 2) < p_lo * (1 - 1e-9) or 10 ** (LOGP_MBAR[-1] + 2) > p_hi * (1 + 1e-9):
        raise SystemExit(f"p axis outside the data ({p_lo:.3g}..{p_hi:.3g} Pa)")

    e_ir = read_bands(a.axes / a.bands / "narrowbands_IR.in")
    e_vi = read_bands(a.axes / a.bands / "narrowbands_VI.in")
    nfar = len(FAR_IR_OLD) - 1
    if not np.allclose(e_ir[: nfar + 1], FAR_IR_OLD):
        raise SystemExit(f"unexpected first thermal edges {e_ir[: nfar + 1]}")
    e_ir[: nfar + 1] = FAR_IR_NEW
    n_far = int(np.sum(e_ir[1:] <= FAR_IR_NEW[-2] + 1e-9))  # bands wholly below the data
    cov = e_ir[n_far:].copy()
    cov[0] = max(cov[0], wn_lo)
    print(f"thermal bands {len(e_ir) - 1} ({n_far} below {FAR_IR_NEW[-2]:.0f} cm-1), stellar {len(e_vi) - 1}")

    logp_pa = LOGP_MBAR + 2.0
    k_cov, weights, ggrid = mixed_table(db, cov, logp_pa, t_axis, X_AXIS, bg)
    k_vi, w_vi, _ = mixed_table(db, e_vi, logp_pa, t_axis, X_AXIS, bg)
    if not np.allclose(weights, w_vi):
        raise SystemExit("thermal and stellar tables have different g-weights")
    far = np.zeros(k_cov.shape[:3] + (n_far,) + k_cov.shape[4:])
    if a.farir == "fill":
        far[:] = k_cov[:, :, :, :1, :]
    k_ir = np.concatenate([far, k_cov], axis=3)
    print(f"mixed: thermal {k_ir.shape}, stellar {k_vi.shape} (p, T, x, band, g); {time.time() - t0:.0f} s")

    blocks = {pair: read_hitran_cia(a.data / "cia" / f) for pair, f in CIA.items()}
    for kind, (edges, k) in {"IR": (e_ir, k_ir), "VI": (e_vi, k_vi)}.items():
        cm = {pair: cia_band_means(b, edges, t_axis) for pair, b in blocks.items()}
        add_cia(k, cm, LOGP_MBAR, t_axis, X_AXIS, X_DRY_100)
    for pair, b in blocks.items():
        print(f"CIA {pair}: {len(b)} temperatures {b[0][0]:.0f}..{b[-1][0]:.0f} K, "
              f"wn {b[0][1][0]:.0f}..{b[0][1][-1]:.0f} cm-1")

    write_pcm(a.out, a.bands, LOGP_MBAR, t_axis, X_AXIS, weights, {"IR": (e_ir, k_ir), "VI": (e_vi, k_vi)})
    np.savez_compressed(a.out / "table.npz", logp_mbar=LOGP_MBAR, t=t_axis, x=X_AXIS, weights=weights,
                        ggrid=ggrid, edges_ir=e_ir, edges_vi=e_vi, k_ir=k_ir.astype(np.float32),
                        k_vi=k_vi.astype(np.float32))
    meta = {"built": time.strftime("%Y-%m-%d %H:%M"), "exo_k": xk.__version__, "farir": a.farir,
            "background_dry_vmr": bg, "x_dry_100": X_DRY_100, "mu_dry_100": MU_DRY_100,
            "line_tables": {m: {"file": FILES[m], "md5": md5(a.data / "exomolop" / FILES[m])} for m in mols},
            "cia": {p: f for p, f in CIA.items()}, "cia_treatment": "band-mean, grey within band, n (1-x)^2",
            "far_ir_edges": list(FAR_IR_NEW), "logp_mbar": LOGP_MBAR.tolist(), "t": t_axis.tolist(),
            "x_h2o": X_AXIS.tolist(), "units": "cm2 per molecule of mixture"}
    (a.out / "build.json").write_text(json.dumps(meta, indent=1))

    # Checks: the thermal mean opacities against the grey runs' kappa = 0.01 m2/kg (p / 1 bar)
    print("\nthermal mean opacity, m2/kg (grey runs: 0.01 p/1bar):")
    print("  p mbar   T K     x_H2O   Planck    Rosseland   grey")
    for pm, t, x in ((1.0, 200.0, 1e-3), (40.0, 240.0, 1e-2), (40.0, 240.0, 1e-3), (300.0, 280.0, 0.089),
                     (1000.0, 350.0, 0.089), (1e4, 600.0, 0.089), (1e5, 1000.0, 0.089)):
        ip = int(np.argmin(abs(LOGP_MBAR - np.log10(pm))))
        it = int(np.argmin(abs(t_axis - t)))
        ix = int(np.argmin(abs(np.log(X_AXIS / x))))
        kp, kr = mean_opacities(k_ir, e_ir, weights, ip, it, ix, t_axis[it], X_AXIS[ix], MU_DRY_100)
        print(f"  {10 ** LOGP_MBAR[ip]:7.3g} {t_axis[it]:6.0f} {X_AXIS[ix]:9.1e} {kp:9.3e} {kr:11.3e} "
              f"{0.01 * 10 ** LOGP_MBAR[ip] / 1e3:9.3e}")
    print(f"\nwrote {a.out} in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
