"""Smoke test of the opacity inputs on Fir before building the variable-water table.

    python -I inspect_inputs.py DATA_DIR CORRK_DIR

* opens each ExoMolOP k-table with exo_k and prints its grid (p, T, wavenumber, g) and
  units, and one cross-section, so a unit or axis surprise shows before any binning;
* reads the PCM band edges (CORRK_DIR/20x25/narrowbands_*.in) and the existing T, p, Q, g
  axis files, which the new table must be consistent with;
* lists the exo_k methods the build will rely on (bin_down, write_LMDZ, Ktable5d, mixing).
"""
import sys
import types
from pathlib import Path

import numpy as np

# exo_k imports netCDF4 at load time but needs it only for Exo-REM .nc tables.  Fir's netCDF4
# wheel is built for MPI HDF5 and clashes with h5py, so exo_k gets an empty module instead.
sys.modules.setdefault("netCDF4", types.ModuleType("netCDF4"))
import exo_k as xk  # noqa: E402

data, corrk = Path(sys.argv[1]), Path(sys.argv[2])
xk.Settings().set_mks(True)  # SI throughout: Pa, m^2/molecule
print("exo_k", xk.__version__)

for f in sorted((data / "exomolop").glob("*.h5")):
    mol = f.name.split("__")[0]
    try:
        k = xk.Ktable(filename=str(f), mol=mol)
    except Exception as e:  # noqa: BLE001
        print(f"\n{f.name}: FAILED {type(e).__name__}: {e}")
        continue
    print(f"\n{f.name}")
    print(f"  p {k.pgrid.min():.3g}..{k.pgrid.max():.3g} {k.p_unit} ({k.Np}), "
          f"T {k.tgrid.min():.0f}..{k.tgrid.max():.0f} K ({k.Nt}), "
          f"wn {k.wnedges.min():.1f}..{k.wnedges.max():.1f} cm-1 ({k.Nw}), g {k.Ng}, kdata {k.kdata_unit}")
    ip, it = np.argmin(abs(np.log(k.pgrid / 1e3))), np.argmin(abs(k.tgrid - 300))
    iw = np.argmin(abs(k.wns - 1600.0))
    print(f"  k at {k.pgrid[ip]:.3g} Pa, {k.tgrid[it]:.0f} K, {k.wns[iw]:.0f} cm-1: "
          f"g-median {k.kdata[ip, it, iw, k.Ng // 2]:.3e}, max {k.kdata[ip, it, iw].max():.3e}")

print("\nPCM corrk axes in", corrk)
for name in ("p.dat", "T.dat", "Q.dat", "g.dat"):
    f = corrk / name
    print(f"--- {name}:", " ".join(f.read_text().split()[:40]) if f.exists() else "missing")
for b in ("IR", "VI"):
    f = next(corrk.glob(f"*/narrowbands_{b}.in"), None)
    if f:
        v = np.array(f.read_text().split(), float)
        print(f"--- narrowbands_{b}.in ({f.parent.name}): n={int(v[0])}, edges {v[1]:.1f}..{v[-1]:.1f}")

print("\nexo_k API:")
for obj, names in ((xk.Ktable, ("bin_down", "write_LMDZ", "remap_g")),
                   (xk.Kdatabase, ("create_mix_ktable", "create_mix_ktable5d")),
                   (xk, ("Ktable5d", "Kdatabase", "CIAdatabase", "Atm"))):
    for n in names:
        print(f"  {getattr(obj, '__name__', 'exo_k')}.{n}: {'yes' if hasattr(obj, n) else 'NO'}")
