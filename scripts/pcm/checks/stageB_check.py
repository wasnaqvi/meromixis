"""Stage B check: does the layer exist in 3-D, how fast does the tracer cross it, and K_layer.

    python stageB_check.py RUN_DIR [--every N] [--out summary.npz]

Reads RUN_DIR/diagfi.nc, or RUN_DIR/segments/diagfi*.nc when the run has segments,
with the scipy engine (the netCDF4 build on Fir needs mpi4py).  Prints

* the layer: area fraction, base and top pressure, moist vs union masks (the PCM's
  own saturation curve, as in the emulator start);
* the passive tracer: global-mean profile, and the pressures where it falls to 0.5
  and 0.01 (its front), against time;
* K_layer of the resolved flow (flux-gradient, harmonic mean across the layer) from
  the water vapour and from the tracer, and the sub-grid zkh in the layer when the
  run writes it;
* k_crit from the emulator for the same planet, so the verdict is on the page.

Writes a small npz with the time series for plotting off-cluster (the link is slow).
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import xarray as xr

REPO = Path(os.environ.get("MEROMIXIS_REPO", os.path.expanduser("~/meromixis")))
sys.path.insert(0, str(REPO / "src"))
from meromixis.diagnostics3d import (inhibition_fields, kzz_flux_gradient, layer_permeability, to_pressure,  # noqa: E402
                                     wmean)
from meromixis.pcm.deffiles import pcm_saturation  # noqa: E402
from meromixis.pcm.io import standardize  # noqa: E402



def gprof(ds, name, p_levels):
    """Global mean on pressure levels, dims (time, plev)."""
    return wmean(to_pressure(ds, name, p_levels), ds)


ap = argparse.ArgumentParser()
ap.add_argument("run")
ap.add_argument("--every", type=int, default=1, help="use every N-th output")
ap.add_argument("--out", default=None)
a = ap.parse_args()

run = Path(a.run)
man = __import__("json").loads((run / "manifest.json").read_text())
spec, derived = man.get("spec", man), man.get("derived", {})
gravity = float(derived.get("gravity", 0) or 0)
if not gravity:
    from meromixis.pcm.deffiles import Planet
    gravity = Planet().gravity
Z = float(spec.get("metallicity", 100.0))
teq = float(spec.get("teq", 265.0))

files = sorted((run / "segments").glob("diagfi*.nc"), key=lambda f: int(f.stem[6:] or 0)) or [run / "diagfi.nc"]
raws = [xr.open_dataset(f, engine="scipy", decode_times=False) for f in files]
# Each segment's diagfi counts days from 0 again: shift it to follow the previous one.
for i in range(1, len(raws)):
    off = float(raws[i - 1]["Time"][-1]) - float(raws[i]["Time"][0]) + float(raws[i]["Time"][1] - raws[i]["Time"][0])
    if off > 0:
        raws[i] = raws[i].assign_coords(Time=raws[i]["Time"] + off)
raw =xr.concat(raws, dim="Time", data_vars="minimal", coords="minimal", compat="override") if len(raws) > 1 else raws[0]
raw = raw.isel(Time=slice(None, None, a.every))
ds = standardize(raw, gravity, Z)
for name in ("lidtrac", "zkh", "RH_generic", "dtdryadj", "dtmoistadj"):
    if name in raw:
        v = raw[name].rename({"Time": "time", "altitude": "lev", "latitude": "lat", "longitude": "lon"})
        ds[name] = v.transpose("time", "lev", "lat", "lon")  # PCM levels are bottom-first, as standardize keeps them
t = np.asarray(ds["time"].values, float)
SAT = pcm_saturation(spec.get("h2o_row", "liquid"))  # runs before Dec 2026 used the liquid row
print(f"{run.name}: {len(files)} file(s), days {t[0]:g}..{t[-1]:g} ({len(t)} outputs), g {gravity:.3f}, Z {Z:g}")

# ---- layer --------------------------------------------------------------------------
inh = inhibition_fields(ds, sat=SAT, criterion="union")
lid_f = inh["lid_area_fraction"].values
lid_fm = inh["lid_area_fraction_moist"].values
p_base = np.exp(wmean(np.log(inh["p_lid_base"]), ds).values)
p_top = np.exp(wmean(np.log(inh["p_lid_top"]), ds).values)
print("\nlayer (union mask):  day  area  area_moist  base bar  top bar")
for i in np.unique(np.linspace(0, len(t) - 1, min(len(t), 8)).astype(int)):
    print(f"  {t[i]:7.0f}  {lid_f[i]:4.2f}  {lid_fm[i]:10.2f}  {p_base[i]/1e5:8.3g}  {p_top[i]/1e5:7.3g}")

# ---- tracer -------------------------------------------------------------------------
plev = np.geomspace(float(ds["p"].max()) * 0.9, float(ds["p"].min()) * 1.1, 120)
front = {}
if "lidtrac" in ds:
    prof = gprof(ds, "lidtrac", plev).values  # (time, plev)
    for lev in (0.5, 0.01):
        pf = []
        for row in prof:
            above = np.nonzero(row < lev)[0]  # plev is bottom-first (descending p)
            pf.append(plev[above[0]] if len(above) else np.nan)
        front[lev] = np.array(pf)
    print("\ntracer front (global mean):  day  p(0.5) bar  p(0.01) bar  column above layer top")
    top = np.nanmedian(p_top)
    for i in np.unique(np.linspace(0, len(t) - 1, min(len(t), 8)).astype(int)):
        sel = plev < top
        print(f"  {t[i]:7.0f}  {front[0.5][i]/1e5:10.3g}  {front[0.01][i]/1e5:11.3g}  "
              f"{np.trapezoid(prof[i, sel][::-1], np.log(plev[sel][::-1])):.3e}")

# ---- K_layer ------------------------------------------------------------------------
half = ds.isel(time=slice(len(t) // 2, None))
res = {}
for tracer in ("q_vap", "lidtrac"):
    if tracer in ds:
        r = layer_permeability(half, tracer=tracer, criterion="union")
        res[tracer] = r
        print(f"\nK_layer resolved, from {tracer} (second half): {r['kzz_layer']:.3g} m2/s, "
              f"layer {r['p_base']/1e5:.3g}-{r['p_top']/1e5:.3g} bar, lid area {r['lid_area_fraction']:.2f}, "
              f"moist/union agreement {r['lid_agreement']:.2f}")
# The emulator's start column can hold two inhibited zones (at T_eq 265: ~1.03 bar and
# 0.21-0.107 bar, with a radiative gap of flat water between), and the union mask only
# follows the lower one.  The barrier is the series resistance of the whole stretch,
# so K is also printed on fixed levels across it.
pk = np.geomspace(2.0e5, 5.0e3, 13)
kp = {tr: kzz_flux_gradient(half, tr, pk)["kzz"].values for tr in ("q_vap", "lidtrac") if tr in ds}
zp = gprof(half, "zkh", pk).mean("time").values if "zkh" in ds else np.full(len(pk), np.nan)
print("\nK profile (second half), m2/s:   p bar    K(q_vap)   K(lidtrac)   zkh")
for i, pp in enumerate(pk):
    print(f"  {pp/1e5:28.3g}  {kp.get('q_vap', [np.nan]*len(pk))[i]:10.3g}  {kp.get('lidtrac', [np.nan]*len(pk))[i]:10.3g}  {zp[i]:8.3g}")
if "zkh" in ds and np.isfinite(p_base).any():
    pl = np.geomspace(np.nanmedian(p_base), np.nanmedian(p_top), 9)[1:-1]
    zk = gprof(half, "zkh", pl).mean("time").values
    print(f"sub-grid zkh in the layer: harmonic mean {1.0 / np.mean(1.0 / zk):.3g} m2/s (range {zk.min():.3g}-{zk.max():.3g})")
else:
    print("sub-grid zkh: not in this output")

# ---- the emulator's k_crit for this planet ------------------------------------------
from meromixis.barrier import ammonia_budget  # noqa: E402
from meromixis.column import ColumnParams  # noqa: E402

p = ColumnParams(teq=teq, metallicity=Z, tint=float(spec.get("tint", 90.0)), gravity=gravity,
                 kappa_th=float(spec.get("kappa_ir", 1e-2)), gamma_v=float(spec.get("kappa_vi", 4e-3)) / float(spec.get("kappa_ir", 1e-2)),
                 kappa_pexp=float(spec.get("kappa_pexp", 1.0)), saturation=SAT, p_bot=1.0e8)
b = ammonia_budget(p)
print(f"\nemulator k_crit at T_eq {teq:g}: {b.k_crit:.3g} m2/s  (layer K above this leaks NH3 through)")

# ---- energy -------------------------------------------------------------------------
asr, olr = wmean(ds["asr"], ds).values, wmean(ds["olr"], ds).values
print(f"\nASR-OLR: first {asr[0]-olr[0]:+.2f}, last {asr[-1]-olr[-1]:+.2f} W/m2 (intheat {float(spec.get('tint', 90))**4*5.670374e-8:.2f})")
for pp in (1.0e6, 1.0e5, 1.0e4):
    T = gprof(ds, "T", [pp]).isel(plev=0).values
    print(f"  T({pp/1e5:g} bar) global mean: {T[0]:.1f} -> {T[-1]:.1f} K")

if a.out:
    np.savez_compressed(a.out, time=t, lid_area=lid_f, lid_area_moist=lid_fm, p_base=p_base, p_top=p_top,
                        plev=plev, tracer=gprof(ds, "lidtrac", plev).values if "lidtrac" in ds else [],
                        T=gprof(ds, "T", plev).values, q=gprof(ds, "q_vap", plev).values,
                        asr=asr, olr=olr, k_crit=b.k_crit,
                        k_q=res.get("q_vap", {}).get("kzz_layer", np.nan),
                        k_tr=res.get("lidtrac", {}).get("kzz_layer", np.nan))
    print("wrote", a.out)
