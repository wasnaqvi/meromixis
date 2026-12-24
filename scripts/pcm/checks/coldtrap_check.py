"""Result I check: where the 3-D cold trap dries the air, and what each limb sees.

    python coldtrap_check.py RUN_DIR [--days 1000] [--every 1] [--out ct.npz]

Reads the last ``--days`` of RUN_DIR/segments/diagfi*.nc (scipy engine, as
stageB_check.py) and works on the PCM's own saturation curve.  Prints

* the substellar longitude, from the time-mean absorbed stellar flux;
* a region table: water above the trap (log-mean over 0.1-10 mbar, the range a transit
  probes), each column's own saturation limit (the 1-D answer for that column), their
  ratio, the trap temperature and pressure, and the fraction of column-times whose own
  trap is active (limit within 10 % of the water found above it);
* the limb asymmetry (east minus west, dex).

Writes an npz with time-mean (lat, lon) maps for plotting off-cluster.
"""
import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
import xarray as xr

REPO = Path(os.environ.get("MEROMIXIS_REPO", os.path.expanduser("~/meromixis")))
sys.path.insert(0, str(REPO / "src"))
from meromixis.diagnostics3d import coldtrap_fields, region_masks, wmean  # noqa: E402
from meromixis.pcm.deffiles import pcm_saturation  # noqa: E402
from meromixis.pcm.io import standardize  # noqa: E402

KEEP = ("temperature", "H2O_vap", "p", "ps", "aps", "bps", "ASR")

ap = argparse.ArgumentParser()
ap.add_argument("run")
ap.add_argument("--days", type=float, default=1000.0)
ap.add_argument("--every", type=int, default=1)
ap.add_argument("--out", default=None)
a = ap.parse_args()

run = Path(a.run)
man = json.loads((run / "manifest.json").read_text())
spec, derived = man.get("spec", man), man.get("derived", {})
gravity = float(derived.get("gravity", 0) or 0)
if not gravity:
    from meromixis.pcm.deffiles import Planet
    gravity = Planet().gravity
Z = float(spec.get("metallicity", 100.0))

files = sorted((run / "segments").glob("diagfi*.nc"), key=lambda f: int(f.stem[6:] or 0)) or [run / "diagfi.nc"]


def open_seg(f):
    r = xr.open_dataset(f, engine="scipy", decode_times=False)
    return r[[v for v in KEEP if v in r]]


# Segments restart their day count, so walk back from the last one until --days are covered.
raws, span = [], 0.0
for f in reversed(files):
    r = open_seg(f)
    raws.insert(0, r)
    span += float(r["Time"][-1] - r["Time"][0]) + float(r["Time"][1] - r["Time"][0])
    if span >= a.days:
        break
for i in range(1, len(raws)):
    off = float(raws[i - 1]["Time"][-1]) - float(raws[i]["Time"][0]) + float(raws[i]["Time"][1] - raws[i]["Time"][0])
    if off > 0:
        raws[i] = raws[i].assign_coords(Time=raws[i]["Time"] + off)
if len(raws) > 1:
    raw = xr.concat(raws, dim="Time", data_vars="minimal", coords="minimal", compat="override")
else:
    raw = raws[0]
raw = raw.isel(Time=slice(None, None, a.every))
raw = raw.isel(Time=np.nonzero(raw["Time"].values >= float(raw["Time"][-1]) - a.days)[0])

# Substellar longitude from where the planet absorbs most starlight.
lon0 = 0.0
if "ASR" in raw:
    asr = raw["ASR"].mean("Time")
    eq = asr.isel(latitude=np.argmin(np.abs(raw["latitude"].values)))
    lon0 = float(raw["longitude"][int(eq.argmax())])
ds = standardize(raw, gravity, Z, lon_substellar=lon0)
SAT = pcm_saturation(spec.get("h2o_row", "liquid"))  # runs before Dec 2026 used the liquid row
t = np.asarray(ds["time"].values, float)
print(f"{run.name}: {len(raws)} segment(s), {len(t)} outputs over {t[-1] - t[0]:.0f} d, "
      f"substellar lon {lon0:+.1f} deg, g {gravity:.3f}, Z {Z:g}")

ct = coldtrap_fields(ds, sat=SAT, p_obs=(1.0e1, 1.0e3))
ratio = ct["x_obs"] / ct["x_sat_limit"]  # 1 where this column's own trap sets the water above it
active = ratio >= 1.0 / 1.1

masks = region_masks(ds)
lat = ds["lat"]
masks["tropics"] = (np.abs(lat) < 30) & masks["global"]
masks["midlat"] = (np.abs(lat) >= 30) & (np.abs(lat) < 60) & masks["global"]
masks["poles"] = (np.abs(lat) >= 60) & masks["global"]
masks["poles_night"] = masks["poles"] & masks["night"]


def tmean(da, mask, log=False):
    v = wmean(np.log10(da) if log else da, ds, mask).mean("time")
    return float(v)


print("\nregion        log10 x_obs  log10 x_lim  x_obs/x_lim  T_trap K  p_trap mb  active  area")
rows = {}
for name, mask in masks.items():
    area = float(wmean(mask.astype(float), ds))
    lx, ll = tmean(ct["x_obs"], mask, True), tmean(ct["x_sat_limit"], mask, True)
    tt = tmean(ct["t_coldtrap"], mask)
    pp = 10 ** tmean(ct["p_coldtrap"], mask, True)
    fa = tmean(active.astype(float), mask)
    rows[name] = (lx, ll, tt, pp, fa, area)
    print(f"{name:13s} {lx:11.3f}  {ll:11.3f}  {10 ** (lx - ll):11.2f}  {tt:8.1f}  {pp / 1e2:9.1f}  "
          f"{fa:6.2f}  {area:4.2f}")
asym = rows["limb_east"][0] - rows["limb_west"][0]
print(f"\nlimb asymmetry (east - west): {asym:+.3f} dex in water above the trap")

# Where the drying happens: share of all active column-time in each region.
tot = float(wmean(active.astype(float), ds).mean("time"))
print("\nshare of the active trap area, by region (day + night = 1; tropics + midlat + poles = 1):")
for name in ("day", "night", "tropics", "midlat", "poles", "poles_night"):
    share = float(wmean(active.astype(float), ds, masks[name]).mean("time")) * rows[name][5] / max(tot, 1e-30)
    print(f"  {name:12s} {share:5.2f}")

# Uniformity and variability of the trap, and whether rare cold episodes set the water.
tt = ct["t_coldtrap"]
sd_space = float(tt.mean("time").std())
sd_time = float(wmean(tt.std("time"), ds))
lmin = float(wmean(np.log10(ct["x_sat_limit"].min("time")), ds))
print(f"\ntrap temperature: spatial sd of time mean {sd_space:.2f} K, mean temporal sd {sd_time:.2f} K, "
      f"range of time mean {float(tt.mean('time').min()):.1f}..{float(tt.mean('time').max()):.1f} K")
print(f"per-column minimum over the window of x_lim: log10 {lmin:.3f} (x_obs {rows['global'][0]:.3f}, "
      f"mean x_lim {rows['global'][1]:.3f})")
g_obs = np.log10(wmean(ct["x_obs"], ds)).values
g_lim = np.log10(wmean(ct["x_sat_limit"], ds)).values
idx = np.unique(np.linspace(0, len(t) - 1, min(len(t), 6)).astype(int))
print("global x_obs / x_lim through the window: "
      + ", ".join(f"d{t[i]:.0f} {10 ** (g_obs[i] - g_lim[i]):.2f}" for i in idx))

# The coldest columns: how dry could the air get, against how dry it is.
tc = ct["t_coldtrap"].mean("time")
q05 = float(np.nanpercentile(tc.values, 5))
cold = tc <= q05
print(f"\ncoldest 5% of columns (time-mean T_trap <= {q05:.1f} K): log10 x_lim "
      f"{tmean(ct['x_sat_limit'], cold, True):.3f} vs global x_obs {rows['global'][0]:.3f}; "
      f"mean |lat| {float(np.abs(lat).broadcast_like(tc).where(cold).mean()):.0f} deg, "
      f"night fraction {float(masks['night'].broadcast_like(tc).where(cold).mean()):.2f}")

if a.out:
    np.savez_compressed(
        a.out, lat=ds["lat"].values, lon=ds["lon"].values, lon0=lon0, days=t[-1] - t[0],
        t_trap=tc.values, logp_trap=np.log10(ct["p_coldtrap"]).mean("time").values,
        logx_lim=np.log10(ct["x_sat_limit"]).mean("time").values,
        logx_obs=np.log10(ct["x_obs"]).mean("time").values,
        active=active.astype(float).mean("time").values,
        regions=np.array(list(rows)), table=np.array([rows[k] for k in rows]),
        limb_asym=asym,
    )
    print(f"wrote {a.out}")
