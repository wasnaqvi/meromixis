"""Cold trap across the 1-D T_eq sweep: grey radiation against correlated-k, run by run.

    python ck_sweep_check.py RUNS_DIR LIST [LIST ...] [--years 10] [--out ck_sweep.npz]

Each LIST names run directories under RUNS_DIR (make_greyp_sweep.py, make_ck_sweep.py).
Every run is read from RUN/diagfi.nc (scipy engine) and judged over its last --years:

* the cold trap on the PCM's own saturation curve: its T and p, and the limit x_lim it
  sets on the water above it (the column minimum of psat(T)/p from P_MIN down).  This is
  the 1-D observable: rcm1d has no transport, so the water it carries above the trap
  keeps its start value;
* the energy budget: absorbed stellar flux, OLR, Bond albedo, and the net heating
  N = ASR + F_int - OLR, which a settled column drives to zero.  The model's ISR is the
  beam at its lid, after the gas above the lid has taken its share (the "JL18"
  attenuation in rad_correlatedk_fluxes_solver_stellar.F); that share heats nothing and
  is not reflected.  Grey kappa ~ p loses nothing there, correlated-k loses a few per
  cent in strong CH4 and H2O lines, so the table gives it ("lost" = F/4 - ISR) and the
  Bond albedo against the true F/4;
* the drift over the same window, in K per decade, of the trap and of T at 1 and 10 bar;
* the top of convection: the lowest pressure at which dry or moist adjustment acted in
  any output of the window (NaN: none acted).

Prints one table, then each correlated-k run against its grey twin (same T_eq, switch
and lid), then each run with a raised lid against its 20 Pa twin, and writes an npz
(time-mean profiles and time series) for plotting off-cluster.
"""
import argparse
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
import xarray as xr

REPO = Path(os.environ.get("MEROMIXIS_REPO", os.path.expanduser("~/meromixis")))
sys.path.insert(0, str(REPO / "src"))
from meromixis.coldtrap import cold_trap_nd  # noqa: E402
from meromixis.composition import Composition  # noqa: E402
from meromixis.pcm.deffiles import pcm_saturation  # noqa: E402

P_MIN = 40.0  # Pa: skip the top ~9 levels (20-40 Pa), where the model lid sets T
YEAR = 365.0  # days


def describe(rid: str) -> tuple[float, str, str, float]:
    """T_eq, inhibition switch, radiation and lid (Pa) from an id like T265_Z100_t90on_lid_L160_top2_ckfill_1d.

    A trailing tag from make_ck_extend.py (_x300, _tp2000) is allowed and ignored.
    """
    m = re.match(r"T(\d+)_Z\d+_t\d+(on|off)_.*?(?:_top([\d.]+))?(?:_ck(fill|none))?(?:_[a-z]+\d+)?_1d$", rid)
    if not m:
        raise SystemExit(f"cannot parse run id {rid}")
    return float(m.group(1)), m.group(2), m.group(4) or "grey", float(m.group(3) or 20.0)


def load(run: Path) -> dict:
    ds = xr.open_dataset(run / "diagfi.nc", engine="scipy", decode_times=False)
    t = np.asarray(ds["Time"].values, float)
    nt = t.size

    def get(k):
        return np.asarray(ds[k].values, float).reshape(nt, -1)

    d = {"t": t, "p": get("p"), "T": get("temperature")}
    for k in ("ASR", "OLR", "ISR"):
        d[k] = get(k)[:, 0]
    d["adj"] = sum(np.abs(get(k)) for k in ("dtdryadj", "dtmoistadj") if k in ds)
    ds.close()
    return d


def at_p(p, y, pa):
    """y at pressure pa (Pa) in each record; p runs from the bottom up along axis 1."""
    lp = np.log(p)
    return np.array([np.interp(np.log(pa), lp[i, ::-1], y[i, ::-1]) for i in range(p.shape[0])])


def drift(t, y):
    """Least-squares slope of y in units per decade, NaN with fewer than 3 finite points."""
    ok = np.isfinite(y)
    return np.polyfit(t[ok] / (10 * YEAR), y[ok], 1)[0] if ok.sum() >= 3 else np.nan


def judge(run: Path, years: float) -> dict:
    man = json.loads((run / "manifest.json").read_text())
    comp = Composition(float(man.get("metallicity", 100.0)))
    f_int = float(man.get("derived", {}).get("intheat_W_m2", 0.0))
    f_top = float(man.get("derived", {}).get("stellar_flux_W_m2", np.nan)) / 4.0  # global mean
    d = load(run)
    t = d["t"]
    w = t >= t[-1] - years * YEAR
    ct = cold_trap_nd(d["p"], d["T"], comp.x_h2o_deep, axis=1, p_min=P_MIN,
                      sat=pcm_saturation(man.get("h2o_row", "liquid")))  # runs before Dec 2026 used the liquid row
    T1, T10 = at_p(d["p"], d["T"], 1e5), at_p(d["p"], d["T"], 1e6)
    net = d["ASR"] + f_int - d["OLR"]
    adj = d["adj"][w].max(0)
    pm = d["p"][w].mean(0)
    conv = adj > 0.0
    logx = np.log10(ct["x"])
    return {
        "x_deep": comp.x_h2o_deep,
        "f_int": f_int,
        "days": t[-1],
        "T_trap": np.nanmean(ct["T"][w]),
        "p_trap": np.nanmean(ct["p"][w]),
        "logx_lim": logx[w].mean(),
        "trap_frac": ct["exists"][w].mean(),
        "p_conv_top": pm[conv].min() if conv.any() else np.nan,
        "T_1bar": T1[w].mean(),
        "T_10bar": T10[w].mean(),
        "ASR": d["ASR"][w].mean(),
        "OLR": d["OLR"][w].mean(),
        "F4": f_top,
        "lost": f_top - d["ISR"][w].mean(),
        "albedo": (d["ISR"][w].mean() - d["ASR"][w].mean()) / f_top,
        "N": net[w].mean(),
        "dT_trap": drift(t[w], ct["T"][w]),
        "dlogx": drift(t[w], logx[w]),
        "dT_1bar": drift(t[w], T1[w]),
        "dT_10bar": drift(t[w], T10[w]),
        # for plotting
        "p_mean": pm,
        "T_mean": d["T"][w].mean(0),
        "T_start": d["T"][0],
        "adj_max": adj,
        "ts_t": t,
        "ts_T_trap": ct["T"],
        "ts_logx": logx,
        "ts_N": net,
        "ts_T1": T1,
        "ts_T10": T10,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs_dir", type=Path)
    ap.add_argument("lists", type=Path, nargs="+")
    ap.add_argument("--years", type=float, default=10.0)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    ids = [r for f in a.lists for r in f.read_text().split()]
    res = {}
    for rid in ids:
        if not (a.runs_dir / rid / "diagfi.nc").is_file():
            print(f"# {rid}: no diagfi.nc, skipped")
            continue
        res[rid] = judge(a.runs_dir / rid, a.years) | dict(zip(("teq", "sw", "rad", "lid"), describe(rid)))
    if not res:
        raise SystemExit("no runs with output")
    order = sorted(res, key=lambda r: (res[r]["teq"], res[r]["sw"] == "off", -res[r]["lid"],
                                       ("grey", "fill", "none").index(res[r]["rad"])))

    print(f"Cold trap over the last {a.years:g} yr of each run; x_deep {res[order[0]]['x_deep']:.4f}; "
          f"trap searched below {P_MIN / 100:g} mbar.  Drifts in K (or dex) per decade.")
    print(f"{'T_eq':>4s} {'sw':>3s} {'lid':>3s} {'rad':>4s} {'yr':>4s} {'T_trap':>6s} {'p_mb':>5s} {'logx':>6s} "
          f"{'trap%':>5s} {'pconv':>6s} {'T1bar':>6s} {'T10bar':>6s} {'ASR':>6s} {'lost':>5s} {'OLR':>6s} "
          f"{'A_B':>5s} {'N':>6s} {'dTtrap':>6s} {'dlogx':>6s} {'dT1':>5s} {'dT10':>5s}")
    for r in order:
        v = res[r]
        print(f"{v['teq']:4.0f} {v['sw']:>3s} {v['lid']:3.0f} {v['rad']:>4s} {v['days'] / YEAR:4.0f} "
              f"{v['T_trap']:6.1f} {v['p_trap'] / 100:5.1f} {v['logx_lim']:6.3f} {100 * v['trap_frac']:5.0f} "
              f"{v['p_conv_top'] / 100:6.0f} {v['T_1bar']:6.1f} {v['T_10bar']:6.1f} {v['ASR']:6.1f} "
              f"{v['lost']:5.1f} {v['OLR']:6.1f} {v['albedo']:5.3f} {v['N']:6.2f} {v['dT_trap']:6.2f} "
              f"{v['dlogx']:6.3f} {v['dT_1bar']:5.2f} {v['dT_10bar']:5.2f}")

    def twin(v, **change):
        want = {k: v[k] for k in ("teq", "sw", "rad", "lid")} | change
        return next((res[q] for q in order if all(res[q][k] == x for k, x in want.items())), None)

    def compare(title, pairs):
        rows = [(v, g) for v, g in pairs if g is not None]
        if not rows:
            return
        print(f"\n{title}")
        print(f"{'T_eq':>4s} {'sw':>3s} {'lid':>3s} {'rad':>4s} {'dT_trap':>7s} {'dlogx':>6s} {'dT1bar':>6s} "
              f"{'dT10bar':>7s} {'dlost':>6s}")
        for v, g in rows:
            print(f"{v['teq']:4.0f} {v['sw']:>3s} {v['lid']:3.0f} {v['rad']:>4s} {v['T_trap'] - g['T_trap']:7.1f} "
                  f"{v['logx_lim'] - g['logx_lim']:6.2f} {v['T_1bar'] - g['T_1bar']:6.1f} "
                  f"{v['T_10bar'] - g['T_10bar']:7.1f} {v['lost'] - g['lost']:6.1f}")

    runs = [res[r] for r in order]
    compare("Correlated-k minus its grey twin (same T_eq, switch, lid, start column):",
            [(v, twin(v, rad="grey")) for v in runs if v["rad"] != "grey"])
    compare("Raised lid minus its 20 Pa twin (same T_eq, switch, radiation):",
            [(v, twin(v, lid=20.0)) for v in runs if v["lid"] != 20.0])

    if a.out:
        nt = max(res[r]["ts_t"].size for r in order)

        def pad(y):
            return np.concatenate([y, np.full(nt - y.size, np.nan)])

        out = {"ids": np.array(order), "years": a.years, "p_min": P_MIN}
        for k in res[order[0]]:
            col = [res[r][k] for r in order]
            if k.startswith("ts_"):
                col = [pad(np.asarray(c, float)) for c in col]
            out[k] = np.array(col)
        np.savez_compressed(a.out, **out)
        print(f"\nwrote {a.out}")


if __name__ == "__main__":
    main()
