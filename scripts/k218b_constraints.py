"""What K2-18 b's own flux and its measured upper limits leave of the ammonia barrier.

    python scripts/k218b_constraints.py [--metallicity 100] [--jobs 4] [--csv sweep.csv]   # seconds

Emulator columns (100x solar by default) on the real water curve (ice below 273 K), lit by the
planet's measured 1368 W m-2 with a stated Bond albedo taken off.  Three tables:

1. albedo: the cold trap, the water above it and the stable layer;
2. T_int: quenched CO and NH3, with the layer and mixed;
3. every combination of albedo, T_int, mixing in and above the layer, photolysis
   efficiency and UV level, tested against the 2-sigma upper limits of Hu et al. (2025,
   arXiv:2507.12622, their first retrieval).  UV is GJ 176's spectrum, shielded by water.

CO is taken as well mixed above its quench level: no photochemical source or sink, no CO2.
"""
import argparse
import csv
import itertools
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from meromixis.barrier import Mixing, Photolysis, k_layer_crit, steady_state  # noqa: E402
from meromixis.chemistry import quench  # noqa: E402
from meromixis.column import ColumnParams, solve_column  # noqa: E402
from meromixis.pcm.deffiles import Planet  # noqa: E402

LIMIT = {"h2o": 10**-3.93, "nh3": 10**-5.59, "co": 10**-5.01}
ALBEDO = (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7)
TINT = (30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0)
K_LAYER = (0.1, 0.3, 1.0, 10.0)  # m2 s-1; Leconte et al. (2024) find 0.1-10, ~0.3 best
K_RAD = (1.0, 10.0, 100.0, 1000.0)
ETA = (0.1, 0.3, 1.0)
UV = (0.3, 1.0, 3.0, 10.0)
PL = Planet()


def one(task):
    albedo, tint, z = task
    p = ColumnParams(teq=PL.teq_for_albedo(albedo), tint=tint, metallicity=z, gravity=PL.gravity)
    col = {"layer": solve_column(p, inhibition=True), "mixed": solve_column(p, inhibition=False)}
    q = {s: (quench(c, "NH3"), quench(c, "CO")) for s, c in col.items()}
    c, lay = col["layer"], col["layer"].stable_layer
    head = dict(albedo=albedo, tint=tint, teq=p.teq, t_trap=c.cold_trap.T, h2o=c.cold_trap.x, layer=lay.exists,
                p_top=lay.p_top, p_base=lay.p_base, k_crit=k_layer_crit(c, q["layer"][0].x, q["layer"][0].p, Mixing(),
                                                                       Photolysis(eta=1.0)))
    for s in col:
        head |= {f"co_{s}": q[s][1].x, f"co_ok_{s}": q[s][1].in_domain, f"nh3q_{s}": q[s][0].x,
                 f"nh3_ok_{s}": q[s][0].in_domain}
    rows = []
    for kl, kr, eta, uv in itertools.product(K_LAYER, K_RAD, ETA, UV):
        r = dict(k_layer=kl, k_rad=kr, eta=eta, uv=uv)
        for s in col:
            r[f"nh3_{s}"] = steady_state(col[s], q[s][0].x, q[s][0].p, Mixing(kl, kr), Photolysis(eta=eta, uv_scale=uv)).mean()
        rows.append({k: head[k] for k in ("albedo", "tint", "h2o", "co_layer", "co_mixed", "layer")} | r)
    return head, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--metallicity", type=float, default=100.0, help="x solar")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--csv", type=Path)
    a = ap.parse_args()
    with ProcessPoolExecutor(a.jobs) as ex:
        res = list(ex.map(one, itertools.product(ALBEDO, TINT, [a.metallicity])))
    heads = [h for h, _ in res]
    rows = [r for _, rr in res for r in rr]

    print(f"2-sigma limits: H2O {LIMIT['h2o']:.1e}, NH3 {LIMIT['nh3']:.1e}, CO {LIMIT['co']:.1e}\n")
    print("1. K2-18 b's flux, T_int 50 K\nalbedo  T_eq  T_trap  H2O above  /limit  layer (bar)")
    for h in heads:
        if h["tint"] == 50.0:
            lay = f"{h['p_top'] / 1e5:.3f}-{h['p_base'] / 1e5:.2f}" if h["layer"] else "none"
            print(f"{h['albedo']:6.1f} {h['teq']:5.0f} {h['t_trap']:7.1f} {h['h2o']:10.1e} {h['h2o'] / LIMIT['h2o']:7.1f}  {lay}")
    print("\n2. T_int (* quench below the 1000 bar bottom: CO is a lower bound)\n"
          "albedo T_int |  CO layer   CO mixed  ratio | NH3 layer  NH3 mixed | K_crit, eta 1 (m2/s)")
    for h in heads:
        if h["albedo"] in (0.0, 0.3, 0.6):
            f = [" " if h[f"co_ok_{s}"] else "*" for s in ("layer", "mixed")]
            print(f"{h['albedo']:5.1f} {h['tint']:5.0f} | {h['co_layer']:9.1e}{f[0]} {h['co_mixed']:9.1e}{f[1]} "
                  f"{h['co_layer'] / h['co_mixed']:6.1f} | {h['nh3q_layer']:9.1e}  {h['nh3q_mixed']:9.1e} | {h['k_crit']:.2g}")

    def arr(k):
        return np.array([r[k] for r in rows])

    nh3l, nh3m, col, h2o = arr("nh3_layer"), arr("nh3_mixed"), arr("co_layer"), arr("h2o")
    lay = arr("layer").astype(bool)
    hid, only = lay & (nh3l < LIMIT["nh3"]), lay & (nh3l < LIMIT["nh3"]) & (nh3m >= LIMIT["nh3"])
    co, wat = col < LIMIT["co"], h2o < LIMIT["h2o"]
    real = arr("uv") <= 3.0
    print(f"\n3. {len(rows)} combinations, {int(real.sum())} with UV within 3x of GJ 176 (in brackets)")
    for name, m in (("NH3 below its limit with the layer", hid), ("... and not when mixed: the layer hides it", only),
                    ("... and CO below its limit", only & co), ("... and H2O below its limit", only & co & wat),
                    ("CO and H2O below their limits, any NH3", co & wat)):
        print(f"  {name:45s} {int(m.sum()):6d} [{int((m & real).sum())}]")
    for title, sel in (("layer hides NH3", only), ("layer hides NH3, CO allowed", only & co)):
        for tag, mm in (("all UV", sel), ("UV <= 3x", sel & real)):
            if mm.any():
                print(f"  {title}, {tag}: " + ", ".join(
                    f"{k} {{{', '.join(f'{v:g}' for v in np.unique(arr(k)[mm]))}}}"
                    for k in ("albedo", "tint", "k_layer", "k_rad", "eta", "uv")))
    if a.csv:
        with open(a.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, rows[0])
            w.writeheader()
            w.writerows(rows)
        print(f"wrote {a.csv}")


if __name__ == "__main__":
    main()
