"""Stage B: 3-D runs that measure K_layer, the leak through the stable layer.

The barrier hides NH3 if K_layer < k_crit (``meromixis killtest``).  The runs were sized for
k_crit ~ 3.7 m2 s-1 at T_eq 265 K, a tracer crossing the 103 km layer in L^2 / k_crit ~
33 000 days.  That k_crit was too large: it assumed ~100 times too much UV, and let the
layer run to the model top.  See docs/k2-18b_constraints.md for current values.  Each run carries a passive
tracer, 1 below the layer base and 0 above at the start, and writes w and zkh so that
the resolved and sub-grid parts of the leak can both be measured.

    python make_stageB.py --teq 265 --tag b0 --nday 300          # smoke test
    python make_stageB.py --teq 250 265 --tag b1 --nday 36500 --switch on off
    python make_stageB.py --teq 265 --tag b2mix --start mixed --switch on off   # mixed-formed twins

Same physics as the rcm1d sweep (make_greyp_sweep.py): grey kappa ~ p table,
T_int 90 K, 100x solar.  The start is the lid column (--start lid) or the
convective one (--start mixed); the tracer step sits at the lid column's layer base
either way, so lid- and mixed-formed runs are compared at the same level.
"""
import argparse
import os
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import yaml

REPO = Path(os.environ.get("MEROMIXIS_REPO", os.path.expanduser("~/meromixis")))
sys.path.insert(0, str(REPO / "src"))
from meromixis.column import INHIBITED, ColumnParams, solve_column  # noqa: E402
from meromixis.pcm.deffiles import Planet, RunSpec, Star, pcm_saturation, pseudo_altitudes, write_run_dir  # noqa: E402
from meromixis.pcm.grid import run_id  # noqa: E402

TABLE, PEXP = "greyp1_H2He_20x25", 1.0

ap = argparse.ArgumentParser()
forcing = ap.add_mutually_exclusive_group(required=True)
forcing.add_argument("--teq", type=float, nargs="+", help="forcing labels, K (F = 4 sigma teq^4)")
forcing.add_argument("--albedo", type=float, nargs="+",
                     help="prescribed albedos at the planet's measured insolation (0: all its light)")
ap.add_argument("--switch", nargs="+", choices=("on", "off"), default=["on"])
ap.add_argument("--tag", required=True)
ap.add_argument("--tint", type=float, default=90.0)
ap.add_argument("--metallicity", type=float, default=100.0)
ap.add_argument("--nlev", type=int, default=80)
ap.add_argument("--nday", type=int, default=300, help="days per segment")
ap.add_argument("--segments", type=int, default=1)
ap.add_argument("--every", type=float, default=5.0, help="diagfi output interval, days")
ap.add_argument("--start", choices=("lid", "mixed"), default="lid",
                help="start column: the emulator with inhibition (lid) or without (mixed, convective)")
a = ap.parse_args()

cfg = yaml.safe_load((REPO / "experiments/gate_grey.yaml").read_text())
d = {k: (type(getattr(RunSpec(), k))(v) if type(getattr(RunSpec(), k)) in (int, float)
         and not isinstance(v, bool) else v)
     for k, v in cfg["defaults"].items()}
d.update(kappa_pexp=PEXP, corrkdir=TABLE, nlev=a.nlev, tint=a.tint, nday=a.nday,
         segments=a.segments, output_every_days=a.every)
if a.albedo is not None:
    a.teq = [Planet(**cfg["planet"]).teq_for_albedo(v) for v in a.albedo]
base = RunSpec(planet=Planet(**cfg["planet"]), star=Star(**cfg["star"]),
               teq=a.teq[0], metallicity=a.metallicity, **d)
out = Path("/scratch/" + os.environ.get("USER", "wasi") + "/pcm/runs")

for teq in a.teq:
    col = solve_column(ColumnParams(teq=teq, metallicity=a.metallicity, tint=a.tint, gravity=base.planet.gravity,
                                    kappa_th=base.kappa_ir, gamma_v=base.kappa_vi / base.kappa_ir,
                                    kappa_pexp=PEXP, inhibition=True, saturation=pcm_saturation(base.h2o_row), p_bot=1.0e8))
    lid = col.p[col.regime == INHIBITED]
    if not len(lid):
        raise SystemExit(f"T_eq {teq:g}: the start column has no stable layer")
    for sw in a.switch:
        inh = sw == "on"
        spec = replace(base, teq=teq, inhibition=inh, virtual_theta=inh, init_inhibition=(a.start == "lid"),
                       tracer_step_p=float(lid.max()), tier="stageB",
                       run_id=run_id(teq, a.metallicity, f"{a.tag}{sw}_L{a.nlev}"),
                       notes=f"Stage {a.tag}: K_layer, switch {sw}, {a.start} start; tracer step at the layer base "
                             f"{lid.max() / 1e5:.3g} bar (layer top {lid.min() / 1e5:.3g} bar)")
        p = write_run_dir(spec, out, account=cfg["cluster"]["account"])
        p_lay = spec.p_bot * 10.0 ** (-pseudo_altitudes(spec))
        n_in = int(np.sum((p_lay <= lid.max()) & (p_lay >= lid.min())))
        print(f"wrote {p} ({a.start} start): layer {lid.max()/1e5:.3g}-{lid.min()/1e5:.3g} bar (~{n_in} levels), "
              f"nday {a.nday} x {a.segments}, output every {a.every:g} d")
