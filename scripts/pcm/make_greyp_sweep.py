"""rcm1d T_eq sweep with grey kappa ~ p: where the cold trap fails, and whether inhibition moves it.

The goal is change that is visible: the cold trap passes x_up/x_deep ~1e-4 of the deep
water at T_eq = 225 K and all of it by ~300 K (emulator, kappa ~ p), and that transition
sets what a transmission spectrum sees.  Each T_eq gets an on/off inhibition twin from
one start column.

Choices, from the literature rather than from what equilibrates quickly:
  * T_int = 90 K: F_int = 3.7 W m-2, the internal flux of the Generic PCM K2-18 b study
    (Charnay et al. 2021, Table 2).  The deep state is a relic of formation and
    interior evolution, not something a run can reach (~500 yr per kelvin at 0.35 W m-2).
  * Start column "lid": the emulator equilibrium with inhibition, i.e. a planet that
    cooled from a hot start with the stable layer in place, keeping its deep heat.
  * 36 500 days (~100 yr), the length of the Charnay et al. 3-D runs.
  * 160 levels, which resolve the layer (at 40 the adjustment could not act on it).

    python make_greyp_sweep.py --teq 225 250 265 275 285 295 310 --tint 90
    python make_greyp_sweep.py --albedo 0 0.3 0.5 --name k218b_flux    # K2-18 b's 1368 W m-2

--p-top moves the model lid (default: gate_grey.yaml, 20 Pa) and tags the run ids with
it, for lid tests: correlated-k radiation drops the starlight absorbed above the lid.

Writes one run directory per (T_eq, switch) and a list file for g1sweep_job.sh.
"""
import argparse
import os
import sys
from dataclasses import replace
from pathlib import Path

import yaml

REPO = Path(os.environ.get("MEROMIXIS_REPO", os.path.expanduser("~/meromixis")))
sys.path.insert(0, str(REPO / "src"))
from meromixis.pcm.deffiles import Planet, RunSpec, Star, one_d_twin, write_run_dir  # noqa: E402
from meromixis.pcm.grid import run_id  # noqa: E402
from meromixis.pcm.greytable import write_power_law_dir  # noqa: E402

TABLE, PEXP = "greyp1_H2He_20x25", 1.0

ap = argparse.ArgumentParser()
forcing = ap.add_mutually_exclusive_group(required=True)
forcing.add_argument("--teq", type=float, nargs="+", help="forcing labels, K (F = 4 sigma teq^4)")
forcing.add_argument("--albedo", type=float, nargs="+",
                     help="prescribed albedos at the planet's measured insolation (0: all its light)")
ap.add_argument("--tint", type=float, default=90.0)
ap.add_argument("--metallicity", type=float, default=100.0)
ap.add_argument("--start", choices=("lid", "mix"), default="lid")
ap.add_argument("--nlev", type=int, default=160)
ap.add_argument("--nday", type=int, default=36_500)
ap.add_argument("--p-top", type=float, default=None, help="model lid in Pa (default from gate_grey.yaml)")
ap.add_argument("--switch", nargs="+", choices=("on", "off"), default=["on", "off"])
ap.add_argument("--name", default=None, help="list-file name (default from the options)")
a = ap.parse_args()

cfg = yaml.safe_load((REPO / "experiments/gate_grey.yaml").read_text())
d = {k: (type(getattr(RunSpec(), k))(v) if type(getattr(RunSpec(), k)) in (int, float)
         and not isinstance(v, bool) else v)
     for k, v in cfg["defaults"].items()}
d.update(kappa_pexp=PEXP, corrkdir=TABLE, nlev=a.nlev, tint=a.tint)
top = "" if a.p_top is None or a.p_top == d["p_top"] else f"_top{a.p_top:g}"
if top:
    d.update(p_top=a.p_top)
if a.albedo is not None:
    a.teq = [Planet(**cfg["planet"]).teq_for_albedo(v) for v in a.albedo]
base = RunSpec(planet=Planet(**cfg["planet"]), star=Star(**cfg["star"]),
               teq=a.teq[0], metallicity=a.metallicity, **d)

pcm = Path("/scratch/" + os.environ.get("USER", "wasi") + "/pcm")
corrk = pcm / "datagcm/corrk_data"
write_power_law_dir(corrk / "null_H2He_20x25", corrk / TABLE, base.bands,
                    base.kappa_ir, base.kappa_vi, PEXP, base.mugaz_ref)

row = "" if base.h2o_row == "liquid" else "_ice"  # runs before Dec 2026 (liquid row) hold the bare ids
name = a.name or f"sweep_t{a.tint:.0f}_{a.start}_L{a.nlev}{row}{top}_Z{a.metallicity:.0f}"
ids = []
for teq in a.teq:
    for sw, inh in (("on", True), ("off", False)):
        if sw not in a.switch:
            continue
        tag = f"t{a.tint:.0f}{sw}_{a.start}_L{a.nlev}{row}{top}"
        spec = replace(base, teq=teq, inhibition=inh, virtual_theta=inh, init_inhibition=(a.start == "lid"),
                       notes=f"{name}: T_eq {teq:g}, switch {sw}, start column {a.start}")
        rid = run_id(teq, a.metallicity, tag) + "_1d"
        one = replace(one_d_twin(replace(spec, run_id=rid[:-3])), run_id=rid, tier="sweep1d", nday=a.nday)
        write_run_dir(one, pcm / "runs", account=cfg["cluster"]["account"])
        ids.append(rid)
lst = pcm / "runs" / f"{name}.txt"
lst.write_text("\n".join(ids) + "\n")
print(f"wrote {len(ids)} run directories; list {lst}")
print(f"submit:  sbatch --array=0-{len(ids) - 1} --export=ALL,LIST={lst},NLEV={a.nlev} g1sweep_job.sh")
