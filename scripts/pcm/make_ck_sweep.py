"""rcm1d T_eq sweep with the ExoMolOP variable-water correlated-k table, twinned with the grey sweep.

Each run copies the inputs of one run of the grey sweep (make_greyp_sweep.py: start column
"lid", T_int 90 K, 160 levels, 36 500 days, same output) and changes only the radiation:
corrkdir names a table written by opacity/build_table.py and graybody is off.  H2-H2 and
H2-He CIA are inside that table, so continuum_CIA and continuum_far_wing stay off: the
model's own CIA files are not on Fir, and switching them on would count CIA twice.

The line data stop at 200 cm-1, short of the water rotation band, so the two far-IR
variants bracket it: "none" leaves only CIA below 200 cm-1, "fill" copies the 200-250 cm-1
opacity down.

    python make_ck_sweep.py --grey-list /scratch/$USER/pcm/runs/sweep_t90_lid_L160_Z100.txt

Writes one run directory per (grey run, variant) and a list file for g1sweep_job.sh.
"""
import argparse
import json
import re
import shutil
from pathlib import Path

INPUTS = ("callphys.def", "diagfi.def", "gases.def", "manifest.json", "planet_constants.txt",
          "profile", "profile_H2O_vap", "rcm1d.def", "run.def", "traceur.def", "z2sig.def")
TABLE = "exomolop_Z100_h2ovar_farIR{}"
# what the grey run must already have for the table to be read as built
MUST = {"corrk": ".true.", "varactive": ".true.", "continuum_CIA": ".false.",
        "continuum_far_wing": ".false."}


def value(text: str, key: str) -> str:
    vals = re.findall(rf"^{re.escape(key)}\s*=\s*(\S+)", text, re.M)
    if len(vals) != 1:
        raise SystemExit(f"{key}: {len(vals)} lines")
    return vals[0]


def set_line(text: str, key: str, line: str) -> str:
    new, n = re.subn(rf"^{re.escape(key)}\s*=.*$", line, text, flags=re.M)
    if n != 1:
        raise SystemExit(f"{key}: {n} lines")
    return new


ap = argparse.ArgumentParser()
ap.add_argument("--grey-list", type=Path, required=True)
ap.add_argument("--farir", nargs="+", choices=("fill", "none"), default=["fill", "none"])
ap.add_argument("--name", default=None, help="list-file name (default: grey list + _ck)")
a = ap.parse_args()

runs = a.grey_list.parent
corrk = runs.parent / "datagcm" / "corrk_data"
grey = a.grey_list.read_text().split()
ids = []
for v in a.farir:
    table = TABLE.format(v)
    if not (corrk / table / "Q.dat").is_file():
        raise SystemExit(f"no table at {corrk / table}")
    for gid in grey:
        if not gid.endswith("_1d"):
            raise SystemExit(f"{gid}: not a 1-D run")
        rid = f"{gid[:-3]}_ck{v}_1d"
        src, dst = runs / gid, runs / rid
        if dst.exists():
            raise SystemExit(f"{dst} exists; remove it first")
        cp = (src / "callphys.def").read_text()
        for k, want in MUST.items():
            if value(cp, k) != want:
                raise SystemExit(f"{src}: {k} = {value(cp, k)}, want {want}")
        cp = set_line(cp, "corrkdir", f"corrkdir   = {table}   # ExoMolOP H2O/CH4/NH3 + CIA, "
                                      "x_H2O 1e-7..0.5 (opacity/build_table.py)")
        cp = set_line(cp, "graybody", "graybody   = .false.                # correlated-k; CIA is in the table")
        dst.mkdir()
        for f in INPUTS:
            shutil.copy2(src / f, dst / f)
        if (src / "h2o_row.txt").is_file():  # absent in grey runs before Dec 2026 (liquid row)
            shutil.copy2(src / "h2o_row.txt", dst / "h2o_row.txt")
        spec = re.search(r"^stelspec_file\s*=\s*(\S+)", cp, re.M)  # absent in blackbody runs
        if spec:
            shutil.copy2(src / spec[1], dst / spec[1])
        (dst / "callphys.def").write_text(cp)
        m = json.loads((src / "manifest.json").read_text())
        m.update(run_id=rid, tier="sweep1d_ck", greybody=False, corrkdir=table, derived_from=gid,
                 notes=f"{m.get('notes', '')}; correlated-k twin of {gid}, far IR {v}")
        (dst / "manifest.json").write_text(json.dumps(m, indent=2) + "\n")
        ids.append(rid)
lst = runs / f"{a.name or a.grey_list.stem + '_ck'}.txt"
lst.write_text("\n".join(ids) + "\n")
print(f"wrote {len(ids)} run directories; list {lst}")
print(f"submit:  sbatch --array=0-{len(ids) - 1} --time=12:00:00 --job-name=mm_cksweep "
      f"--export=ALL,LIST={lst},NLEV=160 g1sweep_job.sh")
