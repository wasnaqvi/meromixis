"""Rerun or extend rcm1d runs of the correlated-k sweep (make_ck_sweep.py).

Two uses, both writing new run directories next to the originals, which stay untouched:

* --restart: continue a finished run from its restart.nc/restartfi.nc, copied to
  start.nc/startfi.nc (rcm1d reads both when run.def has restart=.true.; the physics reads
  the ground's soil temperatures from startfi.nc, so the ground keeps its stored heat).
  Day and time come from start.nc (read_time_from_start1D), so the new diagfi.nc Time
  carries on from the end of the source.  The source must have ended cleanly.
* without --restart: start again from the same start column.

Either way the run length becomes --years and tplanckmax is set.  The far-IR-filled runs
died when the 80-bar ground crossed the default tplanckmax of 1500 K (abort_physic exits 0,
so Slurm still reports COMPLETED); the tables reach 2000 K.

    python make_ck_extend.py --list runs/sweep_t90_lid_L160_Z100_ck.txt --rad none \\
        --restart --years 300 --suffix x300
    python make_ck_extend.py --list runs/sweep_t90_lid_L160_Z100_ck.txt --rad fill \\
        --years 300 --suffix tp2000

Writes a list file (source list stem + _<suffix>) for g1sweep_job.sh.
"""
import argparse
import json
import math
import re
import shutil
from pathlib import Path

INPUTS = ("callphys.def", "diagfi.def", "gases.def", "manifest.json", "planet_constants.txt",
          "profile", "profile_H2O_vap", "rcm1d.def", "run.def", "traceur.def", "z2sig.def")
DONE = b"everything is cool"


def set_line(text: str, key: str, line: str, append: bool = False) -> str:
    new, n = re.subn(rf"^{re.escape(key)}\s*=.*$", line, text, flags=re.M)
    if n == 0 and append:
        return text.rstrip("\n") + "\n" + line + "\n"
    if n != 1:
        raise SystemExit(f"{key}: {n} lines")
    return new


def ended_cleanly(log: Path) -> bool:
    with open(log, "rb") as f:
        f.seek(0, 2)
        f.seek(max(0, f.tell() - 4096))
        return DONE in f.read()


ap = argparse.ArgumentParser()
ap.add_argument("--list", type=Path, required=True, help="run list of the sweep to rerun or extend")
ap.add_argument("--rad", nargs="+", choices=("fill", "none"), default=["fill", "none"])
ap.add_argument("--restart", action="store_true", help="continue from the runs' restart files")
ap.add_argument("--years", type=float, required=True, help="length of the new run")
ap.add_argument("--tplanckmax", type=float, default=2000.0, help="K")
ap.add_argument("--suffix", required=True, help="added before _1d in each new id, e.g. x300")
a = ap.parse_args()

if not re.fullmatch(r"[a-z]+\d+", a.suffix):
    raise SystemExit("--suffix must be letters then digits, e.g. x300")
runs = a.list.parent
ndt = round(a.years * 365)
ids = []
for sid in a.list.read_text().split():
    if not any(sid.endswith(f"_ck{r}_1d") for r in a.rad):
        continue
    rid = f"{sid[:-3]}_{a.suffix}_1d"
    src, dst = runs / sid, runs / rid
    if dst.exists():
        raise SystemExit(f"{dst} exists; remove it first")
    if a.restart:
        missing = [f for f in ("restart.nc", "restartfi.nc", "lrun_g1") if not (src / f).is_file()]
        if missing or not ended_cleanly(src / "lrun_g1"):
            raise SystemExit(f"{src}: did not end cleanly ({', '.join(missing) or 'no done line'})")
    rd = set_line((src / "rcm1d.def").read_text(), "ndt",
                  f"ndt        = {ndt}   # {a.years:g} yr")
    cp = set_line((src / "callphys.def").read_text(), "tplanckmax",
                  f"tplanckmax = {a.tplanckmax:.1f}   # K; default 1500 aborts when the 80-bar ground passes it",
                  append=True)
    run = set_line((src / "run.def").read_text(), "restart",
                   f"restart={'.true.' if a.restart else '.false.'}")
    if a.restart:  # else day0 = 0 against the physics' own day in startfi.nc: abort
        run = set_line(run, "read_time_from_start1D", "read_time_from_start1D=.true.", append=True)
    dst.mkdir()
    for f in INPUTS:
        shutil.copy2(src / f, dst / f)
    if (src / "h2o_row.txt").is_file():  # absent before Dec 2026: the job then uses the liquid row
        shutil.copy2(src / "h2o_row.txt", dst / "h2o_row.txt")
    spec = re.search(r"^stelspec_file\s*=\s*(\S+)", cp, re.M)  # absent in blackbody runs
    if spec:
        shutil.copy2(src / spec[1], dst / spec[1])
    (dst / "rcm1d.def").write_text(rd)
    (dst / "callphys.def").write_text(cp)
    (dst / "run.def").write_text(run)
    if a.restart:
        shutil.copy2(src / "restart.nc", dst / "start.nc")
        shutil.copy2(src / "restartfi.nc", dst / "startfi.nc")
    m = json.loads((src / "manifest.json").read_text())
    how = f"continued from the end of {sid}" if a.restart else f"rerun of {sid}"
    m.update(run_id=rid, tier="sweep1d_ck_ext" if a.restart else "sweep1d_ck_rerun", derived_from=sid,
             restart=a.restart, ndt_days=ndt, tplanckmax=a.tplanckmax,
             notes=f"{m.get('notes', '')}; {how}, {a.years:g} yr, tplanckmax {a.tplanckmax:g} K")
    (dst / "manifest.json").write_text(json.dumps(m, indent=2) + "\n")
    ids.append(rid)
if not ids:
    raise SystemExit("no runs matched")
lst = runs / f"{a.list.stem}_{a.suffix}.txt"
lst.write_text("\n".join(ids) + "\n")
hours = 7.2 * a.years / 100
print(f"wrote {len(ids)} run directories; list {lst}")
print(f"submit:  sbatch --array=0-{len(ids) - 1} --time={math.ceil(hours * 1.1)}:00:00 --job-name=mm_ck{a.suffix} "
      f"--export=ALL,LIST={lst},NLEV=160 g1sweep_job.sh")
