"""Runs on the liquid and the ice-fit water row coexist: the shell blocks that keep them apart."""
import os
import re
import subprocess
from dataclasses import replace
from pathlib import Path

import pytest

from meromixis.pcm.deffiles import RunSpec, Star, h2o_row_line, one_d_twin, write_run_dir

REPO = Path(__file__).resolve().parents[1]
JOBS = [REPO / f"scripts/pcm/jobs/{n}_job.sh" for n in ("stageB", "g1sweep", "g1p", "g1e", "g23", "g3e")]
SPEC = "gj176_muscles_v22.txt"


def block(job: Path) -> str:
    """The lines that choose and check datagcm, from a job script."""
    return re.search(r"^# Each run reads the datagcm.*?stellar_spectra first\"; exit 1; }\n", job.read_text(), re.M | re.S)[0]


def build(pcm: Path):
    return subprocess.run(["bash", str(REPO / "scripts/pcm/make_datagcm_icefit.sh"), str(pcm)],
                          capture_output=True, text=True)


def choose(run: Path, pcm: Path, **env):
    """Run the block in a run directory; the datagcm it linked, or None if it stopped."""
    text = block(JOBS[0]).replace("/scratch/$USER/pcm", str(pcm))
    env = {k: v for k, v in os.environ.items() if k != "DATAGCM"} | env
    r = subprocess.run(["bash", "-uo", "pipefail", "-c", text], cwd=run, env=env, capture_output=True, text=True)
    return os.readlink(run / "datagcm") if r.returncode == 0 else None


@pytest.fixture
def pcm(tmp_path):
    old = tmp_path / "pcm/datagcm"
    (old / "corrk_data").mkdir(parents=True)
    (old / "table_tracers_condensable").write_text(f"# name\nCH4 delta_vapH=1.0\n{h2o_row_line('liquid')}\n")
    return tmp_path / "pcm"


def test_every_job_script_has_the_same_block():
    assert len({block(j) for j in JOBS}) == 1
    for j in JOBS:
        assert "pcm/datagcm datagcm" not in j.read_text() and "$P/datagcm" not in j.read_text()


def test_builder_leaves_the_liquid_datagcm_alone(pcm):
    before = (pcm / "datagcm/table_tracers_condensable").read_text()
    for _ in range(2):  # safe to run again
        r = build(pcm)
        assert r.returncode == 0, r.stderr
    new = pcm / "datagcm_icefit"
    assert (pcm / "datagcm/table_tracers_condensable").read_text() == before
    assert sorted(p.name for p in (pcm / "datagcm").iterdir()) == ["corrk_data", "table_tracers_condensable"]
    lines = (new / "table_tracers_condensable").read_text().splitlines()
    assert lines[:2] == before.splitlines()[:2] and "delta_vapH=48531.1" in lines[2] and len(lines) == 3
    assert (new / "stellar_spectra" / SPEC).read_bytes() == (REPO / "src/meromixis/data" / SPEC).read_bytes()
    (pcm / "datagcm/corrk_data/table").mkdir()
    assert (new / "corrk_data/table").is_dir()


def test_builder_stops_if_datagcm_lost_the_liquid_row(pcm):
    (pcm / "datagcm/table_tracers_condensable").write_text(h2o_row_line("icefit") + "\n")
    assert build(pcm).returncode == 1 and not (pcm / "datagcm_icefit").exists()


def test_each_run_gets_its_own_datagcm(pcm, tmp_path):
    base = one_d_twin(RunSpec())
    bb = Star(teff=3457.0, model="blackbody")
    new = write_run_dir(replace(base, run_id="new"), tmp_path)
    twin = write_run_dir(replace(base, run_id="twin", h2o_row="liquid", star=bb), tmp_path)
    old = write_run_dir(replace(base, run_id="old", h2o_row="liquid", star=bb), tmp_path)
    (old / "h2o_row.txt").unlink()  # as before Dec 2026
    assert choose(new, pcm) is None  # datagcm_icefit not made yet
    assert build(pcm).returncode == 0
    assert choose(new, pcm) == str(pcm / "datagcm_icefit")
    assert choose(twin, pcm) == choose(old, pcm) == str(pcm / "datagcm")
    # an override is used, but never with the wrong row or spectrum
    assert choose(new, pcm, DATAGCM=str(pcm / "datagcm")) is None
    assert choose(old, pcm, DATAGCM=str(pcm / "datagcm_icefit")) is None
    (pcm / "datagcm_icefit/stellar_spectra" / SPEC).write_text("another star\n")
    assert choose(new, pcm) is None


def test_a_run_is_not_rebuilt_on_the_other_row(tmp_path):
    old = replace(one_d_twin(RunSpec()), h2o_row="liquid")
    d = write_run_dir(old, tmp_path)
    write_run_dir(old, tmp_path)  # the same row may be rewritten
    with pytest.raises(FileExistsError, match="liquid"):
        write_run_dir(replace(old, h2o_row="icefit"), tmp_path)
    assert "delta_vapH=45038.2" in (d / "h2o_row.txt").read_text()
