# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Cluster submit scripts: scheduler headers, run commands and input consistency."""

import base64
import io
import re
import zipfile

import pytest
from fastapi.testclient import TestClient

from reticore_studio import jobscripts as js
from reticore_studio.app import create_app

WATER = {
    "name": "water",
    "symbols": ["O", "H", "H"],
    "positions": [[0, 0, 0.117], [0, 0.757, -0.469], [0, -0.757, -0.469]],
    "cell": None,
    "pbc": False,
}

FILES = {
    "vasp": ["INCAR", "KPOINTS", "POSCAR"],
    "qe": ["pw.in"],
    "cp2k": ["cp2k.inp"],
    "siesta": ["mof.fdf", "run_siesta.sh"],
    "orca": ["mol.inp"],
    "gaussian": ["mol.gjf"],
    "gamess": ["mol.inp"],
    "jaguar": ["mol.in"],
    "quantumatk": ["mof.py"],
}


def profile(**kw):
    base = {"scheduler": "slurm", "nodes": 1, "cores": 8, "mem_gb": 32, "walltime": "24:00:00"}
    base.update(kw)
    return js.ClusterProfile.from_dict(base)


@pytest.fixture()
def client(tmp_path):
    return TestClient(create_app(config_dir=tmp_path))


# ------------------------------------------------------------------ module


@pytest.mark.parametrize("sched", list(js.SCHEDULERS))
@pytest.mark.parametrize("prog", list(FILES))
def test_every_program_and_scheduler(prog, sched):
    name, text, _ = js.write_script(prog, profile(scheduler=sched), FILES[prog], "job")
    assert name == js.SCHEDULERS[sched][1]
    assert text.startswith("#!/bin/bash\n")
    prefix = {"slurm": "#SBATCH", "pbs": "#PBS", "torque": "#PBS", "sge": "#$"}[sched]
    assert f"{prefix} " in text
    assert "24:00:00" in text
    assert text.rstrip().splitlines()[-1].strip()  # ends with the run command


def test_slurm_mpi_header_and_srun():
    p = profile(nodes=2, cores=32, mem_gb=128, partition="cpu", account="chem01")
    _, text, _ = js.write_script("vasp", p, FILES["vasp"], "Cu MOF")
    for line in (
        "#SBATCH --job-name=Cu_MOF",
        "#SBATCH --nodes=2",
        "#SBATCH --ntasks-per-node=32",
        "#SBATCH --cpus-per-task=1",
        "#SBATCH --mem=131072M",
        "#SBATCH --partition=cpu",
        "#SBATCH --account=chem01",
        "NP=64",
        "srun vasp_std > vasp.out",
        'cd "$SLURM_SUBMIT_DIR"',
    ):
        assert line in text.splitlines(), line


def test_mpirun_on_pbs_and_when_chosen():
    _, text, _ = js.write_script("qe", profile(scheduler="pbs", nodes=2), ["pw.in"])
    assert "mpirun -np $NP pw.x -in pw.in > pw.out" in text
    assert "#PBS -l select=2:ncpus=8:mpiprocs=8:mem=32768mb" in text
    assert 'cd "$PBS_O_WORKDIR"' in text
    _, text, _ = js.write_script("cp2k", profile(mpi="mpirun"), ["cp2k.inp"])
    assert "mpirun -np $NP cp2k.psmp -i cp2k.inp -o cp2k.out" in text


def test_torque_and_sge_headers():
    _, text, _ = js.write_script("vasp", profile(scheduler="torque", nodes=2, cores=16, mem_gb=64), FILES["vasp"])
    assert "#PBS -l nodes=2:ppn=16" in text
    assert "#PBS -l mem=131072mb" in text  # Torque mem is for the whole job
    _, text, notes = js.write_script("vasp", profile(scheduler="sge", nodes=2, cores=16, mem_gb=64), FILES["vasp"])
    assert "#$ -pe smp 32" in text
    assert "#$ -l h_vmem=4096M" in text  # per slot
    assert any("parallel environment" in n for n in notes)


def test_orca_full_path_single_node():
    p = profile(nodes=3, cores=16, mem_gb=64, executables={"orca": "/apps/orca/6.0.1/orca"})
    _, text, notes = js.write_script("orca", p, ["mol.inp"])
    assert '"/apps/orca/6.0.1/orca" mol.inp > mol.out' in text
    assert "#SBATCH --nodes=1" in text and "#SBATCH --ntasks-per-node=16" in text
    assert "srun" not in text and "mpirun" not in text
    assert any("single node" in n for n in notes)
    _, _, notes = js.write_script("orca", profile(executables={"orca": "orca"}), ["mol.inp"])
    assert any("full path" in n for n in notes)


def test_gaussian_threads_and_scratch():
    _, text, _ = js.write_script("gaussian", profile(cores=12), ["mol.gjf"])
    assert "#SBATCH --ntasks-per-node=1" in text and "#SBATCH --cpus-per-task=12" in text
    assert "g16 < mol.gjf > mol.log" in text
    assert "GAUSS_SCRDIR" in text


def test_gamess_rungms_and_version():
    _, text, _ = js.write_script("gamess", profile(cores=8, gamess_version="01"), ["mol.inp"])
    assert "rungms mol 01 $NP > mol.log" in text


def test_jaguar_and_quantumatk_commands():
    _, text, _ = js.write_script("jaguar", profile(cores=8), ["mol.in"])
    assert '"$SCHRODINGER/jaguar" run mol.in -PARALLEL $NP -HOST localhost:$NP -WAIT' in text
    _, text, _ = js.write_script("atk", profile(nodes=2), ["mof.py"])
    assert "mpiexec.hydra -n $NP atkpython mof.py > mof.log" in text and "NP=16" in text
    _, text, _ = js.write_script("siesta", profile(), FILES["siesta"])
    assert "srun siesta < mof.fdf > mof.out" in text


def test_modules_setup_and_directives():
    p = profile(
        modules="module purge",
        program_modules={"vasp": "module load vasp/6.4.3", "orca": "module load orca/6"},
        setup="ulimit -s unlimited",
        directives="#SBATCH --qos=long",
        email="me@uni.edu",
    )
    _, text, _ = js.write_script("vasp", p, FILES["vasp"])
    lines = text.splitlines()
    assert lines.index("module purge") < lines.index("module load vasp/6.4.3") < lines.index("srun vasp_std > vasp.out")
    assert "module load orca/6" not in text
    assert "ulimit -s unlimited" in lines and "#SBATCH --qos=long" in lines
    assert "#SBATCH --mail-user=me@uni.edu" in lines


def test_input_settings_match_request():
    p = profile(cores=16, mem_gb=64)  # 4096 MB per core
    assert js.input_settings("orca", p) == {"nprocs": 16, "maxcore": 3072}
    g = js.input_settings("gaussian", p)
    assert g["nprocs"] == 16 and int(g["mem"][:-2]) < 64 * 1024
    assert js.input_settings("gamess", p) == {"mwords": 384}  # 384 MW x 8 MB = 3 GB per process
    assert js.input_settings("vasp", p) == {}


@pytest.mark.parametrize(
    "bad",
    [
        {"scheduler": "lsf"},
        {"cores": 0},
        {"mem_gb": -1},
        {"walltime": "tomorrow"},
        {"walltime": "10:75:00"},
        {"partition": "cpu; rm -rf ~"},
        {"mpi": "aprun"},
    ],
)
def test_bad_profiles(bad):
    with pytest.raises(ValueError):
        profile(**bad)


def test_walltime_forms():
    assert js.walltime_seconds("2-00:00:00") == 48 * 3600
    assert js.walltime_seconds("1:30") == 5400
    _, text, _ = js.write_script("vasp", profile(walltime="2-00:00:00"), FILES["vasp"])
    assert "#SBATCH --time=48:00:00" in text


def test_missing_input_is_an_error():
    with pytest.raises(ValueError):
        js.write_script("orca", profile(), ["notes.txt"])


def test_profile_store(tmp_path):
    store = js.ProfileStore(tmp_path)
    assert store.list() == {"last": None, "profiles": []}
    store.save(profile(name="Hawk", partition="compute"))
    out = store.save(profile(name="Aire", scheduler="sge"))
    assert [p["name"] for p in out["profiles"]] == ["Aire", "Hawk"] and out["last"] == "Aire"
    assert js.ProfileStore(tmp_path).list()["profiles"][1]["partition"] == "compute"
    out = store.delete("Aire")
    assert [p["name"] for p in out["profiles"]] == ["Hawk"] and out["last"] is None
    (tmp_path / "clusters.json").write_text("not json")
    assert store.list()["profiles"] == []


# ------------------------------------------------------------------ API


def test_info_lists_schedulers(client):
    info = client.get("/api/info").json()
    assert set(info["schedulers"]) == {"slurm", "pbs", "torque", "sge"}
    assert info["cluster_programs"]["orca"]["layout"] == "procs"


def test_cluster_profiles_api(client):
    r = client.post("/api/clusters", json={"profile": {"name": "Hawk", "cores": 40, "mem_gb": 180}})
    assert r.status_code == 200 and r.json()["last"] == "Hawk"
    assert client.get("/api/clusters").json()["profiles"][0]["cores"] == 40
    assert client.post("/api/clusters", json={"profile": {"name": "x", "scheduler": "nope"}}).status_code == 400
    assert client.delete("/api/clusters/Hawk").status_code == 200
    assert client.delete("/api/clusters/Hawk").status_code == 404


@pytest.mark.parametrize("prog", ["orca", "gaussian", "gamess"])
def test_inputs_with_cluster_agree(client, prog):
    cluster = {"scheduler": "slurm", "cores": 16, "mem_gb": 64, "executables": {"orca": "/opt/orca/orca"}}
    r = client.post("/api/inputs", json={"structure": WATER, "program": prog, "options": {"nprocs": 4, "cluster": cluster}})
    assert r.status_code == 200, r.text
    files = r.json()["files"]
    script = files["run.slurm"]
    inp = next(v for k, v in files.items() if k != "run.slurm")
    if prog == "orca":
        assert "%pal nprocs 16 end" in inp and "%maxcore 3072" in inp
        assert "#SBATCH --ntasks-per-node=16" in script
        maxcore = int(re.search(r"%maxcore (\d+)", inp).group(1))
        assert maxcore * 16 <= 64 * 1024
    elif prog == "gaussian":
        assert "%nprocshared=16" in inp and "#SBATCH --cpus-per-task=16" in script
        mem = int(re.search(r"%mem=(\d+)MB", inp).group(1))
        assert mem < 64 * 1024
    else:
        mwords = int(re.search(r"MWORDS=(\d+)", inp).group(1))
        assert mwords * 8 * 16 <= 64 * 1024
        assert "rungms water 00 $NP" in script


def test_inputs_without_cluster_unchanged(client):
    r = client.post("/api/inputs", json={"structure": WATER, "program": "orca", "options": {"nprocs": 4}})
    files = r.json()["files"]
    assert list(files) == ["water.inp"] and "%pal nprocs 4 end" in files["water.inp"]


def test_zip_contains_executable_script(client):
    s = client.get("/api/example/porphine").json()
    s = {k: s[k] for k in ("name", "symbols", "positions", "cell", "pbc")}
    r = client.post("/api/inputs/zip", json={"structure": s, "program": "vasp", "options": {"cluster": {"scheduler": "pbs"}}})
    assert r.status_code == 200, r.text
    zf = zipfile.ZipFile(io.BytesIO(base64.b64decode(r.json()["content_b64"])))
    info = next(i for i in zf.infolist() if i.filename.endswith("run.pbs"))
    assert (info.external_attr >> 16) & 0o111
    assert "mpirun -np $NP vasp_std" in zf.read(info).decode()


def test_bad_cluster_in_inputs(client):
    r = client.post("/api/inputs", json={"structure": WATER, "program": "orca", "options": {"cluster": {"cores": 0}}})
    assert r.status_code == 400


def test_jobscript_endpoint(client):
    r = client.post("/api/jobscript", json={"program": "orca", "files": ["a.inp"], "profile": {"cores": 4, "mem_gb": 16}})
    assert r.status_code == 200
    body = r.json()
    assert body["filename"] == "run.slurm" and body["input_settings"] == {"nprocs": 4, "maxcore": 3072}
