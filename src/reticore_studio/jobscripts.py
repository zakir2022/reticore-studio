# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Submit scripts for running a saved job folder on a cluster.

When a job folder is saved with a cluster request, Studio writes a batch
script next to the inputs (``run.slurm``, ``run.pbs`` or ``run.sge``) that
asks the scheduler for the resources and starts the program the way that
program expects to be started:

* VASP, Quantum ESPRESSO, CP2K and Siesta run under MPI (``srun`` on SLURM,
  ``mpirun`` elsewhere) and may span several nodes.
* ORCA starts its own MPI processes, so it is called by its full path (as the
  ORCA manual requires for parallel runs) on one node, and the input's
  ``%pal nprocs`` and ``%maxcore`` are set from the same request.
* Gaussian is a shared-memory program: one task with N cores, and
  ``%nprocshared`` / ``%mem`` set from the request with headroom left for the
  program itself.
* GAMESS runs through ``rungms`` with the core count, and ``MWORDS`` is sized
  to fit the memory per core.
* Jaguar runs through ``$SCHRODINGER/jaguar run ... -PARALLEL N -WAIT`` and
  QuantumATK through its bundled ``mpiexec.hydra`` and ``atkpython``.

Cluster settings are kept as named profiles in a small JSON file, so each
cluster is filled in once.
"""

from __future__ import annotations

import json
import os
import re
import sys
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path, PurePosixPath

#: Scheduler key -> (label, script file name).
SCHEDULERS = {
    "slurm": ("SLURM", "run.slurm"),
    "pbs": ("PBS Pro (select=)", "run.pbs"),
    "torque": ("PBS/Torque (nodes=:ppn=)", "run.pbs"),
    "sge": ("SGE / Grid Engine", "run.sge"),
}

#: Share of the requested memory handed to the program. Programs need memory
#: of their own on top of what %maxcore / %mem / MWORDS ask for, and a job that
#: goes over its request is killed by the scheduler.
ORCA_MEM_SHARE = 0.75  # ORCA manual: %maxcore about 75 % of the memory per core
GAUSSIAN_MEM_SHARE = 0.85
GAMESS_MEM_SHARE = 0.75


@dataclass(frozen=True)
class RunSpec:
    """How a program is started inside a batch job."""

    label: str
    exe: str  # default executable
    command: str  # template; {exe} {mpi} {np} {inp} {stem} {version}
    layout: str  # "mpi" (ranks over nodes), "procs" (N processes, one node), "threads" (1 task x N cores)
    input_suffix: str | None = None  # main input file, found by suffix
    input_name: str | None = None  # or by exact name
    mpi: str | None = None  # fixed launcher, e.g. QuantumATK's own mpiexec.hydra
    notes: tuple[str, ...] = ()


PROGRAMS: dict[str, RunSpec] = {
    "vasp": RunSpec(
        "VASP", "vasp_std", "{mpi} {exe} > vasp.out", "mpi",
        notes=("Use vasp_gam for Gamma-only k-points or vasp_ncl for spin-orbit.",),
    ),
    "qe": RunSpec("Quantum ESPRESSO", "pw.x", "{mpi} {exe} -in {inp} > {stem}.out", "mpi", input_name="pw.in"),
    "cp2k": RunSpec("CP2K", "cp2k.psmp", "{mpi} {exe} -i {inp} -o {stem}.out", "mpi", input_suffix=".inp"),
    "siesta": RunSpec("Siesta", "siesta", "{mpi} {exe} < {inp} > {stem}.out", "mpi", input_suffix=".fdf"),
    "orca": RunSpec(
        "ORCA", "/opt/orca/orca", '"{exe}" {inp} > {stem}.out', "procs", input_suffix=".inp",
        notes=(
            "ORCA must be called by its full path for parallel runs, and the OpenMPI "
            "version it was built against must be loaded.",
        ),
    ),
    "gaussian": RunSpec("Gaussian", "g16", "{exe} < {inp} > {stem}.log", "threads", input_suffix=".gjf"),
    "gamess": RunSpec("GAMESS", "rungms", "{exe} {stem} {version} {np} > {stem}.log", "procs", input_suffix=".inp"),
    "jaguar": RunSpec(
        "Jaguar", "$SCHRODINGER/jaguar",
        '"{exe}" run {inp} -PARALLEL {np} -HOST localhost:{np} -WAIT', "threads", input_suffix=".in",
    ),
    "quantumatk": RunSpec(
        "QuantumATK", "atkpython", "{mpi} {exe} {inp} > {stem}.log", "mpi", input_suffix=".py",
        mpi="mpiexec.hydra -n {np}",
        notes=("QuantumATK ships its own Intel MPI: put its bin folder on PATH in the setup lines.",),
    ),
}
PROGRAMS["atk"] = PROGRAMS["quantumatk"]


@dataclass
class ClusterProfile:
    """One cluster's settings, as the user fills them in once."""

    name: str = "My cluster"
    scheduler: str = "slurm"
    partition: str = ""  # SLURM partition / PBS or SGE queue
    account: str = ""  # project or allocation to charge
    nodes: int = 1
    cores: int = 4  # cores per node
    mem_gb: float = 8.0  # memory per node, in GB
    walltime: str = "24:00:00"
    mpi: str = "auto"  # auto | srun | mpirun
    modules: str = ""  # lines for every job, e.g. "module purge"
    setup: str = ""  # any other shell lines run before the program
    directives: str = ""  # extra scheduler lines, e.g. "#SBATCH --qos=normal"
    pe: str = "smp"  # SGE parallel environment
    gamess_version: str = "00"
    executables: dict[str, str] = field(default_factory=dict)  # program -> path
    program_modules: dict[str, str] = field(default_factory=dict)  # program -> "module load ..." lines
    email: str = ""

    @classmethod
    def from_dict(cls, d: dict | None) -> "ClusterProfile":
        d = dict(d or {})
        known = {f.name for f in fields(cls)}
        p = cls(**{k: v for k, v in d.items() if k in known and v is not None})
        p.validate()
        return p

    def to_dict(self) -> dict:
        return asdict(self)

    def validate(self) -> None:
        self.name = str(self.name).strip() or "My cluster"
        self.scheduler = str(self.scheduler).lower()
        if self.scheduler not in SCHEDULERS:
            raise ValueError(f"Unknown scheduler {self.scheduler!r}; use one of {', '.join(SCHEDULERS)}")
        if self.mpi not in ("auto", "srun", "mpirun"):
            raise ValueError("MPI launcher must be auto, srun or mpirun")
        try:
            self.nodes = int(self.nodes)
            self.cores = int(self.cores)
            self.mem_gb = float(self.mem_gb)
        except (TypeError, ValueError) as exc:
            raise ValueError("Nodes, cores and memory must be numbers") from exc
        if self.nodes < 1 or self.cores < 1:
            raise ValueError("Nodes and cores per node must be at least 1")
        if self.mem_gb <= 0:
            raise ValueError("Memory per node must be more than 0 GB")
        walltime_seconds(self.walltime)
        self.executables = {str(k): str(v).strip() for k, v in dict(self.executables or {}).items() if str(v).strip()}
        self.program_modules = {
            str(k): str(v).strip() for k, v in dict(self.program_modules or {}).items() if str(v).strip()
        }
        for key in ("partition", "account", "pe", "gamess_version", "email"):
            value = str(getattr(self, key) or "").strip()
            if re.search(r"[\s;&|`$<>]", value):
                raise ValueError(f"{key.replace('_', ' ').capitalize()} must be a single word: {value!r}")
            setattr(self, key, value)


# --------------------------------------------------------------------------- resources


def walltime_seconds(text: str) -> int:
    """Seconds in ``HH:MM:SS``, ``HH:MM`` or ``D-HH:MM:SS``."""
    t = str(text).strip()
    m = re.fullmatch(r"(?:(\d+)-)?(\d+):(\d{1,2})(?::(\d{1,2}))?", t)
    if not m:
        raise ValueError(f"Wall time {text!r} is not HH:MM:SS (or D-HH:MM:SS)")
    days, hours, minutes, seconds = (int(x) if x else 0 for x in m.groups())
    if minutes > 59 or seconds > 59:
        raise ValueError(f"Wall time {text!r} has more than 59 minutes or seconds")
    total = ((days * 24 + hours) * 60 + minutes) * 60 + seconds
    if total <= 0:
        raise ValueError("Wall time must be more than zero")
    return total


def _hms(seconds: int) -> str:
    return f"{seconds // 3600:02d}:{seconds % 3600 // 60:02d}:{seconds % 60:02d}"


def spec(program: str) -> RunSpec:
    try:
        return PROGRAMS[program.lower()]
    except KeyError as exc:
        raise ValueError(f"No cluster run command for program {program!r}") from exc


@dataclass(frozen=True)
class Resources:
    """What the job asks for, after the program's limits are applied."""

    nodes: int
    cores: int  # per node
    mem_mb: int  # per node
    notes: tuple[str, ...] = ()

    @property
    def total_cores(self) -> int:
        return self.nodes * self.cores

    @property
    def mem_per_core_mb(self) -> int:
        return self.mem_mb // self.cores


def resources(program: str, profile: ClusterProfile) -> Resources:
    s = spec(program)
    nodes, notes = profile.nodes, []
    if s.layout != "mpi" and nodes > 1:
        notes.append(f"{s.label} runs on a single node here, so the job asks for 1 node, not {nodes}.")
        nodes = 1
    return Resources(nodes, profile.cores, int(round(profile.mem_gb * 1024)), tuple(notes))


def input_settings(program: str, profile: ClusterProfile) -> dict:
    """Input-file settings that must agree with the cluster request.

    Returns the keyword arguments the reticore writers take: ``nprocs`` and
    ``maxcore`` (MB per core) for ORCA, ``nprocs`` and ``mem`` for Gaussian,
    ``mwords`` for GAMESS; an empty dict for programs whose parallel setup
    lives only in the submit script.
    """
    r = resources(program, profile)
    prog = program.lower()
    if prog == "orca":
        return {"nprocs": r.cores, "maxcore": max(100, int(r.mem_per_core_mb * ORCA_MEM_SHARE))}
    if prog == "gaussian":
        return {"nprocs": r.cores, "mem": f"{max(100, int(r.mem_mb * GAUSSIAN_MEM_SHARE))}MB"}
    if prog == "gamess":
        # one MWORD is 10**6 eight-byte words: 8 MB, allocated by every process
        return {"mwords": max(1, int(r.mem_per_core_mb * GAMESS_MEM_SHARE / 8))}
    return {}


# --------------------------------------------------------------------------- script


def main_input(program: str, filenames) -> str | None:
    """The file the program is started on, picked from the job folder."""
    s = spec(program)
    names = sorted(str(PurePosixPath(n)) for n in filenames)
    if s.input_name:
        return s.input_name if s.input_name in names else None
    if s.input_suffix:
        top = [n for n in names if "/" not in n and n.lower().endswith(s.input_suffix)]
        return top[0] if top else None
    return None


def _job_name(name: str, scheduler: str) -> str:
    clean = re.sub(r"[^A-Za-z0-9_.-]", "_", name or "job").strip("._-") or "job"
    if not clean[0].isalpha():
        clean = "j" + clean
    return clean[:15] if scheduler in ("pbs", "torque", "sge") else clean[:64]


def _directives(profile: ClusterProfile, s: RunSpec, r: Resources, job: str) -> list[str]:
    sched = profile.scheduler
    wall = _hms(walltime_seconds(profile.walltime))
    # "mpi" and "procs" ask for one task per core; "threads" for one task with all cores
    ranks, threads = (1, r.cores) if s.layout == "threads" else (r.cores, 1)
    out: list[str] = []
    if sched == "slurm":
        out += [f"#SBATCH --job-name={job}", f"#SBATCH --nodes={r.nodes}"]
        out += [f"#SBATCH --ntasks-per-node={ranks}", f"#SBATCH --cpus-per-task={threads}"]
        out += [f"#SBATCH --mem={r.mem_mb}M", f"#SBATCH --time={wall}"]
        if profile.partition:
            out.append(f"#SBATCH --partition={profile.partition}")
        if profile.account:
            out.append(f"#SBATCH --account={profile.account}")
        if profile.email:
            out += [f"#SBATCH --mail-user={profile.email}", "#SBATCH --mail-type=END,FAIL"]
        out += ["#SBATCH --output=%x-%j.out", "#SBATCH --error=%x-%j.err"]
    elif sched == "pbs":
        sel = f"select={r.nodes}:ncpus={r.cores}:mpiprocs={ranks}:mem={r.mem_mb}mb"
        if threads > 1:
            sel += f":ompthreads={threads}"
        out += [f"#PBS -N {job}", f"#PBS -l {sel}", f"#PBS -l walltime={wall}", "#PBS -j oe"]
        if profile.partition:
            out.append(f"#PBS -q {profile.partition}")
        if profile.account:
            out.append(f"#PBS -A {profile.account}")
        if profile.email:
            out += [f"#PBS -M {profile.email}", "#PBS -m ae"]
    elif sched == "torque":
        out += [f"#PBS -N {job}", f"#PBS -l nodes={r.nodes}:ppn={r.cores}"]
        out += [f"#PBS -l mem={r.mem_mb * r.nodes}mb", f"#PBS -l walltime={wall}", "#PBS -j oe"]
        if profile.partition:
            out.append(f"#PBS -q {profile.partition}")
        if profile.account:
            out.append(f"#PBS -A {profile.account}")
        if profile.email:
            out += [f"#PBS -M {profile.email}", "#PBS -m ae"]
    else:  # sge: memory is asked per slot
        slots = r.nodes * r.cores
        out += ["#$ -S /bin/bash", f"#$ -N {job}", "#$ -cwd", "#$ -j y"]
        out += [f"#$ -pe {profile.pe or 'smp'} {slots}", f"#$ -l h_rt={wall}"]
        out.append(f"#$ -l h_vmem={r.mem_mb // r.cores}M")
        if profile.partition:
            out.append(f"#$ -q {profile.partition}")
        if profile.account:
            out.append(f"#$ -P {profile.account}")
        if profile.email:
            out += [f"#$ -M {profile.email}", "#$ -m ae"]
    out += [ln.rstrip() for ln in profile.directives.splitlines() if ln.strip()]
    return out


def _mpi(profile: ClusterProfile, s: RunSpec) -> str:
    if s.mpi:
        return s.mpi.format(np="$NP")
    launcher = profile.mpi
    if launcher == "auto":
        launcher = "srun" if profile.scheduler == "slurm" else "mpirun"
    return "srun" if launcher == "srun" else "mpirun -np $NP"


def write_script(program: str, profile: ClusterProfile, filenames, job_name: str = "job") -> tuple[str, str, list[str]]:
    """Return ``(file name, script text, notes)`` for a job folder.

    ``filenames`` are the files in the job folder (relative names), used to
    find the input the program is started on.
    """
    profile.validate()
    prog = "quantumatk" if program.lower() == "atk" else program.lower()
    s = spec(prog)
    r = resources(prog, profile)
    notes = list(r.notes) + list(s.notes)
    if profile.scheduler == "sge" and r.nodes > 1 and profile.pe in ("smp", "shm", "threaded"):
        notes.append(
            f"The SGE parallel environment {profile.pe!r} keeps a job on one node; "
            "pick your cluster's MPI environment (often mpi or orte) for more than one node."
        )
    inp = main_input(prog, filenames)
    if inp is None and (s.input_suffix or s.input_name):
        raise ValueError(f"No {s.label} input file found in the job folder")
    stem = PurePosixPath(inp).stem if inp else "job"
    exe = profile.executables.get(prog) or s.exe
    if prog == "orca" and not (exe.startswith("/") or exe.startswith("$") or re.match(r"^[A-Za-z]:[\\/]", exe)):
        notes.append("Give ORCA's full path (e.g. /opt/orca/orca): parallel ORCA fails when started from PATH.")
    command = s.command.format(
        exe=exe, mpi=_mpi(profile, s), np="$NP", inp=inp or "", stem=stem, version=profile.gamess_version or "00"
    )
    sched = profile.scheduler
    fname = SCHEDULERS[sched][1]
    workdir = {"slurm": '"$SLURM_SUBMIT_DIR"', "pbs": '"$PBS_O_WORKDIR"', "torque": '"$PBS_O_WORKDIR"', "sge": '"$SGE_O_WORKDIR"'}[sched]
    submit = {"slurm": "sbatch", "pbs": "qsub", "torque": "qsub", "sge": "qsub"}[sched]

    lines = ["#!/bin/bash"]
    lines += _directives(profile, s, r, _job_name(job_name, sched))
    lines += [
        "",
        f"# {s.label} job written by Reticore Studio. Submit with: {submit} {fname}",
        f"# Asks for {r.nodes} node(s) x {r.cores} cores and {r.mem_mb} MB per node.",
        "set -eo pipefail",
        f"cd {workdir}",
        "",
    ]
    mod_text = profile.modules + "\n" + profile.program_modules.get(prog, "")
    mods = [ln.rstrip() for ln in mod_text.splitlines() if ln.strip()]
    if mods:
        lines += ["# software", *mods, ""]
    setup = [ln.rstrip() for ln in profile.setup.splitlines() if ln.strip()]
    if setup:
        lines += setup + [""]
    threads = r.cores if s.layout == "threads" else 1
    lines += [f"NP={r.total_cores if s.layout == 'mpi' else r.cores}", f"export OMP_NUM_THREADS={threads}"]
    if prog == "gaussian":
        lines.append('export GAUSS_SCRDIR="${GAUSS_SCRDIR:-${TMPDIR:-$PWD}}"')
    if prog == "orca":
        lines.append('export PATH="$(dirname "' + exe + '"):$PATH"')
        lines.append('export LD_LIBRARY_PATH="$(dirname "' + exe + '"):${LD_LIBRARY_PATH:-}"')
    lines += ["", command, ""]
    return fname, "\n".join(lines), notes


# --------------------------------------------------------------------------- profiles


def config_dir() -> Path:
    """Where Studio keeps its settings on this computer."""
    env = os.environ.get("RETICORE_STUDIO_CONFIG")
    if env:
        return Path(env)
    if sys.platform.startswith("win"):
        return Path(os.environ.get("APPDATA") or Path.home() / "AppData" / "Roaming") / "Reticore Studio"
    if sys.platform == "darwin":
        return Path.home() / "Library" / "Application Support" / "Reticore Studio"
    return Path(os.environ.get("XDG_CONFIG_HOME") or Path.home() / ".config") / "reticore-studio"


class ProfileStore:
    """Named cluster profiles in ``clusters.json``."""

    def __init__(self, directory: Path | None = None):
        self.path = Path(directory or config_dir()) / "clusters.json"

    def _read(self) -> dict:
        try:
            data = json.loads(self.path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return {"last": None, "profiles": {}}
        if not isinstance(data, dict) or not isinstance(data.get("profiles"), dict):
            return {"last": None, "profiles": {}}
        return data

    def _write(self, data: dict) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(data, indent=2), encoding="utf-8")
        tmp.replace(self.path)

    def list(self) -> dict:
        data = self._read()
        profiles = []
        for d in data["profiles"].values():
            try:
                profiles.append(ClusterProfile.from_dict(d).to_dict())
            except (TypeError, ValueError):
                continue  # skip a hand-edited entry that no longer reads
        return {"last": data.get("last"), "profiles": sorted(profiles, key=lambda p: p["name"].lower())}

    def save(self, profile: ClusterProfile) -> dict:
        profile.validate()
        data = self._read()
        data["profiles"][profile.name] = profile.to_dict()
        data["last"] = profile.name
        self._write(data)
        return self.list()

    def delete(self, name: str) -> dict:
        data = self._read()
        if name not in data["profiles"]:
            raise KeyError(name)
        del data["profiles"][name]
        if data.get("last") == name:
            data["last"] = None
        self._write(data)
        return self.list()
