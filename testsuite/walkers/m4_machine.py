#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""One manager-selected machine for B14 and B15. No discovery or scheduling."""
import fcntl
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys

from science_plan import require

CARDS = {"nividia": ("a30",), "maksim": ("rtx 4060",),
         "julia2": ("l40", "l40s", "h100"), "helma": ("h100",)}
CC = {"a30": "cc80", "rtx 4060": "cc89", "l40": "cc89", "l40s": "cc89", "h100": "cc90"}


UUID = re.compile(r"GPU-[0-9a-fA-F]{8}(?:-[0-9a-fA-F]{4}){3}-[0-9a-fA-F]{12}")


def model(m):
    require(isinstance(m, dict) and all(isinstance(s, str) for s in m.values()), "invalid machine declaration")
    keys = {"host", "access", "card", "driver"}
    if m.get("access") == "ssh":
        keys.add("uuid")
    require(set(m) == keys, "expected " + ", ".join(sorted(keys)))
    host = m["host"]
    require(host in CARDS and m["access"] == ("ssh" if host in ("nividia", "maksim") else "batch"),
            "wrong host or access")
    require((m["access"] == "batch" or UUID.fullmatch(m["uuid"]))
            and re.fullmatch(r"\d+(?:\.\d+)*", m["driver"]), "expected full GPU UUID and driver")
    card = m["card"].lower()
    for name in CARDS[host]:
        if re.fullmatch(r"nvidia (?:geforce )?" + name + (r"(?: [a-z0-9 -]+)?" if name == "h100" else ""), card):
            return name
    raise ValueError("card does not belong to declared machine")


def folder(m):
    return Path.home() / ("alf-gpu" if m["host"] == "nividia" else "alf-gpu-check")


def slurm_node():
    env = os.environ
    here = platform.node().split(".")[0]
    require(env.get("SLURM_JOB_ID", "").isdigit() and here and "login" not in here.lower()
            and env.get("SLURMD_NODENAME") == env.get("SLURM_JOB_NODELIST") == here
            and env.get("SLURM_STEP_ID", "batch") == "batch"
            and env.get("SLURM_JOB_PARTITION", "").strip(), "need the allocated Slurm compute node")


def node(m):
    model(m)
    if m["access"] == "batch":
        slurm_node()
        visible = os.environ.get("CUDA_VISIBLE_DEVICES", "")
        index = os.environ.get("SLURM_JOB_GPUS", "")
        require(os.environ.get("SLURM_CLUSTER_NAME", "").lower() == m["host"] and index.isdigit()
                and (visible == index or UUID.fullmatch(visible)),
                "need one GPU on the declared Slurm compute node")


def current():
    m = json.loads(os.environ["M4_MACHINE"])
    node(m)
    return m


def check(m, place):
    """Validate a sealed observation without consulting the reviewing node."""
    model(m)
    require(isinstance(place, dict) and set(place) == {"node", "partition", "card", "uuid", "driver"}
            and all(isinstance(s, str) and s.strip() for s in place.values())
            and UUID.fullmatch(place["uuid"]) and place["card"] == m["card"] and place["driver"] == m["driver"]
            and (m["access"] == "batch" or place["uuid"] == m["uuid"]), "wrong declared GPU or missing allocation")
    return ", ".join(place[k] for k in ("card", "uuid", "driver"))


def allocation(m):
    # bind has verified this UUID against nvidia-smi and fixed it for all children.
    place = dict(node=platform.node(), partition=os.environ["SLURM_JOB_PARTITION"] if m["access"] == "batch" else "ssh",
                 card=m["card"], uuid=os.environ["CUDA_VISIBLE_DEVICES"], driver=m["driver"])
    check(m, place)
    return place


def inventory(index):
    selector = ["-i", index] if index else []
    return subprocess.check_output(["nvidia-smi", *selector, "--query-gpu=index,name,uuid,driver_version",
                                    "--format=csv,noheader"], timeout=15, text=True).strip()


def bind(m):
    """Match the single workstation card or Slurm's global GPU index before using its UUID."""
    node(m)
    index = os.environ["SLURM_JOB_GPUS"] if m["access"] == "batch" else None
    row = inventory(index)
    number, name, uuid, driver = row.split(", ")
    if index:
        require(index == number and os.environ["CUDA_VISIBLE_DEVICES"] in (index, uuid),
                "GPU differs from Slurm allocation")
    require(number.isdigit() and UUID.fullmatch(uuid) and name == m["card"] and driver == m["driver"]
            and uuid == m.get("uuid", uuid), f"undeclared GPU or driver: {row}")
    os.environ.update(CUDA_VISIBLE_DEVICES=uuid, M4_GPU_INDEX=number, ALF_GPU_CC=CC[model(m)])
    return allocation(m)


def probe(cluster):
    """Report the raw allocation before a manager has a model or driver to declare."""
    slurm_node()
    env = os.environ
    path = folder({"host": cluster}) / "gpu.lock"
    print(json.dumps(dict(node=platform.node(), partition=env["SLURM_JOB_PARTITION"],
                          cluster=env.get("SLURM_CLUSTER_NAME"), SLURM_JOB_GPUS=env.get("SLURM_JOB_GPUS"),
                          CUDA_VISIBLE_DEVICES=env.get("CUDA_VISIBLE_DEVICES"), home_symlink=Path.home().is_symlink(),
                          lock=str(path))), flush=True)
    index = env.get("SLURM_JOB_GPUS", "")
    require(index.isdigit(), "probe requires one allocated GPU index")
    print("index, name, UUID, driver:", inventory(index), flush=True)
    try:
        with path.open("a") as lock, path.open("a") as other:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            try:
                fcntl.flock(other, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                print("flock: OK")
                return
    except OSError as exc:
        raise ValueError(f"flock busy or unavailable: {exc}") from exc
    raise ValueError("flock failed to exclude a second holder")


def selector():
    return ["-i", os.environ["M4_GPU_INDEX"]] if "M4_GPU_INDEX" in os.environ else []


def compiler():
    version = subprocess.check_output(["nvfortran", "--version"], text=True, timeout=15).strip()
    require("nvfortran" in version.lower(), "expected NVIDIA HPC SDK")
    return version


if __name__ == "__main__":
    if sys.argv[1:2] == ["probe"]:
        probe(sys.argv[2])
    elif sys.argv[1:] == ["--slurm"]:
        slurm_node()
    else:
        current()  # check the allocation before running even the setup line
