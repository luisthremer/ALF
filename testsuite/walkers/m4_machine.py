#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""One manager-selected machine for B14 and B15. No discovery or scheduling."""
import json
import os
from pathlib import Path
import platform
import re
import subprocess

from science_plan import require

CARDS = {"nividia": ("a30",), "maksim": ("rtx 4060",),
         "julia2": ("l40", "l40s", "h100"), "helma": ("h100",)}
CC = {"a30": "cc80", "rtx 4060": "cc89", "l40": "cc89", "l40s": "cc89", "h100": "cc90"}


def model(m):
    require(isinstance(m, dict) and set(m) == {"host", "access", "card", "uuid", "driver"}
            and all(isinstance(s, str) for s in m.values()), "incomplete machine declaration")
    host = m["host"]
    require(host in CARDS and m["access"] == ("ssh" if host in ("nividia", "maksim") else "batch"),
            "wrong host or access")
    require(re.fullmatch(r"GPU-[0-9a-fA-F]{8}(?:-[0-9a-fA-F]{4}){3}-[0-9a-fA-F]{12}", m["uuid"])
            and re.fullmatch(r"\d+(?:\.\d+)*", m["driver"]), "expected full GPU UUID and driver")
    card = m["card"].lower()
    for name in CARDS[host]:
        if re.fullmatch(r"nvidia (?:geforce )?" + name + (r"(?: [a-z0-9 -]+)?" if name == "h100" else ""), card):
            return name
    raise ValueError("card does not belong to declared machine")


def folder(m):
    return Path.home() / ("alf-gpu" if m["host"] == "nividia" else "alf-gpu-check")


def node(m):
    model(m)
    if m["access"] == "batch":
        env = os.environ
        here = platform.node().split(".")[0]
        require(env.get("SLURM_JOB_ID", "").isdigit() and "login" not in here.lower()
                and env.get("SLURMD_NODENAME") == env.get("SLURM_JOB_NODELIST") == here
                and env.get("SLURM_STEP_ID", "batch") == "batch"
                and env.get("SLURM_JOB_GPUS", "").isdigit()
                and env.get("CUDA_VISIBLE_DEVICES") in (env["SLURM_JOB_GPUS"], m["uuid"]),
                "need one GPU on the allocated Slurm compute node")


def current():
    m = json.loads(os.environ["M4_MACHINE"])
    node(m)
    return m


def identity(m):
    model(m)
    return ", ".join(m[k] for k in ("card", "uuid", "driver"))


def bind(m):
    """Match the single workstation card or Slurm's global GPU index before using its UUID."""
    node(m)
    index = os.environ["SLURM_JOB_GPUS"] if m["access"] == "batch" else None
    selector = ["-i", index] if index else []
    card = subprocess.check_output(["nvidia-smi", *selector, "--query-gpu=index,name,uuid,driver_version",
                                    "--format=csv,noheader"], timeout=15, text=True).strip()
    number, _, actual = card.partition(", ")
    require(number.isdigit() and (not index or index == number) and actual == identity(m),
            f"undeclared GPU or driver: {card}")
    os.environ.update(CUDA_VISIBLE_DEVICES=m["uuid"], M4_GPU_INDEX=number, ALF_GPU_CC=CC[model(m)])


def selector():
    return ["-i", os.environ["M4_GPU_INDEX"]] if "M4_GPU_INDEX" in os.environ else []


def compiler():
    version = subprocess.check_output(["nvfortran", "--version"], text=True, timeout=15).strip()
    require("nvfortran" in version.lower(), "expected NVIDIA HPC SDK")
    return version


if __name__ == "__main__":
    current()  # batch script checks the allocation before running even the setup line
