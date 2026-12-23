#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""One manager-selected machine for B14 and B15. No discovery or scheduling."""
from concurrent.futures import ThreadPoolExecutor
import fcntl
import json
import math
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import threading

from science_plan import require

CARDS = {"nividia": ("a30",), "maksim": ("rtx 4060",),
         "julia2": ("l40", "l40s", "h100"), "helma": ("h100",), "supermuc-ng2": ("max 1550",)}
# The declaration names the card query tool of these machines ("query"). Without the key it is nvidia-smi.
QUERY = {"supermuc-ng2": "xpu-smi"}
MAX = "Intel(R) Data Center GPU Max 1550"  # a node has four boards with two tiles each; a job uses FLAT tile 0
# configure machine, GPU option, compiler, flag of the linear algebra backend
BUILD = {"nvidia-smi": ("PGI", "GPU=nvidia", "nvfortran", "-DALF_LA_CUDA"),
         "xpu-smi": ("SuperMUCNG2", "GPU=intel", "ifx", "-DALF_LA_ONEMKL")}
# Never the home on this cluster, and not /hppfs/work: on a compute node it created 300 small files in 202 s
# (job 580737) and in more than 240 s (job 580988); scratch needed 0.04 s.
WORK = {"supermuc-ng2": "/hppfs/scratch/0C/di38zuw"}
# What Slurm calls the cluster (SLURM_CLUSTER_NAME, job 580988) where that is not the host of the declaration.
CLUSTER = {"supermuc-ng2": "sng2"}
HDF5 = {"supermuc-ng2": "hdf5/1.14.5-intel25"}  # configure.sh links this module there; elsewhere --hdf5 names a folder
ABSENT = "not available on this machine"
NOT_TESTED = "not tested (no tool on this machine)"
CC = {"a30": "cc80", "rtx 4060": "cc89", "l40": "cc89", "l40s": "cc89", "h100": "cc90"}

# One asker at a time where the utilisation is read. The card counts the query tool itself (job 580994), and the
# trial's board watcher asks from its own thread: trial 581101 stopped at its first check with a utilisation of 1.
ASKING = threading.Lock()


UUID = re.compile(r"GPU-[0-9a-fA-F]{8}(?:-[0-9a-fA-F]{4}){3}-[0-9a-fA-F]{12}")
XUUID = re.compile(r"[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}")


def query(m=None):
    """The declared card query tool, by default of the job's own declaration."""
    if m is None:
        m = json.loads(os.environ.get("M4_MACHINE", "{}"))
    return m.get("query", "nvidia-smi")


def hdf5(m=None):
    """The HDF5 module of the declared machine, None where HDF5 is an installed folder."""
    if m is None:
        m = json.loads(os.environ.get("M4_MACHINE", "{}"))
    return HDF5.get(m.get("host"))


def model(m):
    require(isinstance(m, dict) and all(isinstance(s, str) for s in m.values()), "invalid machine declaration")
    keys = {"host", "access", "card", "driver"}
    if m.get("access") == "ssh":
        keys.add("uuid")
    if m.get("host") in QUERY:
        keys.add("query")
    require(set(m) == keys, "expected " + ", ".join(sorted(keys)))
    host = m["host"]
    require(host in CARDS and m["access"] == ("ssh" if host in ("nividia", "maksim") else "batch"),
            "wrong host or access")
    if host in QUERY:
        require(m["query"] == QUERY[host] and re.fullmatch(r"[A-Za-z0-9_.]+", m["driver"]),
                "expected the query tool of this machine and its driver")
        require(m["card"] == MAX, "card does not belong to declared machine")
        return CARDS[host][0]
    require((m["access"] == "batch" or UUID.fullmatch(m["uuid"]))
            and re.fullmatch(r"\d+(?:\.\d+)*", m["driver"]), "expected full GPU UUID and driver")
    card = m["card"].lower()
    for name in CARDS[host]:
        if re.fullmatch(r"nvidia (?:geforce )?" + name + (r"(?: [a-z0-9 -]+)?" if name == "h100" else ""), card):
            return name
    raise ValueError("card does not belong to declared machine")


def folder(m):
    if m["host"] in WORK:
        return Path(WORK[m["host"]]) / "alf-gpu-check"
    return Path.home() / ("alf-gpu" if m["host"] == "nividia" else "alf-gpu-check")


def slurm_node():
    env = os.environ
    here = platform.node().split(".")[0]
    require(env.get("SLURM_JOB_ID", "").isdigit() and here and "login" not in here.lower()
            and env.get("SLURMD_NODENAME") == env.get("SLURM_JOB_NODELIST") == here
            and env.get("SLURM_STEP_ID", "batch") == "batch"
            and env.get("SLURM_JOB_PARTITION", "").strip(), "need the allocated Slurm compute node")


def exclusive_node():
    """The partition and the scontrol token that prove that this batch job has its whole node alone, else None: no
    batch job, no scontrol, an error, a timeout or another token. The CPUs of the job prove nothing: on the Max 1550
    nodes a job that is alone is given 112 of 224."""
    partition = os.environ.get("SLURM_JOB_PARTITION")
    if not partition or not os.environ.get("SLURM_JOB_ID"):
        return None
    try:
        done = subprocess.run(["scontrol", "show", "partition", partition], capture_output=True, text=True, timeout=10)
    except (OSError, ValueError, subprocess.SubprocessError):
        return None
    token = "OverSubscribe=EXCLUSIVE"
    return dict(partition=partition, proof=token) if token in done.stdout.split() and done.returncode == 0 else None


def node(m):
    model(m)
    if m["access"] == "batch":
        slurm_node()
        if query(m) == "xpu-smi":
            # The job script selects the tile. Slurm gives the whole node and names no card.
            require(os.environ.get("SLURM_CLUSTER_NAME", "").lower() == CLUSTER.get(m["host"], m["host"])
                    and os.environ.get("ZE_FLAT_DEVICE_HIERARCHY") == "FLAT" and os.environ.get("ZE_AFFINITY_MASK") == "0",
                    "need tile 0 on the declared Slurm compute node")
            return
        visible = os.environ.get("CUDA_VISIBLE_DEVICES", "")
        index = os.environ.get("SLURM_JOB_GPUS", "")
        require(os.environ.get("SLURM_CLUSTER_NAME", "").lower() == CLUSTER.get(m["host"], m["host"]) and index.isdigit()
                and (visible == index or UUID.fullmatch(visible)),
                "need one GPU on the declared Slurm compute node")


def current():
    m = json.loads(os.environ["M4_MACHINE"])
    node(m)
    return m


def check(m, place):
    """Validate a sealed observation without consulting the reviewing node."""
    model(m)
    intel = query(m) == "xpu-smi"
    require(isinstance(place, dict)
            and set(place) == {"node", "partition", "card", "uuid", "driver"} | ({"tile", "board"} if intel else set())
            and all(isinstance(s, str) and s.strip() for s in place.values())
            and (not intel or place["tile"].isdigit() and place["board"] == str(int(place["tile"]) // 2))
            and (XUUID if intel else UUID).fullmatch(place["uuid"]) and place["card"] == m["card"] and place["driver"] == m["driver"]
            and (m["access"] == "batch" or place["uuid"] == m["uuid"]), "wrong declared GPU or missing allocation")
    return ", ".join(place[k] for k in ("card", "uuid", "driver"))


def allocation(m):
    # bind has verified this UUID against nvidia-smi and fixed it for all children.
    intel = query(m) == "xpu-smi"
    place = dict(node=platform.node(), partition=os.environ["SLURM_JOB_PARTITION"] if m["access"] == "batch" else "ssh",
                 card=m["card"], uuid=os.environ["M4_GPU_UUID" if intel else "CUDA_VISIBLE_DEVICES"], driver=m["driver"])
    if intel:
        place.update(tile=os.environ["ZE_AFFINITY_MASK"], board=board())
    check(m, place)
    return place


def inventory(index):
    selector = ["-i", index] if index else []
    return subprocess.check_output(["nvidia-smi", *selector, "--query-gpu=index,name,uuid,driver_version",
                                    "--format=csv,noheader"], timeout=15, text=True).strip()


def board():
    """xpu-smi device id of the job's tile. FLAT ordinal n ran on board n // 2 in job 580727; seen() checks it per package."""
    return str(int(os.environ["ZE_AFFINITY_MASK"]) // 2)


def xpu(what, timeout=10):
    """JSON of one xpu-smi call for the job's board. None for a missing tool, a non-zero return, a timeout or no JSON."""
    try:
        done = subprocess.run(["xpu-smi", what, "-d", board(), "-j"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                              text=True, timeout=timeout)
        return json.loads(done.stdout) if done.returncode == 0 else None
    except (OSError, subprocess.SubprocessError, KeyError, ValueError):
        return None


def xpu_card(timeout=10):
    """Name, UUID, driver and memory in MiB of the job's board."""
    d = xpu("discovery", timeout)
    try:
        name, uuid, driver = d["device_name"], d["uuid"], d["driver_version"]
        mib, rest = divmod(int(d["memory_physical_size_byte"]), 2**20)
        require(all(isinstance(s, str) and s and "," not in s for s in (name, uuid, driver)) and XUUID.fullmatch(uuid)
                and mib > 0 and not rest and d["number_of_tiles"] == "2", "")
    except (TypeError, KeyError, ValueError) as exc:
        raise ValueError(f"unreadable xpu-smi discovery: {d}") from exc
    return name, uuid, driver, mib


def xpu_pids(timeout=10):
    """PIDs holding memory on the job's board, None if unreadable. The query tool always lists itself: it is not a
    compute process, and an answer without its row is not a working process list."""
    d = xpu("ps", timeout)
    try:
        rows = [(p["process_id"], p["process_name"]) for p in d["device_util_by_proc_list"]]
        require(all(type(pid) is int and isinstance(name, str) for pid, name in rows)
                and any(name == "xpu-smi" for _, name in rows), "")
    except (TypeError, KeyError, ValueError):
        return None
    return [pid for pid, name in rows if name != "xpu-smi"]


def parent(pid):
    """Parent PID from /proc, 0 for a process that is gone."""
    try:
        with open(f"/proc/{pid}/stat") as f:
            return int(f.read().rpartition(")")[2].split()[1])
    except (OSError, ValueError, IndexError):
        return 0


def own(pids, ancestor):
    """The PIDs that descend from `ancestor`. A run's ALF is a child of what was launched, never the launcher itself."""
    found = []
    for pid in pids:
        p = pid
        for _ in range(64):
            p = parent(p)
            if p == ancestor:
                found.append(pid)
            if p == ancestor or p <= 1:
                break
    return found


def xpu_own(ancestor, timeout=10):
    """Processes of `ancestor` in the process list of the job's board. None if unreadable."""
    with ASKING:
        pids = xpu_pids(timeout)
    return None if pids is None else own(pids, ancestor)


def seen(found, stage):
    """Positive control of the first device stage of a package: the watched board listed a process of this stage."""
    require(found, f"{stage} refused: no own ALF process was seen on board {board()} of xpu-smi (tile "
                   f"{os.environ['ZE_AFFINITY_MASK']}): the guard does not watch the card that the run uses")


def xpu_stats(timeout=10):
    """One sample of the job's board, each value under its own name and unit. None if unreadable or a tile is missing."""
    names = dict(XPUM_STATS_GPU_UTILIZATION="utilization_percent", XPUM_STATS_GPU_FREQUENCY="frequency_MHz",
                 XPUM_STATS_POWER="power_W", XPUM_STATS_MEMORY_USED="memory_MiB")
    d = xpu("stats", timeout)
    try:
        board = {x["metrics_type"]: x["value"] for x in d["device_level"]}
        tiles = {t["tile_id"]: {x["metrics_type"]: x["value"] for x in t["data_list"]} for t in d["tile_level"]}
        sample = dict(power_W=board["XPUM_STATS_POWER"],
                      tiles=[{name: tiles[i][key] for key, name in names.items()} for i in (0, 1)])
        values = [sample["power_W"], *(v for t in sample["tiles"] for v in t.values())]
        require(len(tiles) == 2 and all(type(v) in (int, float) and math.isfinite(v) and v >= 0 for v in values)
                and all(t["utilization_percent"] <= 100 for t in sample["tiles"]), "")
    except (TypeError, KeyError, ValueError):
        return None
    sample["temperature_C"] = ABSENT + ": xpu-smi reports no temperature here"
    return sample


def xpu_line(timeout=15):
    """Card line and PID list of B14 F3: name, UUID, driver, utilisation of the busier tile rounded up."""
    # A call costs 0.5 to 1.6 s on the node (jobs 580752, 580988). The card counts the query tool itself: with the three
    # calls at the same time an idle card read above 0 in 12 of 15 checks, with the utilisation asked after the two
    # others in 0 of 15 (job 580994). So name and process list are asked together and the utilisation alone after them.
    with ASKING, ThreadPoolExecutor(2) as pool:
        calls = [pool.submit(call, timeout) for call in (xpu_card, xpu_pids)]
        card, pids = [call.result() for call in calls]
        stats = xpu_stats(timeout)
    card = card[:3]
    require(stats is not None and pids is not None, "unreadable xpu-smi stats or process list")
    busy = math.ceil(max(t["utilization_percent"] for t in stats["tiles"]))
    return ", ".join([*card, str(busy)]), [str(p) for p in pids]


def xpu_dump(seconds):
    """The streaming form of the card sample: one persistent process prints a line every `seconds` s."""
    return ["xpu-smi", "dump", "-d", board(), "-m", "0,1,2,3,18", "-i", str(seconds)]


def profile_tool(m):
    """The trace and memory runs of B15 take everything from nsys and the per-process memory of nvidia-smi."""
    require(query(m) != "xpu-smi", "profile refused: nsys and the nvidia-smi memory sample are " + ABSENT + " (xpu-smi)")


def bind(m):
    """Match the single workstation card or Slurm's global GPU index before using its UUID."""
    node(m)
    if query(m) == "xpu-smi":
        name, uuid, driver, _ = xpu_card()
        require(name == m["card"] and driver == m["driver"] and os.environ.get("M4_GPU_UUID", uuid) == uuid,
                f"undeclared GPU or driver: {name}, {uuid}, {driver}")
        os.environ["M4_GPU_UUID"] = uuid
        return allocation(m)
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
    names = ("ZE_FLAT_DEVICE_HIERARCHY", "ZE_AFFINITY_MASK") if cluster in QUERY else ("SLURM_JOB_GPUS", "CUDA_VISIBLE_DEVICES")
    print(json.dumps(dict(node=platform.node(), partition=env["SLURM_JOB_PARTITION"],
                          cluster=env.get("SLURM_CLUSTER_NAME"), **{name: env.get(name) for name in names},
                          home_symlink=Path.home().is_symlink(), lock=str(path))), flush=True)
    if cluster in QUERY:
        print("name, UUID, driver, MiB:", ", ".join(map(str, xpu_card())), flush=True)
        print("other PIDs on the board:", xpu_pids(), "sample:", json.dumps(xpu_stats()), flush=True)
    else:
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
    fc = BUILD[query()][2]
    version = subprocess.check_output([fc, "--version"], text=True, timeout=15).strip()
    require(fc in version.lower(), "expected NVIDIA HPC SDK" if fc == "nvfortran" else "expected " + fc)
    return version


if __name__ == "__main__":
    if sys.argv[1:2] == ["probe"]:
        probe(sys.argv[2])
    elif sys.argv[1:] == ["--slurm"]:
        slurm_node()
    elif sys.argv[1:] == ["--build"]:
        print(*BUILD[query(current())][:3])
    else:
        current()  # check the allocation before running even the setup line
