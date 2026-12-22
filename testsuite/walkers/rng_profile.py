#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Separate, untimed RTX diagnostics. The profiler and 100 ms sampler never wrap timed processes."""
import json
import sqlite3
import time
from pathlib import Path

from rng_monitor import smi
from walker_reference import require


def command(argv, kind, real, cpu):
    """Derive the complete command independently of the recorded command."""
    if real and kind == "trace":
        wrapper = Path(__file__).resolve().with_name("rng_trace.sh")
        argv = ["nsys", "profile", "-t", "cuda", "--sample=none", "--cpuctxsw=none", "--stats=false",
                "--export=sqlite", "--output=trace", "bash", str(wrapper), *argv]
    return (["taskset", "-c", str(cpu)] if cpu is not None else []) + argv


def sample(child, path, timeout):
    with path.open("x") as log:
        deadline = time.monotonic() + timeout
        while child.poll() is None:
            require(time.monotonic() < deadline, "memory run timeout")
            start = time.monotonic()
            text = smi("--query-compute-apps=pid,used_gpu_memory", "--format=csv,noheader,nounits")
            if text is None:
                raise ValueError("unreadable memory query")
            for row in text.splitlines():
                pid, mib = map(int, row.split(","))
                print(json.dumps(dict(ns=time.time_ns(), pid=pid, mib=mib)), file=log, flush=True)
            time.sleep(max(0, .1 - (time.monotonic() - start)))


def peak(samples, pid):
    require(samples and all(r["pid"] == pid and r["mib"] > 0 for r in samples), "missing or foreign memory sample")
    return max(r["mib"] for r in samples)


def trace(path, width, launches, kernel=None, groups=0, active=True):
    """Stream CUPTI activity in API order. NVHPC emits a request, grouped kernel and draw per group."""
    require(path.is_file(), "missing trace")
    db = sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    try:
        tables = {r[0] for r in db.execute("select name from sqlite_master where type='table'")}
        queries = []
        if "CUPTI_ACTIVITY_KIND_KERNEL" in tables:
            queries.append("""select correlationId,'K',value,gridX*blockX,start,end
                              from CUPTI_ACTIVITY_KIND_KERNEL join StringIds on shortName=id""")
        if "CUPTI_ACTIVITY_KIND_MEMCPY" in tables:
            queries.append("""select correlationId,copyKind,'',bytes,start,end from CUPTI_ACTIVITY_KIND_MEMCPY""")
        require(queries or not active, "trace has no activities")
        counts = dict(kernels=0, synchronizations=0, up=0, down=0, uploads=0, downloads=0,
                      philox_launches=0, request_bytes=0, draw_bytes=0, kernel_ns=0)
        api = [f"CUPTI_ACTIVITY_KIND_{k}" for k in ("RUNTIME", "DRIVER") if f"CUPTI_ACTIVITY_KIND_{k}" in tables]
        require(api or not active, "missing CUDA API trace")
        for table in api:
            counts["synchronizations"] += db.execute(
                f"select count(*) from {table} join StringIds on nameId=id where value like '%Synchronize%'").fetchone()[0]
        before = None
        pending = False
        matching = assist = longest = 0
        events = db.execute(" union all ".join(queries) + " order by 1") if queries else ()
        for corr, kind, name, size, start, end in events:
            require(end >= start, "invalid CUDA timestamps")
            if pending:
                require((kind, size) == (2, 32 * width), "wrong Philox draw transfer")
                counts["draw_bytes"] += size
                pending = False
            if kind == "K":
                counts["kernels"] += 1
                counts["kernel_ns"] += end - start
                if "gpu_group_uniforms" in name.lower():
                    require(size >= width and before == (1, 64 * width), "wrong Philox request transfer or lanes")
                    counts["philox_launches"] += 1
                    counts["request_bytes"] += 64 * width
                    pending = True
                if kernel and kernel in name.lower():
                    matching += 1
            if kind in (1, 2):
                counts["up" if kind == 1 else "down"] += size
                counts["uploads" if kind == 1 else "downloads"] += 1
            # Rep 0 is FP. Before the first Philox kernel the Fortran assist maps the
            # 4 x 4 buffer (128 bytes) and sends a contiguous run of group-sized uploads.
            if not counts["philox_launches"] and kind == 1 and size == 32 * width:
                assist += 1
                longest = max(longest, assist)
            else:
                assist = 0
            before = (kind, size)
        require(not pending and counts["philox_launches"] == launches, "wrong generation launch count")
        require(not active or counts["kernels"] > 0, "missing device execution")
        if kernel:
            require(matching == groups, "wrong isolated kernel count")
        if launches and groups:
            require(longest == groups + int(width == 4), "wrong Fortran assist uploads before grouped kernel")
            counts["assist_bytes"] = groups * width * 32
        return counts
    except sqlite3.Error as exc:
        raise ValueError(f"incomplete CUDA trace: {exc}") from exc
    finally:
        db.close()
