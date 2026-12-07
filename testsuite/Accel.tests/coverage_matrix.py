#!/usr/bin/env python3
"""Coverage matrix of the supported models (ticket luisthremer/ALF#41, spec #37, ADR 0011), seam S4: the start-up report.

For each model of coverage_matrix.txt, a short run of the GPU build (GPU=host in CI: the device variants on the host) with
Ltau = 1 and Sequential_scheme = auto; the DEVICE COVERAGE box of its info file is reduced to three cells: local update
(slot Sequential_scheme and its entries), equal-time measurement (slot measure, its helpers and the observables that are not
time-displaced), time-displaced measurement (slot time_displaced with the tau pass, the time-displaced observables and the
Fourier transform). The cells must equal the expected table; a cell that is not "device" must carry a reason that points to
spec #37 or the speed spec. A missing box or a missing entry (no local-update form, no observable, no tau pass) fails.

Usage: coverage_matrix.py ALF_DIR ALF_EXE WORK_DIR [--mpiexec "mpiexec -n 1"] [--table FILE] [--only Model,Model]
Prints one line per model and "FAILED: <n>" at the end; exit status 1 if a model failed.
"""
import argparse
import os
import re
import shlex
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

# edits of Scripts_and_Parameters_files/Start/parameters per model (every namelist that has the key gets the value)
MODEL_EDITS = {
    "Hubbard": {},
    "Hubbard_Plain_Vanilla": {"ham_name": '"Hubbard_Plain_Vanilla"'},
    "Kondo": {"ham_name": '"Kondo"', "Model": '"Kondo"', "Lattice_type": '"Bilayer_square"'},
    # attractive V without the bilayer terms (as gpu_e2e): the Start values (V = 4, N_SUN = 1) are numerically unstable
    "tV": {"ham_name": '"tV"', "Model": '"tV"', "N_SUN": "1", "ham_V": "-1.d0", "ham_T2": "0.d0", "ham_Tperp": "0.d0"},
    "Spin_Peierls": {"ham_name": '"Spin_Peierls"', "Model": '"Spin_Peierls"'},
    "Z2_Matter": {"ham_name": '"Z2_Matter"', "Model": '"Z2_Matter"'},
    "LRC": {"ham_name": '"LRC"', "Model": '"LRC"'},
}
SHORT = {"L1": "4", "L2": "4", "Beta": "1.d0", "NSweep": "1", "NBin": "1", "Ltau": "1", "Accel_file": '"accel"'}
ACCEL = '&ACCEL\nSequential_scheme = "auto"\n/\n'
TD = " (time-displaced)"


def read_table(path):
    rows = {}
    for line in open(path):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        f = [x.strip() for x in line.split("|")]
        if len(f) != 5:
            sys.exit("%s: expected 5 fields: %s" % (path, line))
        rows[f[0]] = (f[1], f[2], f[3], f[4])
    return rows


def table_errors(rows):
    """a cell that is not 'device' needs a reason that points to spec #37 or the speed spec"""
    return ["%s: cell '%s' has no reason that points to spec #37 or the speed spec" % (m, c)
            for m, (lu, eq, td, why) in rows.items() for c in (lu, eq, td)
            if c != "device" and not re.search(r"spec #37|speed spec", why)]


def prepare(alf, d, model):
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    start = os.path.join(alf, "Scripts_and_Parameters_files", "Start")
    shutil.copy(os.path.join(start, "seeds"), d)
    text = open(os.path.join(start, "parameters")).read()
    for k, v in dict(SHORT, **MODEL_EDITS[model]).items():
        text, n = re.subn(r"(?mi)^(\s*%s\s*=\s*)[^\s!]+" % re.escape(k), lambda m: m.group(1) + v, text)
        if n == 0:
            sys.exit("cannot set %s in the parameters" % k)
    open(os.path.join(d, "parameters"), "w").write(text)
    open(os.path.join(d, "accel"), "w").write(ACCEL)


def parse_box(info):
    """{block: [(state, item, reason)]}: a slot row is ('slot', variant, state text); entries follow their block"""
    m = re.search(r"-+ DEVICE COVERAGE -+\n(.*?)\n -{20,}", info, re.S)
    if not m:
        return None
    blocks, cur = {}, None
    for line in m.group(1).splitlines():
        if line.startswith("     "):
            s = line.strip()
            st = next((x for x in ("device", "HOST VARIANT", "host-assisted") if s.startswith(x)), None)
            if st is None or cur is None:
                continue
            rest = re.split(r"\s{2,}", s[len(st):].strip(), maxsplit=1)
            blocks[cur].append((st, rest[0], rest[1] if len(rest) > 1 else ""))
        elif line.startswith(" ") and not line.startswith(" Backend") and not line.startswith(" Host"):
            f = re.split(r"\s{2,}", line.strip(), maxsplit=2)
            cur = f[0]
            blocks.setdefault(cur, [])
            if len(f) == 3:   # a slot row: name, variant, state
                blocks[cur].append(("device" if f[2] == "device" else "HOST VARIANT", "slot " + f[0], f[2]))
    return blocks


def cell(entries, need, notes=()):
    """one cell from its entries: 'host variant (...)' if any is a host variant, 'host-assisted (...)' if any is
    host-assisted or a note is given, else 'device'; a missing required entry is a host variant 'missing <what>'"""
    host = [i for s, i, _ in entries if s == "HOST VARIANT"] + ["missing " + n for n in need]
    asst = [i for s, i, _ in entries if s == "host-assisted"] + list(notes)
    if host:
        return "host variant (%s)" % ", ".join(sorted(set(host)))
    if asst:
        return "host-assisted (%s)" % ", ".join(sorted(set(asst)))
    return "device"


def cells(blocks):
    seq = blocks.get("Sequential_scheme", [])
    form = [i for _, i, _ in seq if i.startswith("local update")]
    notes = ["per-vertex"] if any("per-vertex" in i for i in form) else []
    lu = cell([e for e in seq if not e[1].startswith("local update") or e[0] != "device"],
              [] if form else ["local update form"], notes)
    meas = blocks.get("measure", [])
    eq_e = [e for e in meas if not e[1].endswith(TD)]
    td_e = ([e for e in meas if e[1].endswith(TD) or e[1].startswith("slot")] + blocks.get("time_displaced", [])
            + blocks.get("observables", []))
    eq = cell(eq_e, [] if any(i.startswith("observable") for _, i, _ in eq_e) else ["equal-time observables"])
    need = [n for n, ok in (("tau pass", any(i.startswith("tau pass") for _, i, _ in td_e)),
                            ("time-displaced observables", any(i.endswith(TD) for _, i, _ in td_e))) if not ok]
    td = cell(td_e, need)
    return lu, eq, td


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("alf")
    ap.add_argument("exe")
    ap.add_argument("work")
    ap.add_argument("--mpiexec", default="")
    ap.add_argument("--table", default=os.path.join(HERE, "coverage_matrix.txt"))
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    rows = read_table(a.table)
    errors = table_errors(rows)
    for e in errors:
        print("table: " + e)
    failed = len(errors)
    missing = sorted(set(MODEL_EDITS) - set(rows))
    if missing:
        print("table: no row for %s" % ", ".join(missing))
        failed += len(missing)
    alf, exe, mpi = os.path.abspath(a.alf), os.path.abspath(a.exe), shlex.split(a.mpiexec)
    only = set(a.only.split(",")) if a.only else None
    env = {k: v for k, v in os.environ.items() if not k.startswith(("ALF_GPU_", "ALF_CGR_", "ALF_REPLAY", "ALF_HIP_", "ALFSH_",
                                                                     "ALFSB_", "ALF_UNSTABLE_", "ALF_SHM_"))}
    env["OMP_NUM_THREADS"] = "1"
    t0 = time.time()
    for model, (lu, eq, td, _) in rows.items():
        if only is not None and model not in only:
            continue
        d = os.path.join(a.work, model)
        prepare(alf, d, model)
        p = subprocess.run(mpi + [exe], cwd=d, capture_output=True, text=True, timeout=300, env=env)
        info = open(os.path.join(d, "info"), errors="replace").read() if os.path.exists(os.path.join(d, "info")) else ""
        blocks = parse_box(info)
        if p.returncode != 0 or blocks is None:
            print("%-22s FAIL (rc %d, %s)" % (model, p.returncode, "box found" if blocks else "no DEVICE COVERAGE box"))
            print("  " + "\n  ".join((p.stdout + p.stderr).strip().splitlines()[-10:]))
            failed += 1
            continue
        got = cells(blocks)
        bad = [(c, w, g) for c, w, g in zip(("local update", "equal-time", "time-displaced"), (lu, eq, td), got) if w != g]
        print("%-22s %s" % (model, "ok" if not bad else "FAIL"))
        for c, w, g in bad:
            print("  %-15s expected: %s\n  %-15s got:      %s" % (c, w, "", g))
        failed += bool(bad)
    print("time: %.1f s" % (time.time() - t0))
    print("FAILED: %d" % failed)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
