#!/usr/bin/env python3
"""Replay test (seam S2 of spec luisthremer/ALF#2, ticket #16): a whole run replayed on another backend.

Per case (Hubbard 4x4 Start parameters with the case edits, same seeds, one sweep per bin so that every line of a *_scal file
is one sweep):
  warm     host run (ALF_GPU_DISABLE=1); its confout_* is the stored field configuration (confin_*) of the runs below
  record   host run from that configuration with ALF_REPLAY=record: every accept/reject decision is written to
           replay_decisions*.txt ("site toggle weight", one line per decision, in the order of the random-number draws)
  replay   the GPU path (the backend under test) from the same configuration with ALF_REPLAY=replay: it reads the host decisions
           and takes them instead of its own (a device round-off near Weight = ranf cannot fork the chain); replay_check*.txt
           gets "site forced own weight" per decision
  null     host run, Nwrap halved, replaying the same decisions: the round-off floor of the case (tolerance rule)
Verdict: confout_* byte-identical (discrete fields: same decisions, same configuration; continuous fields: tolerance rule), every
other output file equal to the GPU tolerance rule (gpu_e2e.tolerance_rule, docs/gpu-tolerance-rule.md), sweep by sweep
(the first sweep of a *_scal file outside the rule is printed), all recorded decisions consumed.  Printed, not decisive: decisions
the backend would have taken otherwise ("flips") and the largest scaled difference of its weights.
Expectations: ok (GPU path ACTIVE), refused (GPU path INACTIVE by design: the replay must be byte-identical), fault (an injected
device fault: the rule must reject it, or the run stops on its own precision check "unstable"), abort (the replay run must stop: decisions out of sync), invert (every recorded decision
inverted and replayed on the host: the run must take them, acceptance(record) + acceptance(inverted) = 1), stale (the debug switch
sync_skip skips the copy of one synchronisation point (ticket #21): on a device the stale device copy must be rejected (by the
rule, or the run stops on its own stability check);
on the host backend host and device copy are the same memory and the run must stay inside the rule).
Copies (ticket #21): every "ok" case compares the bytes per sweep of the replay run (GPU INFO box "host/device copies") with the
record BYTES_RECORD for its backend: more bytes fail, fewer are reported (update the record: --update-bytes writes it).
The switch is `replay` of the debug namelist (ticket #17; the cases below still name it ALF_REPLAY, gpu_e2e.run writes it to
the debug file): needs a debug build (--debug-build); without one the harness stops with exit code 77 (a skip for ctest). A replay build (--replay-build, configure.sh REPLAY, #52) reads this key only.
Usage: gpu_replay.py --exe ALF.out --start Scripts_and_Parameters_files/Start --work DIR [--mpiexec "mpirun -np 1"] [--groups N]
       [--only REGEX] [--generic-kernels]
--generic-kernels: every run with generic_kernels = .true. (no backend kernel installed: the generic bodies of the device
variants; the bytes per sweep are not compared, ticket #35)."""
import argparse, filecmp, glob, json, math, os, re, shutil, sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gpu_e2e as e2e   # prepare, run, numdiff, compare, green_precision, null_edits, null_level, tolerance_rule

SWEEPS = {"NSweep": "1", "NBin": "6"}         # one sweep per bin
WARM = {"NSweep": "3", "NBin": "1"}
KONDO = e2e.KONDO
TV = e2e.TV
SP = dict(e2e.SP, L1="4", L2="4")
Z2 = e2e.Z2
PV = {"ham_name": e2e.PV}
PROJ = e2e.PROJ
DLY = {"Sequential_scheme": '"delayed"', "N_delay": "4"}
SUB = {"Sequential_scheme": '"submatrix"', "N_delay": "4"}
GT = {"Global_tau_moves": ".T.", "N_Global_tau": "3", "Nt_sequential_start": "3", "Nt_sequential_end": "12"}
LANG = {"Continuous": ".T.", "Langevin": ".T.", "Sequential": ".F.", "Delta_t_Langevin_HMC": "0.05d0", "Ltau": "0"}
HMC = {"Continuous": ".T.", "HMC": ".T.", "Sequential": ".F.", "Mz": ".F.", "Leapfrog_steps": "2", "Ltau": "0"}
LRC = {"ham_name": '"LRC"', "Model": '"LRC"', "Langevin": ".T.", "Delta_t_Langevin_HMC": "0.05d0", "Ltau": "0"}
MALA = {"Continuous": ".T.", "Global_MALA_moves": ".T.", "Sequential": ".F.", "Ltau": "0"}
GLOB = {"Global_moves": ".T.", "N_Global": "6", "ham_U": "1.d0"}   # small U: global moves are accepted (fault-sync-glob needs them)
FAULT = {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "upd"}
QRBGS = {"ALF_GPU_STAB_BGS": "1", "ALF_GPU_STAB_BGS_CGR": "1", "ALF_GPU_STAB_BGS_NB": "4"}
STALE = {"ALF_SYNC_SKIP": "field, after an accepted update"}   # the device copy of the field misses every accepted flip
BYTES_RECORD = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sync_bytes.json")
# label, parameter edits, env of the replay run, expectation
CASES = [
    ("mz-standard", {}, {}, "ok"),
    # QR without the vendor routine (#55, experimental, off by default): decompose and CGR, several panels (nb 4 of N 16)
    ("mz-qrbgs-nb4", {}, QRBGS, "ok"),
    ("su2-qrbgs", {"Mz": ".F."}, dict(QRBGS, ALF_GPU_STAB_BGS_NB="128"), "ok"),
    ("kondo-qrbgs-nb8", KONDO, dict(QRBGS, ALF_GPU_STAB_BGS_NB="8"), "ok"),
    ("fault-upd-qrbgs", {}, dict(FAULT, **QRBGS), "fault"),
    ("fault-upd", {}, FAULT, "fault"),                     # negative control: wrong device update
    ("abort-short", {}, {}, "abort"),                      # negative control: record file cut in half
    ("stale-field", {}, STALE, "stale"),                   # negative control: one synchronisation point skipped (G14, #21)
    ("invert-mz", {}, {}, "invert"),                       # the decisions are really forced
    ("su2-standard", {"Mz": ".F."}, {}, "ok"),
    # ticket #57: Symm of the device measurement by the group kernels (gpu_meas_symm_fact), Ltau 1 (equal time and tau pass)
    ("mz-msf", {}, {"ALF_GPU_MEAS_SYMM_FACT": "1"}, "ok"),
    ("su2-msf", {"Mz": ".F."}, {"ALF_GPU_MEAS_SYMM_FACT": "1"}, "ok"),
    ("kondo-msf", KONDO, {"ALF_GPU_MEAS_SYMM_FACT": "1"}, "ok"),
    ("tV-msf", dict(TV, Ltau="1"), {"ALF_GPU_MEAS_SYMM_FACT": "1"}, "ok"),
    ("mz-checkerboard-F-msf", {"Checkerboard": ".F."}, {"ALF_GPU_MEAS_SYMM_FACT": "1"}, "ok"),   # dense branch inside gpu_symm
    ("mz-delayed-N4", DLY, {}, "ok"),
    ("mz-submatrix-N4", SUB, {}, "ok"),
    ("fault-upd-submatrix", SUB, FAULT, "fault"),
    ("pv-standard", PV, {}, "ok"),
    ("kondo-standard", KONDO, {}, "ok"),
    ("kondo-auto", dict(KONDO, Sequential_scheme='"auto"'), {}, "ok"),             # device vertex blocks (decision on the device)
    ("fault-kondo-auto", dict(KONDO, Sequential_scheme='"auto"'), dict(FAULT, ALF_GPU_VXB_M="8"), "fault"),
    # gpu_vxb_host (#56): the vertex chain on a host core; negative controls: wrong update, block factors not uploaded
    ("kondo-vxb-host", dict(KONDO, Sequential_scheme='"auto"'), dict(ALF_GPU_VXB_HOST='"Kondo"', ALF_GPU_VXB_M="8"), "ok"),
    ("tV-vxb-host", dict(TV, Sequential_scheme='"auto"'), dict(ALF_GPU_VXB_HOST='"tV"', ALF_GPU_VXB_M="8"), "ok"),
    ("fault-kondo-vxb-host", dict(KONDO, Sequential_scheme='"auto"'), dict(FAULT, ALF_GPU_VXB_HOST='"Kondo"', ALF_GPU_VXB_M="8"), "fault"),
    ("stale-tV-vxb-host", dict(TV, Sequential_scheme='"auto"'),
     dict(ALF_GPU_VXB_HOST='"tV"', ALF_GPU_VXB_M="8", ALF_SYNC_SKIP="vertex-block host chain: block factors"), "stale"),
    ("stale-fields-tV-vxb-host", dict(TV, Sequential_scheme='"auto"'),          # the device fields miss the accepted flips
     dict(ALF_GPU_VXB_HOST='"tV"', ALF_GPU_VXB_M="8", ALF_SYNC_SKIP="vertex-block host chain: fields"), "stale"),
    ("stale-wrap-tV-vxb-host", dict(TV, Sequential_scheme='"auto"'),            # the host chain reads old wrap matrices
     dict(ALF_GPU_VXB_HOST='"tV"', ALF_GPU_VXB_M="8", ALF_SYNC_SKIP="vertex-block host chain: wrap matrices"), "stale"),
    ("tV-delayed-N4", dict(TV, **DLY), {}, "ok"),
    ("sp-submatrix-N4", dict(SP, **SUB), {}, "ok"),
    ("sp-auto", dict(SP, Sequential_scheme='"auto"'), {}, "ok"),       # ADR 0010: device vertex blocks (slice-local bare action)
    ("fault-sp-auto", dict(SP, Sequential_scheme='"auto"'), dict(FAULT, ALF_GPU_VXB_M="8"), "fault"),
    ("kondo-sun6", dict(KONDO, N_SUN="6"), {}, "ok"),             # #44: dimer and cotunneling, N_SUN 6, on the device
    # sp-sun4, sp-fl2 (#44) removed with T44-3: Spin_Peierls refuses N_SUN 4 and N_FL 2
    ("z2-standard", Z2, {}, "ok"),
    # coverage ticket: Z2_Matter tau observables (parity, site signs, device tau pass) and Plain_Vanilla's second Calc_Fl form
    ("z2-ltau1", dict(Z2, Ltau="1"), {}, "ok"),
    ("pv-negU", dict(PV, ham_U="-4.d0", ham_chem="0.5d0"), {}, "ok"),
    ("z2-auto", dict(Z2, Sequential_scheme='"auto"'), {}, "ok"),       # ADR 0010: per-vertex device update (not slice-local)
    ("proj-mz", PROJ, {}, "ok"),
    ("proj-su2-delayed-N4", dict(PROJ, Mz=".F.", **DLY), {}, "ok"),
    ("mz-gtau", GT, {}, "ok"),
    ("z2-gtau", dict(Z2, Global_tau_moves=".T.", N_Global_tau="4"), {}, "ok"),
    ("mz-propose-s0-submatrix-N4", dict(SUB, Propose_S0=".T."), {}, "ok"),
    ("lang-mz", dict(LANG, Mz=".T."), {}, "ok"),            # no decisions: nothing to force, chain kept short
    ("lrc-lang", LRC, {}, "ok"),
    ("hmc-su2", HMC, {}, "ok"),                             # HMC accept/reject (continuous fields: confout under the rule)
    # ticket #29: global MALA and global moves; negative controls of the slots langevin_forces and walker_sync
    ("mala-mz", MALA, {}, "ok"),                            # global MALA accept/reject (forces slot, host determinants)
    ("glob-mz", GLOB, {}, "ok"),                            # global moves (host step bracketed by walker_sync)
    ("fault-lang", dict(LANG, Mz=".T."), dict(FAULT, ALF_GPU_FAULT="lang"), "fault"),    # device keeps the old fields
    ("fault-sync-glob", GLOB, dict(FAULT, ALF_GPU_FAULT="temper"), "fault"),             # walker_sync drops the fields
]
# tempering (TEMPERING build, --groups 2 --mpiexec "mpirun -np 2"): one rank per replica, exchange every sweep
TEMPER = {"N_Tempering_frequency": "1", "N_exchange_steps": "1", "mpi_per_parameter_set": "1"}
TEMPER_CASES = [
    ("tp-mz-standard", TEMPER, {}, "ok"),
    ("tp-mz-submatrix-N4", dict(TEMPER, **SUB), {}, "ok"),
    ("tp-fault-upd", TEMPER, FAULT, "fault"),
    # ticket #29: six exchange attempts per sweep, so that exchanges are accepted and walker_sync carries new fields
    ("tp-swap", dict(TEMPER, N_exchange_steps="6"), {}, "ok"),
    ("tp-fault-sync", dict(TEMPER, N_exchange_steps="6"), dict(FAULT, ALF_GPU_FAULT="temper"), "fault"),   # fields dropped
]
CONTINUOUS = ("Continuous", "Langevin")


def prepare(d, start, edits, groups):
    e2e.prepare(d, start, edits)
    for k in range(groups):
        t = os.path.join(d, "Temp_%d" % k)
        os.makedirs(t)
        shutil.copy(os.path.join(d, "parameters"), t)
        # replicas: ham_U = 4 - 0.5 k (as testsuite/GPU.tests/tempering_cases.py)
        p = os.path.join(t, "parameters")
        txt = re.sub(r"(?mi)^(ham_U\s*=\s*)[^\s!]+", r"\g<1>%.1fd0" % (4.0 - 0.5 * k), open(p).read())
        open(p, "w").write(txt)


def subdirs(d, groups):
    return [os.path.join(d, "Temp_%d" % k) for k in range(groups)] if groups else [d]


def completed(status, folder, groups):
    """Require normal process exit and a single completion marker from every group."""
    if status != 0:
        return False
    for group in subdirs(folder, groups):
        info = Path(group) / "info"
        if not info.is_file() or info.read_text(errors="replace").count("FIN TIME:") != 1:
            return False
    return True


# ES24.16 drops the exponent marker for three exponent digits.
WEIGHT = re.compile(r"([+-]?[0-9]\.[0-9]{16})(?:[EeDd]([+-][0-9]{2})|([+-][0-9]{3}))")


def decision_weight(token):
    match = WEIGHT.fullmatch(token)
    if not match:
        raise ValueError(f"incomplete recorded weight: {token}")
    value = float(match[1] + "E" + (match[2] or match[3]))
    if not math.isfinite(value):
        raise ValueError(f"nonfinite recorded weight: {token}")
    return value


def check_events(record, replay, device_local=False):
    """Match complete ordered decisions per rank and walker. Keep natural differences for reporting."""
    def rows(path):
        data = path.read_text()
        if data and not data.endswith("\n"):
            raise ValueError(f"{path.name}: incomplete last row")
        return [row.split() for row in data.splitlines()]

    sources = sorted(Path(record).glob("replay_decisions*.txt"))
    checks = sorted(Path(replay).glob("replay_check*.txt"))
    if [f.name.replace("replay_decisions", "replay_check", 1) for f in sources] != [f.name for f in checks]:
        raise ValueError("record and check files have different owners")
    weights, events = [], []
    for source, check in zip(sources, checks):
        expected, actual = rows(source), rows(check)
        if len(expected) != len(actual):
            raise ValueError(f"{check.name}: {len(actual)} decisions, expected {len(expected)}")
        for i, (src, event) in enumerate(zip(expected, actual), 1):
            where = f"{check.name} decision {i}"
            if len(src) != 3 or len(event) != 4 or src[:2] != event[:2]:
                raise ValueError(f"{where}: site or forced decision mismatch")
            if src[0] not in ("1", "2", "3", "4", "5", "6") or src[1] not in ("0", "1"):
                raise ValueError(f"{where}: malformed decision")
            if event[2:] == ["-1", "-1"]:
                if not device_local or src[0] != "1":
                    raise ValueError(f"{where}: missing host decision and weight")
                comparison = -1.0
            else:
                if event[2] not in ("0", "1"):
                    raise ValueError(f"{where}: malformed natural decision")
                comparison = decision_weight(event[3])
            weights.append(decision_weight(src[2]))
            events.append((*event[:3], comparison))
    return weights, events


def copy_matching(src, dst, pattern, rename=None):
    for f in glob.glob(os.path.join(src, pattern)):
        b = os.path.basename(f)
        shutil.copy(f, os.path.join(dst, rename(b) if rename else b))


def lines(path):
    return open(path).read().split("\n")[:-1] if os.path.exists(path) else []


def decision_files(d):
    return sorted(glob.glob(os.path.join(d, "replay_decisions*.txt")))


def outputs(d):
    return [f for f in e2e.files(d) if not f.startswith("replay_") and not f.startswith("confin")]


def first_bad_sweep(fa, fb, tol):
    """1-based number of the first line (= sweep, one sweep per bin) of a *_scal file outside tol, or None"""
    for i, (la, lb) in enumerate(zip(lines(fa), lines(fb))):
        va = [float(x.replace("D", "E")) for x in e2e.NUM.findall(la)]
        vb = [float(x.replace("D", "E")) for x in e2e.NUM.findall(lb)]
        if len(va) != len(vb) or any(abs(x - y) / max(1.0, abs(y)) > tol for x, y in zip(va, vb)):
            return i + 1
    return None


def acceptance(d):
    m = re.search(r"^\s*Acceptance\s*:\s*(\S+)", open(os.path.join(d, "info"), errors="replace").read(), re.M)
    return float(m.group(1).replace("D", "E")) if m else None


def sync_bytes(d):
    """(backend, bytes per sweep, copies skipped by sync_skip) from the info file of run directory d (None if absent)"""
    info = open(os.path.join(d, "info"), errors="replace").read()
    b = re.search(r"GPU build: backend (\w+)", info)
    m = re.search(r"^\s*Bytes per sweep\s*:\s*(\d+)", info, re.M)
    k = re.search(r"^\s*DEBUG sync_skip\s*:.*?(\d+) copies skipped", info, re.M)
    return (b.group(1) if b else None, int(m.group(1)) if m else None, int(k.group(1)) if k else 0)


def bytes_check(label, d, record, update):
    """compares the bytes per sweep of run directory d with record[backend][label]; [] or the failure"""
    backend, n, _ = sync_bytes(d)
    if n is None:
        return ["no 'Bytes per sweep' in the info file (GPU INFO box host/device copies)"]
    old = record.get(backend, {}).get(label)
    if update:
        record.setdefault(backend, {})[label] = n
    if old is None:
        print("%-26s bytes per sweep %d (%s): no record" % (label, n, backend))
        return []
    print("%-26s bytes per sweep %d (%s), record %d" % (label, n, backend, old))
    if n > old and not update:
        return ["bytes per sweep grew: %d > record %d (%s); a new copy must be justified, then update %s (--update-bytes)" %
                (n, old, backend, os.path.basename(BYTES_RECORD))]
    if n < old and not update:
        print("    fewer bytes than the record: update %s (--update-bytes)" % os.path.basename(BYTES_RECORD))
    return []


def run_case(a, label, edits, env, expect, groups, record=None):
    base = os.path.join(a.work, label)
    edits = dict(edits, **SWEEPS)
    d = {k: os.path.join(base, k) for k in ("warm", "record", "replay", "null")}
    host = {"ALF_GPU_DISABLE": "1"}
    prepare(d["warm"], a.start, dict(edits, **WARM), groups)
    if not completed(e2e.run(a.exe, d["warm"], host, a.mpiexec), d["warm"], groups):
        return ["warm run failed (see %s/stdout)" % d["warm"]]
    for k in ("record", "replay", "null"):
        prepare(d[k], a.start, e2e.null_edits(edits) if k == "null" else edits, groups)
        for w, s in zip(subdirs(d["warm"], groups), subdirs(d[k], groups)):
            copy_matching(w, s, "confout_*", lambda b: "confin_" + b[len("confout_"):])
            copy_matching(w, s, "Langevin_step_*")    # a Langevin checkpoint needs the step record it was written with
    if not completed(e2e.run(a.exe, d["record"], dict(host, ALF_REPLAY="record"), a.mpiexec), d["record"], groups):
        return ["record run failed (see %s/stdout)" % d["record"]]
    for k in ("replay", "null"):
        copy_matching(d["record"], d[k], "replay_decisions*.txt")
    if expect == "abort":
        for f in decision_files(d["replay"]):
            ls = lines(f)
            open(f, "w").write("".join(x + "\n" for x in ls[:len(ls) // 2]))
        rc = e2e.run(a.exe, d["replay"], dict(env, ALF_REPLAY="replay"), a.mpiexec)
        out = open(os.path.join(d["replay"], "stdout"), errors="replace").read()
        print("%-26s replay of a cut record: exit code %d" % (label, rc))
        return [] if rc != 0 and "replay" in out.lower() else ["replay of a cut record did not stop with a replay message"]
    if expect == "invert":
        for f in decision_files(d["replay"]):
            out = []
            for x in lines(f):
                s, t, w = x.split()
                out.append("%s %d %s\n" % (s, 1 - int(t), w))
            open(f, "w").write("".join(out))
        if not completed(e2e.run(a.exe, d["replay"], dict(host, ALF_REPLAY="replay"), a.mpiexec), d["replay"], groups):
            return ["inverted replay run failed"]
        ar, ai = acceptance(d["record"]), acceptance(d["replay"])
        ok = ar is not None and ai is not None and abs(ar + ai - 1.0) < 1e-12
        print("%-26s inverted decisions: acceptance record %s + replay %s = 1: %s" % (label, ar, ai, "OK" if ok else "FAILED"))
        return [] if ok else ["inverted decisions were not taken"]
    bad = []
    status = e2e.run(a.exe, d["replay"], dict(env, ALF_REPLAY="replay"), a.mpiexec)
    if status != 0:
        for folder in subdirs(d["replay"], groups):
            info = Path(folder) / "info"
            if info.is_file() and "FIN TIME:" in info.read_text(errors="replace"):
                return ["replay failed after writing FIN TIME"]
        first = subdirs(d["replay"], groups)[0]
        if expect == "stale" and os.path.exists(os.path.join(first, "info")) and e2e.device_backend(first):
            # the stale device copy can be caught by ALF itself (A30: "Unstable matrix", G difference 78 > 10): rejected
            out = open(os.path.join(first, "stdout"), errors="replace").read()
            m = re.search(r"^.*(unstable|error|differ).*$", out, re.I | re.M)
            print("%-26s stale device copy: the replay run stopped (%s)" % (label, m.group(0).strip() if m else "no message"))
            return []
        so = os.path.join(d["replay"], "stdout")
        out = open(so, errors="replace").read() if os.path.exists(so) else ""
        m = re.search(r"^.*unstable.*$", out, re.I | re.M)
        if expect == "fault" and m:
            # an injected fault that ALF's own precision check catches is rejected as well (#29: walker_sync dropping the fields)
            print("%-26s injected fault: the replay run stopped (%s)" % (label, m.group(0).strip()))
            return []
        return ["replay run failed (see %s/stdout)" % d["replay"]]
    if not completed(status, d["replay"], groups):
        return ["replay has no unique completion marker"]
    if not completed(e2e.run(a.exe, d["null"], dict(host, ALF_REPLAY="replay"), a.mpiexec), d["null"], groups):
        return ["null run failed (see %s/stdout)" % d["null"]]
    continuous = any(edits.get(k) == ".T." for k in CONTINUOUS) or "LRC" in edits.get("ham_name", "")
    try:
        # Only the local decision taken inside a vertex block can omit
        # its natural toggle and weight. The host comparison always has both.
        blocks = all("GPU vertex blocks (P2.11): ACTIVE" in (Path(folder) / "info").read_text(errors="replace")
                     for folder in subdirs(d["replay"], groups))
        recw, chk = check_events(d["record"], d["replay"], device_local=blocks)
        check_events(d["record"], d["null"])
    except ValueError as exc:
        return [str(exc)]
    nrec = len(recw)
    if not nrec and not continuous:
        bad.append("record run wrote no decisions")
    flips = sum(1 for c in chk if c[2] != "-1" and c[1] != c[2])
    wdiff = max([abs(c[3] - w) / max(1.0, abs(w)) for c, w in zip(chk, recw) if c[3] >= 0.0] + [0.0])
    worst, sweep, tol = 0.0, None, 1e-11
    for sr, sp, sn in zip(subdirs(d["record"], groups), subdirs(d["replay"], groups), subdirs(d["null"], groups)):
        info = open(os.path.join(sp, "info"), errors="replace").read()
        if expect in ("ok", "fault", "stale") and e2e.ACTIVE_TEXT not in info:
            bad.append("%s: GPU path not ACTIVE in the replay run" % os.path.basename(sp))
        if "ALF_GPU_STAB_BGS" in env:          # the QR settings (#55) must really have run in the replay
            for kind in ("decompose gpu_stab_bgs", "CGR gpu_stab_bgs_cgr"):
                m = re.search(r"GPU %s: calls (\d+)" % kind, info)
                if not m or m.group(1) == "0":
                    bad.append("%s: no '%s' calls in the replay run" % (os.path.basename(sp), kind))
        if expect == "refused" and "INACTIVE" not in info:
            bad.append("%s: GPU path not INACTIVE in the replay run" % os.path.basename(sp))
        gp = e2e.green_precision(sr)
        null = e2e.null_level(sr, sn)
        tol = max(tol, e2e.tolerance_rule(gp[0] if gp else None, null))
        bad += [f + " only in the replay run" for f in sorted(set(outputs(sp)) - set(outputs(sr)))]
        for f in outputs(sr):
            fa, fb = os.path.join(sp, f), os.path.join(sr, f)
            if not os.path.exists(fa):
                bad.append(f + " missing in the replay run")
            elif not f.endswith(".h5") and (e2e.nonfinite(fa) or e2e.nonfinite(fb)):
                bad.append(f + " holds NaN or Inf")
            elif filecmp.cmp(fa, fb, shallow=False):
                continue
            elif expect == "refused" or (f.startswith("confout") and not continuous):
                bad.append("%s differs (must be byte-identical)" % f)
            else:
                dd = e2e.numdiff(fa, fb)
                if dd is None:
                    bad.append(f + " layout differs")
                    continue
                worst = max(worst, dd[1])
                if f.endswith("_scal") and dd[1] > tol:
                    s = first_bad_sweep(fa, fb, tol)
                    sweep = s if sweep is None else min(sweep, s or sweep)
    out_of_rule = worst > tol
    print("%-26s decisions %d, flips %d, max weight diff %.2g; max scaled diff %.3g, tol %.2g%s" %
          (label, nrec, flips, wdiff, worst, tol, (", first sweep outside: %s" % sweep) if sweep else ""))
    if expect == "fault":
        return bad + ([] if out_of_rule else ["fault NOT rejected by the tolerance rule"])
    if expect == "stale":
        first = subdirs(d["replay"], groups)[0]
        skipped = sync_bytes(first)[2]
        device = e2e.device_backend(first)
        print("%-26s sync_skip: %d copies skipped, %s backend" % (label, skipped, "device" if device else "host"))
        if skipped == 0:
            bad.append("sync_skip skipped no copy (the synchronisation point was not reached)")
        if device:
            return bad + ([] if out_of_rule else ["stale device copy NOT rejected by the tolerance rule"])
    if expect == "ok" and record is not None:
        bad += bytes_check(label, subdirs(d["replay"], groups)[0], record, a.update_bytes)
    return bad + (["outside the tolerance rule"] if out_of_rule else [])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--start", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--mpiexec", default="")
    ap.add_argument("--groups", type=int, default=0, help="tempering build: replicas Temp_0 .. Temp_<n-1>, runs TEMPER_CASES")
    ap.add_argument("--only", default=None)
    ap.add_argument("--debug-build", action="store_true", help="the binary is a debug build (configure.sh DEBUG)")
    ap.add_argument("--replay-build", action="store_true", help="the binary is a replay build (configure.sh REPLAY, ticket #52): "
                    "reads only replay from the debug namelist; the cases that need other debug keys (fault injection, sync_skip) are skipped")
    ap.add_argument("--no-debug-cases", action="store_true", help="leave out the cases that need debug keys besides replay (the "
                    "ctest of a replay build); without it such a case is a skip and the exit code is e2e.SKIP_CODE")
    ap.add_argument("--generic-kernels", action="store_true", help="debug key generic_kernels = .true. in every run")
    ap.add_argument("--update-bytes", action="store_true", help="write the measured bytes per sweep into " + BYTES_RECORD)
    a = ap.parse_args()
    if a.replay_build and not a.debug_build and a.generic_kernels:
        ap.error("--generic-kernels sets the debug key generic_kernels: it needs a debug build (--debug-build), not --replay-build")
    if not (a.debug_build or a.replay_build):
        print("SKIPPED: the replay switch is in the debug namelist, which only a debug or replay build (configure.sh DEBUG / REPLAY) reads")
        return e2e.SKIP_CODE
    e2e.DEBUG_BUILD = True
    record = json.load(open(BYTES_RECORD)) if os.path.exists(BYTES_RECORD) else {}
    if a.generic_kernels:
        e2e.DEBUG_EXTRA = "generic_kernels = .true.\n"
        record = None
    fail = ran = skipped = 0
    for label, edits, env, expect in (TEMPER_CASES if a.groups else CASES):
        if a.only and not re.search(a.only, label):
            continue
        if any(k in e2e.DEBUG_ENV and k != "ALF_REPLAY" for k in env):
            if a.no_debug_cases:
                continue
            if not a.debug_build:
                print("%-26s SKIPPED: needs a debug build (debug key besides replay)" % label)
                skipped += 1
                continue
        ran += 1
        bad = run_case(a, label, edits, env, expect, a.groups, record)
        for b in bad:
            print("    " + b)
        print("%-26s %s" % (label, "OK" if not bad else "FAILED"))
        fail += bool(bad)
    if a.update_bytes:
        with open(BYTES_RECORD, "w") as f:
            json.dump(record, f, indent=1, sort_keys=True)
            f.write("\n")
        print("bytes per sweep written to " + BYTES_RECORD)
    return e2e.verdict(ran, skipped, fail)


if __name__ == "__main__":
    sys.exit(main())
