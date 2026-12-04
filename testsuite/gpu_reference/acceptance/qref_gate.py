#!/usr/bin/env python3
"""Gate types `qref` and `h5_identical` of verdict.py (ticket 207-5, second round): the QREF accuracy gates of ticket 207 judged by the
approved 207-2 gate (docs/gpu/scripts/nividia/t207_d5_gate.py --spec --spec-sha --prog --report), called on the harness's own evidence.

This module decides nothing about accuracy itself.  It checks that what the gate is given is the stamped evidence of this candidate, fills
the instance fields of the pre-registered spec from the harness records, writes the spec, runs the gate and maps its exit status:
  PASS 0 -> PASS;  FAIL 1 -> FAIL (a detection);  INPUT_ERROR 2, DEV-ONLY 3, TEST-ONLY 4, anything else -> INPUT_ERROR (never a pass, never a
  detection; DEV-ONLY = a gate no control trips, TEST-ONLY = a spec marked test_only: not acceptance verdicts).

Gate `qref` (acceptance file):
  id, type "qref", spec {the 207-2 gate spec, see t207_d5_gate.py; the instance fields binary_sha256, prog_sha and seeds may be the string
  "@harness", parameters_sha256 only in a DRAFT (lint); "@harness" seeds outside a DRAFT need acc* seeds in every run of the gate and its
  controls, checked against the driver's seeds record (check_acc_seeds)}, spec_template_sha256 (sha256 of canon(spec), canon = sorted keys, no blanks, + newline), runs [main run ids],
  ctl_runs {control role of the spec: [run ids]}, tools_sha256 {207-2 script: sha256} (TOOL_FILES), _reason.
  Instance fields (known only after the candidate is built and the seeds are drawn, VERIFICATION section 3): "@harness" is replaced by the
  value of the harness records: binary_sha256 = the ALF binary of the runs (build record from the verified tarball, = provenance of every
  run), prog_sha = the offline program of qbuilds.<path> (acc_qbuild.sh from the verified tarball), parameters_sha256 = the runs' parameters
  (= configs.<c>.parameters_sha256 when pre-registered), seeds = per role the seeds_sha256 of its runs (driver's seeds record, check_prov).  A
  concrete value in the template must equal the harness value.  The filled spec's sha256 is passed as --spec-sha and recorded in the verdict.
Before the gate runs, for every run of the gate (verdict-side checks, INPUT_ERROR on any failure):
  - check_prov (harness provenance, active lines, build from the candidate tarball, seeds record, MANDATORY offload);
  - env: the recorded environment holds exactly the declared ALF_GPU_* tokens, nothing with the prefix ALF (ALFSH_*, ALF_LA_TEST_*, ...), no
    LD_PRELOAD / LD_AUDIT, OMP_TARGET_OFFLOAD=MANDATORY, thread counts 1, and otherwise only the harness's own variables (ENV_BASE) and the
    names the acceptance file lists in qref_env_allowed (what its env file sets; the lint and this check refuse debug-like names there, case-
    insensitively) or pins with their exact value in qref_env_pinned (only pairs of the allow-list PIN_OK): everything the gate cannot see is
    refused here; the declared fault variables of a run (its role's) and nothing else; a main run never carries ALF_GPU_FAULT*;
  - no symbolic link anywhere in the run directory; stamp: exactly one qref_stamp line of the attempt log for the run directory, and every
    regular file of the run directory (records, provenance, qproc/: qref.txt, qref_proc.json, qref_manifest.txt, acc_qproc.json, the kept
    dumps, ...) has the stamped sha256, no file added or missing (checked again after the gate);
  - the binary from the candidate (build source src, no base_* build); the run's env file = its build record's (sha256);
  - acc_qproc.json: processing exit 0, the spec's arguments (path, qs, nul, hostin, keep), the pre-registered script hashes, the build record
    used; machine (host, /etc/machine-id, libopenblas of the program) = qref_proc.json's = the machine running this verdict;
  - offline build record bin/qref_<path>.qbuild.json: from the candidate (sha, verified tarball), source hash = spec src_sha, program on
    disk = its prog_sha256, scripts = tools_sha256;
  - bridge records qproc/{parameters,info,run.log,provenance.json,stamp.txt} = the harness provenance (acc_qproc.sh wrote them from it).
Harness controls (a control of a qref gate, resolve_control sets _control_of), per gate one of two kinds (fix round 4, manager decision
2026-11-02):
  - swap control, replace {"runs": [...]}: its main runs are qref_swap:dev:var8 copies of the gate's main runs, in the order of the gate's
    main runs; a gate FAIL counts as a detection only through the device (control_detection), else INPUT_ERROR "uninformative control";
  - fault control, replace {"fault_runs": [...]}: declared debug control runs (acc seeds of the driver's record, own seed sets, the build and
    config of the main runs) whose ALF_GPU_* env is exactly env_roles.main plus ALF_GPU_FAULT_TAU=eps:<x> (optionally ALF_GPU_FAULT_TAU_AT=
    <nst>:<nfe>), values as the 207-2 gate's FAULTS table accepts them.  The 207-2 gate fixes the env of its main role in code, so fault runs
    cannot be its "main" runs: the harness calls the gate on the gate's own runs plus the fault runs as one more run-control role (HROLE) with
    one control per gate of the spec (HCTL<gate>, trips that gate: the gate's statistic, pool and bound applied to the fault runs' device
    output 'dev').  Detection (outcome FAIL) only if the report shows a fault runs' device value above its bound while the device and every
    control of the spec behave as on the clean runs (fault_detection); fault runs' device within every bound: outcome PASS (the fault is not
    killed, never a detection); a refused, missing or crashed run, a gate INPUT_ERROR / DEV-ONLY / TEST-ONLY: INPUT_ERROR.
Gate `h5_identical`: pairs [[on, off]] of runs with the same build, config and seeds, `on` with ALF_GPU_TAUDIAG_QREF, `off` without any
ALF_GPU_* variable; every dataset of data.h5 byte-identical.

CLI:  qref_gate.py machine PROGRAM    the machine record (JSON) used by acc_qproc.sh and checked by the verdict
      qref_gate.py stamp RUNDIR       the stamp object (JSON) of a run directory (the driver writes it into the attempt log)
"""
import hashlib
import importlib.util
import json
import math
import os
import re
import shutil
import signal
import socket
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.abspath(os.path.join(HERE, "..", "..", "..", "docs", "gpu", "scripts", "nividia"))
TOOL_FILES = ("t207_d5_proc.sh", "t207_d5_qparse.py", "t207_d5_agg.py", "t207_d5_gate.py", "t207_d5_qref.F90", "t207_d5_build.sh",
              "t207_d5_qbuild.sh")
STRIDE = "3"  # decision 35
HARNESS = "@harness"
SWAP_KIND = "qref_swap:dev:var8"  # mutate.py: the only harness control of a qref gate
SWAP_MEMBER = "var8"
INSTANCE = ("binary_sha256", "prog_sha", "parameters_sha256", "seeds")
GATE_EXIT = {0: "PASS", 1: "FAIL", 2: "INPUT_ERROR", 3: "DEV-ONLY", 4: "TEST-ONLY"}
# the variables acc_run.sh itself puts into a run's environment (env -i + its own exports) and those bash adds
ENV_BASE = ("HOME", "USER", "LANG", "LC_ALL", "PATH", "TMPDIR", "PWD", "OLDPWD", "SHLVL", "_", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
            "MKL_NUM_THREADS", "OMP_TARGET_OFFLOAD", "ONEAPI_DEVICE_SELECTOR")
# names that may never be allowed by qref_env_allowed (lint): debug / fault / steering variables the gate cannot see; matched case-insensitively
# (fix round 4: NEOReadDebugKeys slipped past .*DEBUG.*)
ENV_NEVER = re.compile(r"^(ALF.*|LD_PRELOAD|LD_AUDIT|OMP_.*|LIBOMPTARGET_.*|KMP_.*|GOMP_.*|NV_ACC_.*|NVCOMPILER_.*|PGI_.*|ACC_.*|CUDA_.*|CUBLAS_.*|"
                       r"CUSOLVER_.*|ZE_.*|SYCL_.*|IGC_.*|NEO.*|MKL_.*|OPENBLAS_.*|.*DEBUG.*|.*FAULT.*|ONEAPI_DEVICE_SELECTOR)$", re.IGNORECASE)
# qref_env_pinned {NAME: value} (fix round 3; fix round 4: a positive allow-list in code instead of a deny-list): a variable the env file sets
# that ENV_NEVER refuses by name although its value is harmless, allowed only with exactly the pre-registered value, and only the pairs listed
# here (intel: NEO_CACHE_PERSISTENT=0, the confinement setting of ~/alf-gpu/env/intel.sh: no compiled-kernel cache outside ~/alf-gpu).  Every
# other name or value is refused by the lint and by the verdict's env check; extending this table is a reviewed code change.
PIN_OK = {"NEO_CACHE_PERSISTENT": {"0"}}
# harness fault control (fix round 4): the fault variables a fault run adds to env_roles.main, and the run-control role and control names the
# harness gives the fault runs in the derived spec (a spec may not use these names itself)
FAULT_VARS = ("ALF_GPU_FAULT_TAU", "ALF_GPU_FAULT_TAU_AT")
HROLE = "harness_fault"
HCTL = "harness_fault_"
GATE_TIMEOUT_S = 7200  # hang guard of the 207-2 gate subprocess (decision 16), not a criterion: the gate re-runs the offline program on the kept
                       # dumps (6x6 dry run: a few seconds; a 12x12 acceptance set with ~10x the dumps stays far below); qref_gate_timeout_s overrides
STAMP_SKIP = ("tmp",)  # the run's own TMPDIR is not evidence


def canon(obj):
    return (json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False) + "\n").encode()


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def is_sha(x):
    return isinstance(x, str) and re.match(r"^[0-9a-f]{64}$", x) is not None


_MODS = {}


def _load(name):
    if name not in _MODS:
        sys.dont_write_bytecode = True
        sp = importlib.util.spec_from_file_location("qref_gate_" + name, os.path.join(TOOLS, name + ".py"))
        m = importlib.util.module_from_spec(sp)
        sp.loader.exec_module(m)
        _MODS[name] = m
    return _MODS[name]


# ------------------------------------------------------------------ machine record and stamps (shared with acc_qproc.sh / acc_driver.py)
PROC_MACHINE = ("host", "machine_id_sha256", "openblas", "openblas_sha256")  # the fields t207_d5_proc.sh writes into qref_proc.json


def machine_record(prog):
    """host name, sha256 of /etc/machine-id, the libopenblas the program loads (ldd) with its sha256 (the fields of t207_d5_proc.sh), and every
    library ldd resolves for the program (soname -> real path and sha256; "not found" -> null): what the exact re-processing depends on"""
    def h(p):
        try:
            return sha(p)
        except OSError:
            return None
    blas, libs = None, {}
    try:
        out = subprocess.run(["ldd", prog], capture_output=True, text=True, env={"PATH": "/usr/bin:/bin"}).stdout
        for ln in out.splitlines():
            t = ln.split()
            if len(t) >= 3 and t[1] == "=>":
                name, path = t[0], (os.path.realpath(t[2]) if t[2].startswith("/") else None)
            elif t and t[0].startswith("/"):
                name, path = t[0], os.path.realpath(t[0])   # the dynamic loader
            else:
                continue                                     # linux-vdso (no file)
            libs[name] = {"path": path, "sha256": h(path) if path else None}
            if blas is None and name.startswith("libopenblas") and path:
                blas = path
    except OSError:
        pass
    return {"host": socket.gethostname(), "machine_id_sha256": h("/etc/machine-id"), "openblas": blas, "openblas_sha256": h(blas) if blas else None,
            "libs": libs}


def stamp_object(rd):
    """sha256 of every regular file of a run directory (relative path; the run's tmp/ excluded); a symbolic link is an error"""
    if os.path.islink(os.path.normpath(rd)):
        raise ValueError(f"run directory {rd} is a symbolic link")
    rd = os.path.realpath(rd)
    files = {}
    for top, dirs, fs in os.walk(rd):
        rel = os.path.relpath(top, rd)
        if rel == ".":
            dirs[:] = [d for d in dirs if d not in STAMP_SKIP]
        for d in dirs:
            if os.path.islink(os.path.join(top, d)):
                raise ValueError(f"symbolic link {os.path.join(top, d)}")
        for f in fs:
            p = os.path.join(top, f)
            if os.path.islink(p) or not os.path.isfile(p):
                raise ValueError(f"symbolic link or special file {p}")
            files[os.path.normpath(os.path.join(rel, f))] = sha(p)
    return {"run_dir": rd, "files": files}


def stamp_line(who, cand, rid, obj):
    return f"qref_stamp {who} {cand} {rid} " + json.dumps(obj, sort_keys=True, separators=(",", ":"))


def find_stamp(V, acc, rd):
    lines = acc.get("_attempt_lines")
    if lines is None:
        raise V.InputFail("qref gate: no attempt log given (--attempts): the QREF evidence is bound to the run by the stamps there")
    rd = os.path.realpath(rd)
    hits = []
    for ln in lines:
        t = ln.split(None, 5)          # TIME qref_stamp WHO CANDIDATE RUNID JSON (the JSON has no blanks)
        if len(t) == 6 and t[1] == "qref_stamp":
            try:
                o = json.loads(t[5])
            except ValueError:
                continue
            if o.get("run_dir") == rd:
                hits.append((t, o))
    if len(hits) != 1:
        raise V.InputFail(f"{os.path.basename(rd)}: {len(hits)} qref_stamp lines for {rd} in the attempt log (exactly one required)")
    t, o = hits[0]
    if not acc.get("candidate_sha") or not t[3].startswith(acc["candidate_sha"][:12]):
        raise V.InputFail(f"{os.path.basename(rd)}: stamp of candidate {t[3]}, not {acc.get('candidate_sha')}")
    return o


def check_stamp(V, acc, rd, stamp=None):
    rid = os.path.basename(os.path.normpath(rd))
    stamp = stamp or find_stamp(V, acc, rd)
    try:
        now = stamp_object(rd)
    except ValueError as e:
        raise V.InputFail(f"{rid}: {e} (the harness refuses symbolic links in its run directories)")
    want = stamp.get("files", {})
    if set(now["files"]) != set(want):
        raise V.InputFail(f"{rid}: files differ from the stamp: added {sorted(set(now['files']) - set(want))[:3]}, "
                          f"missing {sorted(set(want) - set(now['files']))[:3]}")
    bad = sorted(f for f in want if now["files"][f] != want[f])
    if bad:
        raise V.InputFail(f"{rid}: {len(bad)} files changed after the stamp (first {bad[0]})")
    return stamp


# ------------------------------------------------------------------ lint
def _num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def fault_extra(spec, tokens):
    """the fault variables of a harness fault run (fix round 4): its env must be exactly env_roles.main of the spec plus ALF_GPU_FAULT_TAU=eps:<x>
    and optionally ALF_GPU_FAULT_TAU_AT=<nst>:<nfe>, each value as the 207-2 gate's FAULTS table accepts it for the spec's path (0 < x < 1e300);
    returns {name: value} of the fault variables, raises ValueError otherwise"""
    env = {}
    for t in tokens:
        if not (isinstance(t, str) and t.startswith("ALF_GPU_") and "=" in t):
            raise ValueError(f"{t!r} is not an ALF_GPU_* assignment (a QREF run declares only ALF_GPU_* variables)")
        k, v = t.split("=", 1)
        if k in env:
            raise ValueError(f"{k} given twice")
        env[k] = v
    main = (spec.get("env_roles") or {}).get("main")
    rest = {k: v for k, v in env.items() if k not in FAULT_VARS}
    if not isinstance(main, dict) or rest != main:
        raise ValueError(f"the env besides {'/'.join(FAULT_VARS)} must be exactly env_roles.main of the spec "
                         f"(differs in {sorted(set(rest.items()) ^ set((main or {}).items()))})")
    f = {k: v for k, v in env.items() if k in FAULT_VARS}
    if "ALF_GPU_FAULT_TAU" not in f:
        raise ValueError("a fault run needs ALF_GPU_FAULT_TAU=eps:<x> (ALF_GPU_FAULT_TAU_AT only together with it)")
    GATE = _load("t207_d5_gate")
    for k, v in sorted(f.items()):
        paths, rx, _meaning = GATE.FAULTS[k]
        m = rx.match(v)
        ok = spec.get("path") in paths and m is not None
        if ok and k == "ALF_GPU_FAULT_TAU":
            x = float(m.group(1).replace("d", "e").replace("D", "e"))
            ok = 0 < x < 1e300
        if not ok:
            raise ValueError(f"{k}={v} is not a fault value the 207-2 gate accepts for the {spec.get('path')} path ({rx.pattern})")
    return f


def check_acc_seeds(V, acc, root, rid, why):
    """fix round 4: an acceptance seed set is checked against the driver's seeds record, not by its name alone: the record holds the run's set
    for its config (an acc* set, i.e. drawn or mapped by the driver after the freeze), the run's provenance has exactly that hash, the hash is
    not the committed dev seeds of the config and no other acc* set of the config has the same hash"""
    rec = acc.get("_seeds_record")
    decl = acc["runs"][rid]
    s, cfg = str(decl.get("seeds", "dev")), decl["config"]
    key = f"{s}/{cfg}"
    if rec is None:
        raise V.InputFail(f"qref gate: {why}: no seeds record of the driver was given (--seeds-record)")
    if not s.startswith("acc") or key not in rec:
        raise V.InputFail(f"qref gate: {why}: {rid}: seed set {s} is not an acceptance set of the driver's seeds record (no entry {key}; dev "
                          f"seeds only with concrete hashes in the spec)")
    p = json.loads(V.read(os.path.join(root, rid, "provenance.json")))
    got = (p.get("inputs") or {}).get("seeds_sha256")
    if rec[key] != got:
        raise V.InputFail(f"qref gate: {why}: {rid}: seeds {str(got)[:16]} are not the driver's record for {key} ({str(rec[key])[:16]})")
    if rec[key] == rec.get(f"dev/{cfg}"):
        raise V.InputFail(f"qref gate: {why}: {rid}: the record's {key} equals the committed dev seeds of {cfg}")
    twin = sorted(k for k, v in rec.items() if k != key and k.startswith("acc") and k.endswith("/" + cfg) and v == rec[key])
    if twin:
        raise V.InputFail(f"qref gate: {why}: {rid}: the record's {key} has the same hash as {twin} (not a distinct seed set)")


def lint(V, acc):
    errs = []
    runs, builds = acc.get("runs", {}), acc.get("builds", {})
    draft = "DRAFT" in acc.get("_status", "")
    used_paths, used_runs = set(), set()
    for n in acc.get("qref_env_allowed", []):
        if not isinstance(n, str) or ENV_NEVER.match(n) or n in ENV_BASE:
            errs.append(f"qref_env_allowed: {n!r} may not be allowed (debug, fault or steering variable, or a harness variable)")
    pin = acc.get("qref_env_pinned", {})
    if not isinstance(pin, dict):
        errs.append("qref_env_pinned must be {NAME: exact value}")
        pin = {}
    for n, v in pin.items():
        if n not in PIN_OK or not isinstance(v, str) or v not in PIN_OK[n] or n in ENV_BASE or n in acc.get("qref_env_allowed", []):
            errs.append(f"qref_env_pinned: {n!r}={v!r} may not be pinned (only the pairs of the allow-list PIN_OK in qref_gate.py: "
                        f"{ {k: sorted(x) for k, x in PIN_OK.items()} }; not a harness variable, not also in qref_env_allowed)")
    if pin and not acc.get("_qref_env_pinned_reason"):
        errs.append("qref_env_pinned needs _qref_env_pinned_reason (which env file sets it and why the value is harmless)")
    if "qref_gate_timeout_s" in acc and not (_num(acc["qref_gate_timeout_s"]) and acc["qref_gate_timeout_s"] > 0):
        errs.append("qref_gate_timeout_s must be a positive number (hang guard of the gate subprocess)")
    controls = acc.get("controls", [])
    for g in acc.get("gates", []):
        if g.get("type") == "h5_identical":
            for p in g.get("pairs", []):
                if len(p) != 2 or any(x not in runs for x in p):
                    errs.append(f"gate {g['id']}: pair {p} must name two declared runs")
                    continue
                a, b = runs[p[0]], runs[p[1]]
                if (a["build"], a["config"], a.get("seeds", "dev")) != (b["build"], b["config"], b.get("seeds", "dev")):
                    errs.append(f"gate {g['id']}: pair {p}: build, config and seeds must be the same")
                if not any(kv.startswith("ALF_GPU_TAUDIAG_QREF=") for kv in a.get("env", [])):
                    errs.append(f"gate {g['id']}: run {p[0]} has no ALF_GPU_TAUDIAG_QREF (the 'on' run)")
                if any(kv.startswith(V.DEBUG_PREFIXES) for kv in b.get("env", [])):
                    errs.append(f"gate {g['id']}: run {p[1]} (the 'off' run) carries debug variables")
                used_runs.update(p)
            continue
        if g.get("type") != "qref":
            continue
        gid = g.get("id")
        spec = g.get("spec")
        if not isinstance(spec, dict):
            errs.append(f"gate {gid}: spec (the 207-2 gate spec) missing")
            continue
        try:
            if hashlib.sha256(canon(spec)).hexdigest() != g.get("spec_template_sha256"):
                errs.append(f"gate {gid}: spec_template_sha256 is not the sha256 of the canonical spec "
                            f"({hashlib.sha256(canon(spec)).hexdigest()})")
        except (TypeError, ValueError) as e:
            errs.append(f"gate {gid}: spec not serialisable: {e}")
            continue
        if "test_only" in spec and not draft:
            errs.append(f"gate {gid}: a spec marked test_only can never PASS: only in a DRAFT file")
        ts = g.get("tools_sha256")
        if not (isinstance(ts, dict) and set(ts) == set(TOOL_FILES) and all(is_sha(v) for v in ts.values())):
            errs.append(f"gate {gid}: tools_sha256 must give exactly the sha256 of {', '.join(TOOL_FILES)}")
        path = spec.get("path")
        if path not in ("def", "log"):
            errs.append(f"gate {gid}: spec.path must be def or log")
            continue
        used_paths.add(path)
        mains, ctl = g.get("runs", []), g.get("ctl_runs", {})
        if not (isinstance(mains, list) and mains and isinstance(ctl, dict)):
            errs.append(f"gate {gid}: runs (main run ids, a non-empty list) and ctl_runs ({{role: [run ids]}}) required")
            continue
        roles = {"main": list(mains), **{r: list(v) for r, v in ctl.items()}}
        if spec.get("n_runs") != {r: len(v) for r, v in roles.items()}:
            errs.append(f"gate {gid}: spec.n_runs {spec.get('n_runs')} differs from the runs per role {({r: len(v) for r, v in roles.items()})}")
        er = spec.get("env_roles", {})
        if not isinstance(er, dict) or er.get("main", {}).get("ALF_GPU_TAUDIAG_QREF") != STRIDE:
            errs.append(f"gate {gid}: env_roles.main ALF_GPU_TAUDIAG_QREF must be {STRIDE} (decision 35)")
        for k in INSTANCE:
            if k not in spec:
                errs.append(f"gate {gid}: spec.{k} missing (a value or \"{HARNESS}\")")
        if not draft and not is_sha(spec.get("parameters_sha256")):
            errs.append(f"gate {gid}: spec.parameters_sha256 must be concrete outside a DRAFT (known at pre-registration; manager decision 2026-11-01)")
        if not draft and spec.get("seeds") == HARNESS:  # the driver's seeds record pins only acc* sets (fresh, drawn after the freeze); the verdict
            # checks every run against the record itself (check_acc_seeds), this is the static part
            ctl_rep = [rid for c in controls if c.get("like") == gid for k in ("runs", "fault_runs") for rid in c.get("replace", {}).get(k, [])]
            devs = [rid for rid in [x for v in roles.values() for x in v] + ctl_rep if not str(runs.get(rid, {}).get("seeds", "dev")).startswith("acc")]
            if devs:
                errs.append(f"gate {gid}: spec.seeds \"{HARNESS}\" outside a DRAFT needs acceptance (acc*) seeds for every run of the gate and its "
                            f"controls; dev seeds only with concrete hashes in the spec: {devs}")
        # the gate's own spec check, with the instance fields filled by dummies (unique seeds per run)
        try:
            GATE = _load("t207_d5_gate")
            dummy = json.loads(json.dumps(spec))
            for k in ("binary_sha256", "prog_sha", "parameters_sha256"):
                if dummy.get(k) == HARNESS:
                    dummy[k] = "0" * 64
            if dummy.get("seeds") == HARNESS:
                dummy["seeds"] = {r: [hashlib.sha256(f"{r}/{x}".encode()).hexdigest() for x in v] for r, v in roles.items()}
            _s, table = GATE.check_spec(dummy)
        except Exception as e:  # InputError of the gate, or anything else: the spec cannot be evaluated
            errs.append(f"gate {gid}: the 207-2 gate refuses the spec: {e}")
            table = None
        try:
            QP = _load("t207_d5_qparse")
        except Exception as e:
            errs.append(f"gate {gid}: cannot load t207_d5_qparse.py: {e}")
            QP = None
        nul = ",".join(str(c) for c in spec.get("nul", [])) if isinstance(spec.get("nul"), list) else None
        for role, ids in roles.items():
            for rid in ids:
                used_runs.add(rid)
                r = runs.get(rid)
                if r is None:
                    errs.append(f"gate {gid}: run {rid} not declared")
                    continue
                if not builds.get(r["build"], {}).get("gpu", True):
                    errs.append(f"gate {gid}: run {rid} is a CPU build (the device under test must run)")
                if str(r.get("build", "")).startswith("base_"):
                    errs.append(f"gate {gid}: run {rid} is a base build (QREF runs judge the candidate)")
                if not r.get("allow_debug"):
                    errs.append(f"gate {gid}: run {rid} needs allow_debug")
                q = r.get("qref")
                if not isinstance(q, dict) or set(q) != {"path", "qs", "nul", "hostin", "keep"}:
                    errs.append(f"gate {gid}: run {rid}: qref entry {{path, qs, nul, hostin, keep}} required")
                    continue
                if (q["path"], q["qs"], q["nul"], q["hostin"], q["keep"]) != (path, spec.get("qs"), nul, spec.get("hostin"), spec.get("keep")):
                    errs.append(f"gate {gid}: run {rid}: qref {q} differs from the spec's path/qs/nul/hostin/keep")
                if not (isinstance(q["keep"], int) and q["keep"] >= 1):
                    errs.append(f"gate {gid}: run {rid}: keep must be >= 1 (retention, decision 33)")
                if any(not kv.startswith("ALF_GPU_") for kv in r.get("env", [])):
                    errs.append(f"gate {gid}: run {rid}: a QREF run may declare only ALF_GPU_* variables (the gate sees no other)")
                    continue
                if role == "main" and any(kv.startswith("ALF_GPU_FAULT") for kv in r.get("env", [])):
                    errs.append(f"gate {gid}: main run {rid} declares fault variables (ALF_GPU_FAULT*: only in declared control runs)")
                if table is not None and QP is not None:
                    try:
                        got = QP.role_of_env(QP.parse_env_tokens(r.get("env", []), f"run {rid} env"), table)
                        if got != role:
                            errs.append(f"gate {gid}: run {rid} is listed for role {role}, its env is that of role {got}")
                    except Exception as e:
                        errs.append(f"gate {gid}: run {rid}: {e}")
        if HROLE in (er if isinstance(er, dict) else {}) or any(str(c.get("name", "")).startswith(HCTL) for c in spec.get("controls", [])
                                                                if isinstance(c, dict)):
            errs.append(f"gate {gid}: the spec uses the role {HROLE} or a control name {HCTL}* (reserved for the harness fault control)")
        gate_ids = {x for v in roles.values() for x in v}
        main_builds = {runs[x]["build"] for x in mains if x in runs}
        main_cfgs = {runs[x]["config"] for x in mains if x in runs}
        for c in controls:
            if c.get("like") != gid:
                continue
            cid = c.get("id")
            rp = c.get("replace", {})
            kinds = [k for k in ("runs", "fault_runs") if k in rp]
            if set(rp) - {"runs", "fault_runs"} or len(kinds) != 1:
                errs.append(f"control {cid}: a qref control may replace only runs (qref_swap copies of the main runs) or fault_runs (device "
                            f"output-fault runs), exactly one of runs / fault_runs (got {sorted(rp)})")
                continue
            if c.get("expect", "FAIL") != "FAIL" and not (draft and kinds == ["fault_runs"] and c.get("expect") == "PASS" and c.get("_reason")):
                errs.append(f"control {cid}: a qref harness control must expect FAIL (a DRAFT may declare a fault control expect PASS with a _reason)")
            if kinds == ["runs"]:
                srcs = []
                for rid in rp.get("runs", []):
                    used_runs.add(rid)
                    if rid not in runs or not runs[rid].get("qref"):
                        errs.append(f"control {cid}: run {rid} is not a declared QREF run")
                    m = [x for x in acc.get("mutations", []) if x.get("dst") == rid]
                    if len(m) != 1 or m[0].get("kind") != SWAP_KIND:
                        errs.append(f"control {cid}: run {rid} must be a mutations entry of kind {SWAP_KIND} (the harness control of a qref gate)")
                    else:
                        srcs.append(m[0].get("src"))
                if srcs != list(mains):  # fix round 4: control_detection compares run by run, so the order is the main runs' order
                    errs.append(f"control {cid}: the {SWAP_KIND} copies must be made from exactly the gate's main runs {mains}, in that order "
                                f"(sources {srcs})")
                continue
            # fault control (fix round 4, manager decision 2026-11-02)
            fr = rp["fault_runs"]
            if not (isinstance(fr, list) and fr and len(set(fr)) == len(fr)):
                errs.append(f"control {cid}: fault_runs must be a non-empty list of distinct run ids")
                continue
            fenv = []
            fseeds = []
            gate_seeds = {str(runs[x].get("seeds", "dev")) for x in gate_ids if x in runs}
            for rid in fr:
                used_runs.add(rid)
                r = runs.get(rid)
                if r is None:
                    errs.append(f"control {cid}: fault run {rid} not declared")
                    continue
                if rid in gate_ids:
                    errs.append(f"control {cid}: fault run {rid} is also a run of gate {gid}")
                if any(x.get("dst") == rid for x in acc.get("mutations", [])):
                    errs.append(f"control {cid}: fault run {rid} is a mutation destination (a fault run is a real run)")
                if {r.get("build")} != main_builds or {r.get("config")} != main_cfgs:
                    errs.append(f"control {cid}: fault run {rid} must have the same build and config as the main runs (same binary, same "
                                f"parameters; {r.get('build')}/{r.get('config')} vs {sorted(main_builds)}/{sorted(main_cfgs)})")
                if not r.get("allow_debug"):
                    errs.append(f"control {cid}: fault run {rid} needs allow_debug (a declared debug control run)")
                q = r.get("qref")
                if not isinstance(q, dict) or (q.get("path"), q.get("qs"), q.get("nul"), q.get("hostin"), q.get("keep")) != \
                        (path, spec.get("qs"), nul, spec.get("hostin"), spec.get("keep")) or set(q) != {"path", "qs", "nul", "hostin", "keep"}:
                    errs.append(f"control {cid}: fault run {rid}: qref entry must equal the spec's path/qs/nul/hostin/keep")
                s = str(r.get("seeds", "dev"))
                if not s.startswith("acc"):
                    errs.append(f"control {cid}: fault run {rid} must use its own acceptance (acc*) seed set (got {s})")
                if s in gate_seeds or s in fseeds:
                    errs.append(f"control {cid}: fault run {rid}: seed set {s} is used by another run of the gate or control (own seeds required)")
                fseeds.append(s)
                try:
                    fault_extra(spec, r.get("env", []))
                    fenv.append(tuple(sorted(r.get("env", []))))
                    if table is not None and QP is not None:
                        same = [ro for ro, want in table.items() if want == QP.parse_env_tokens(r.get("env", []), f"run {rid} env")]
                        if same:
                            errs.append(f"control {cid}: fault run {rid} has the same env as role {same} of the spec (the gate would take it for "
                                        f"that role)")
                except ValueError as e:
                    errs.append(f"control {cid}: fault run {rid}: {e}")
            if len(set(fenv)) > 1:
                errs.append(f"control {cid}: all fault runs of a control must have the same env")
    for p in sorted(used_paths):
        qb = acc.get("qbuilds", {}).get(p)
        if not (isinstance(qb, dict) and isinstance(qb.get("configure"), str) and isinstance(qb.get("qflags"), str)):
            errs.append(f"qbuilds.{p}: configure and qflags required (offline program of path {p})")
        elif any(t.upper().startswith("GPU=") for t in qb["configure"].split()):
            errs.append(f"qbuilds.{p}: the oracle is a CPU build")
    for rid, r in runs.items():
        if r.get("qref") and rid not in used_runs:
            errs.append(f"run {rid}: has a qref entry, but no qref gate or control uses it")
    return errs


# ------------------------------------------------------------------ the gate
def check_tools(V, g):
    ts = g.get("tools_sha256", {})
    for f in TOOL_FILES:
        if not is_sha(ts.get(f)):
            raise V.InputFail(f"qref gate: tools_sha256 lacks {f}")
        if sha(V.need(os.path.join(TOOLS, f))) != ts[f]:
            raise V.InputFail(f"qref gate: {f} differs from the pre-registered script (sha256)")


def check_env(V, rid, p, decl, acc, bdecl):
    env = p.get("env", {})
    if not env:
        raise V.InputFail(f"{rid}: no recorded environment")
    tok = sorted(f"{k}={v}" for k, v in env.items() if k.startswith("ALF_GPU_"))
    if tok != sorted(decl.get("env", [])):
        raise V.InputFail(f"{rid}: recorded ALF_GPU_* {tok} differ from the declared env {sorted(decl.get('env', []))}")
    pin = acc.get("qref_env_pinned", {})
    off = sorted(f"{k}={v!r}" for k, v in pin.items() if v not in PIN_OK.get(k, ()))
    if off:  # fix round 4: the allow-list in code also binds the verdict (an acceptance file that bypassed the lint)
        raise V.InputFail(f"{rid}: qref_env_pinned {off} is outside the allow-list PIN_OK of qref_gate.py "
                          f"{ {k: sorted(x) for k, x in PIN_OK.items()} }: such a variable may not be pinned")
    bad_allowed = sorted(n for n in acc.get("qref_env_allowed", []) if not isinstance(n, str) or ENV_NEVER.match(n))
    if bad_allowed:
        raise V.InputFail(f"{rid}: qref_env_allowed names {bad_allowed} that may never be allowed (debug, fault or steering variables)")
    allowed = set(ENV_BASE) | set(acc.get("qref_env_allowed", [])) | set(pin)
    bad = sorted(k for k in env if not k.startswith("ALF_GPU_") and (k.startswith("ALF") or k in ("LD_PRELOAD", "LD_AUDIT") or k not in allowed))
    if bad:
        raise V.InputFail(f"{rid}: variables the QREF gate cannot see are refused in a QREF run: {bad} (allowed besides the declared ALF_GPU_*: "
                          f"the harness variables, qref_env_allowed and qref_env_pinned)")
    wrong = sorted(f"{k}={env.get(k)!r} (pinned {v!r})" for k, v in pin.items() if env.get(k) != v)
    if wrong:
        raise V.InputFail(f"{rid}: pinned variables without their pre-registered value (qref_env_pinned): {wrong}")
    if env.get("OMP_TARGET_OFFLOAD") != "MANDATORY":
        raise V.InputFail(f"{rid}: OMP_TARGET_OFFLOAD={env.get('OMP_TARGET_OFFLOAD')!r} (MANDATORY required: another value can make 'dev' a host result)")
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        if env.get(k) != "1":
            raise V.InputFail(f"{rid}: {k}={env.get(k)!r}, the harness sets 1")
    if "ONEAPI_DEVICE_SELECTOR" in env and ("GPU=intel" not in bdecl["configure"].split() or env["ONEAPI_DEVICE_SELECTOR"] != "level_zero:0"):
        raise V.InputFail(f"{rid}: ONEAPI_DEVICE_SELECTOR={env['ONEAPI_DEVICE_SELECTOR']!r} in a run that is not a GPU=intel run pinned to level_zero:0")


def check_run(V, g, acc, root, rid, role, mach_cache):
    """all verdict-side checks of one QREF run; returns its instance values and the qproc directory"""
    spec = g["spec"]
    rd = os.path.join(root, rid)
    p = V.check_prov(rd, acc, 0)
    decl = acc["runs"][rid]
    bdecl = acc["builds"][decl["build"]]
    if p["build"].get("source") != "src" or decl["build"].startswith("base_"):
        raise V.InputFail(f"{rid}: binary built from source {p['build'].get('source')!r} (build {decl['build']}): a QREF run judges the candidate "
                          f"(source 'src'), never the base")
    if not is_sha(p.get("env_file_sha256")) or p.get("env_file_sha256") != p["build"].get("env_file_sha256"):
        raise V.InputFail(f"{rid}: the run's env file {str(p.get('env_file_sha256'))[:16]} is not the one of its build record "
                          f"{str(p['build'].get('env_file_sha256'))[:16]} (it could re-point the device libraries)")
    check_env(V, rid, p, decl, acc, bdecl)
    if role == "main" and any(str(kv).startswith("ALF_GPU_FAULT") for kv in decl.get("env", [])):
        raise V.InputFail(f"{rid}: a main run with fault variables (ALF_GPU_FAULT*: only in declared control runs)")
    if role == HROLE:
        try:
            fault_extra(spec, decl.get("env", []))
        except ValueError as e:
            raise V.InputFail(f"{rid}: not a fault run of this gate: {e}")
        if p.get("mutated"):
            raise V.InputFail(f"{rid}: a fault run must be a real run, not a mutated copy ({p['mutated']})")
    stamp = check_stamp(V, acc, rd)
    if stamp["files"].get("provenance.json") != sha(os.path.join(rd, "provenance.json")):
        raise V.InputFail(f"{rid}: provenance.json not stamped")
    q = os.path.join(rd, "qproc")
    if not os.path.isdir(q):
        raise V.InputFail(f"{rid}: no qproc/ directory (the QREF processing did not run)")
    ap = json.loads(V.read(os.path.join(q, "acc_qproc.json")))
    if ap.get("schema") != "alf-acc-qproc/1" or ap.get("proc_rc") != 0:
        raise V.InputFail(f"{rid}: acc_qproc.json: processing status {ap.get('proc_rc')}")
    want_args = {"path": spec["path"], "qs": spec["qs"], "nul": ",".join(str(c) for c in spec["nul"]), "hostin": spec["hostin"], "keep": spec["keep"]}
    if ap.get("args") != want_args or decl.get("qref") != want_args:
        raise V.InputFail(f"{rid}: processing arguments {ap.get('args')} / declared {decl.get('qref')} differ from the spec's {want_args}")
    if any(ap.get("tools_sha256", {}).get(f) != g["tools_sha256"][f] for f in TOOL_FILES):
        raise V.InputFail(f"{rid}: the scripts used at processing time differ from the pre-registered ones")
    qbf = os.path.join(root, "..", "bin", f"qref_{spec['path']}.qbuild.json")
    rec = json.loads(V.read(qbf))
    if sha(qbf) != ap.get("qbuild_sha256"):
        raise V.InputFail(f"{rid}: the offline build record changed after the processing, or is not the one used")
    cand = p["build"].get("candidate", {})
    if rec.get("schema") != "alf-acc-qbuild/1" or rec.get("path") != spec["path"] or not is_sha(rec.get("prog_sha256")):
        raise V.InputFail(f"{rid}: bad offline build record {qbf}")
    if not cand.get("sha") or rec.get("candidate", {}).get("sha") != cand.get("sha") or not cand["sha"].startswith(acc["candidate_sha"][:12]):
        raise V.InputFail(f"{rid}: the offline program was not built from the candidate {acc['candidate_sha']}")
    if not rec.get("tar_sha256_built") or rec.get("tar_sha256_built") != cand.get("tar_sha256") or rec["candidate"].get("tar_sha256") != cand.get("tar_sha256"):
        raise V.InputFail(f"{rid}: the offline program was not built from the verified tarball of the candidate")
    if any(rec.get("tools_sha256", {}).get(f) != g["tools_sha256"][f] for f in TOOL_FILES):
        raise V.InputFail(f"{rid}: the offline build used scripts other than the pre-registered ones")
    if rec.get("qref_src_sha256") != spec.get("src_sha") or rec.get("qref_src_sha256") != g["tools_sha256"]["t207_d5_qref.F90"]:
        raise V.InputFail(f"{rid}: offline build record: program source {rec.get('qref_src_sha256')} is not the spec's src_sha")
    prog = rec.get("program", "")
    if not os.path.isfile(prog) or sha(prog) != rec["prog_sha256"]:
        raise V.InputFail(f"{rid}: offline program {prog} missing or not the one of its build record")
    if prog not in mach_cache:
        mach_cache[prog] = machine_record(prog)
    mach = mach_cache[prog]
    pr = json.loads(V.read(os.path.join(q, "qref_proc.json")))
    if ap.get("machine") != mach or pr.get("machine") != {k: mach[k] for k in PROC_MACHINE}:
        raise V.InputFail(f"{rid}: processed on {ap.get('machine')} / {pr.get('machine')}, this verdict runs on {mach}: processing and gate must "
                          f"run on the same machine (exact re-processing depends on its libopenblas)")
    if pr.get("python") != ap.get("python") or pr.get("prog") != rec["prog_sha256"]:
        raise V.InputFail(f"{rid}: qref_proc.json interpreter/program {pr.get('python')}/{pr.get('prog')} differ from acc_qproc.json / the build record")
    # bridge: the records the 207-2 scripts read are the harness's own
    for f, want in (("info", p["outputs"]["info"]), ("run.log", p["outputs"]["run.log"]), ("parameters", p["inputs"]["parameters_sha256"])):
        if sha(V.need(os.path.join(q, f))) != want:
            raise V.InputFail(f"{rid}: qproc/{f} differs from the run's harness provenance")
    bp = json.loads(V.read(os.path.join(q, "provenance.json")))
    tok = sorted(p["extra_env"])
    if bp.get("rc") != p["exit_code"] or sorted(bp.get("env", [])) != tok or bp.get("seeds_sha256") != p["inputs"]["seeds_sha256"] \
            or bp.get("parameters_sha256") != p["inputs"]["parameters_sha256"] or bp.get("run_log_sha256") != p["outputs"]["run.log"] \
            or bp.get("info_sha256") != p["outputs"]["info"] or bp.get("binary_sha256") != p["binary_sha256"]:
        raise V.InputFail(f"{rid}: qproc/provenance.json is not the harness provenance of the run")
    st = V.read(os.path.join(q, "stamp.txt")).splitlines()
    want_st = [f"binary {p['binary_sha256']}", "env " + " ".join(t for t in p["extra_env"]),
               f"seeds {p['inputs']['seeds_sha256'][:16]} parameters {p['inputs']['parameters_sha256'][:16]}"]
    if st != want_st:
        raise V.InputFail(f"{rid}: qproc/stamp.txt is not generated from the harness provenance")
    cfg = acc.get("configs", {}).get(decl["config"], {})
    if cfg.get("parameters_sha256") and cfg["parameters_sha256"] != p["inputs"]["parameters_sha256"]:
        raise V.InputFail(f"{rid}: parameters differ from the pre-registered parameters_sha256 of config {decl['config']}")
    return {"rid": rid, "role": role, "qdir": q, "stamp": stamp, "binary_sha256": p["binary_sha256"], "prog_sha": rec["prog_sha256"], "program": prog,
            "parameters_sha256": p["inputs"]["parameters_sha256"], "seeds": p["inputs"]["seeds_sha256"]}


def fill_spec(V, spec, infos):
    s = json.loads(json.dumps(spec))
    vals = {}
    for k in ("binary_sha256", "prog_sha", "parameters_sha256"):
        got = sorted({x[k] for x in infos})
        if len(got) != 1:
            raise V.InputFail(f"the runs of the gate have different {k}: {[x[:16] for x in got]}")
        vals[k] = got[0]
    roles = {}
    for x in infos:
        roles.setdefault(x["role"], []).append(x["seeds"])
    vals["seeds"] = {r: v for r, v in sorted(roles.items())}
    filled = {}
    for k in INSTANCE:
        if s.get(k) == HARNESS:
            s[k] = vals[k]
            filled[k] = vals[k]
        elif k == "seeds":
            if not isinstance(s[k], dict) or {r: sorted(v) for r, v in s[k].items()} != {r: sorted(v) for r, v in vals[k].items()}:
                raise V.InputFail(f"the pre-registered seeds {s[k]} differ from the seed sets of the runs {vals[k]}")
        elif s.get(k) != vals[k]:
            raise V.InputFail(f"the pre-registered {k} {s.get(k)} differs from the harness value {vals[k]}")
    return s, filled


def g_qref(V, g, root, acc):
    spec = g["spec"]
    if hashlib.sha256(canon(spec)).hexdigest() != g.get("spec_template_sha256"):
        raise V.InputFail("qref gate: the spec differs from spec_template_sha256 of the acceptance file")
    check_tools(V, g)
    fault_ids = list(g.get("fault_runs") or [])
    if fault_ids and not g.get("_control_of"):
        raise V.InputFail("qref gate: fault_runs only in a harness control of a qref gate")
    if HROLE in spec.get("env_roles", {}) or any(str(c.get("name", "")).startswith(HCTL) for c in spec.get("controls", [])):
        raise V.InputFail(f"qref gate: the spec uses the role {HROLE} or a control name {HCTL}* (reserved for the harness fault control)")
    roles = [("main", rid) for rid in g["runs"]] + [(r, rid) for r, ids in sorted(g["ctl_runs"].items()) for rid in ids] \
        + [(HROLE, rid) for rid in fault_ids]
    if len({rid for _, rid in roles}) != len(roles):
        raise V.InputFail("qref gate: a run listed twice")
    for rid in fault_ids:  # fault runs (fix round 4): always acceptance seed sets of the driver's record, whatever the spec's seeds
        if rid not in acc.get("runs", {}):
            raise V.InputFail(f"qref fault control: fault run {rid} not declared")
        check_acc_seeds(V, acc, root, rid, "fault run")
    if spec.get("seeds") == HARNESS:
        # "@harness" seeds pin only what the driver's seeds record holds; outside a DRAFT every run must use an acceptance set of that record
        if acc.get("_seeds_record") is None:
            raise V.InputFail("qref gate: spec.seeds is \"@harness\", but no seeds record of the driver was given (--seeds-record)")
        if "DRAFT" not in acc.get("_status", ""):
            for _r, rid in roles:
                if rid not in acc.get("runs", {}):
                    raise V.InputFail(f"qref gate: run {rid} not declared")
                check_acc_seeds(V, acc, root, rid, "spec.seeds \"@harness\" outside a DRAFT")
    mach_cache = {}
    infos = [check_run(V, g, acc, root, rid, role, mach_cache) for role, rid in roles]
    if g.get("_control_of") and not fault_ids:  # the swap control: the main runs replaced by qref_swap copies of the gate's main runs
        notswap = [x["rid"] for x in infos if x["role"] == "main" and json.loads(V.read(os.path.join(root, x["rid"], "provenance.json"))).get("mutated") != SWAP_KIND]
        if notswap:
            raise V.InputFail(f"qref control: main runs {notswap} are not {SWAP_KIND} copies (mutate.py)")
    if fault_ids:  # the fault control judges the gate's own (unmutated) runs plus the fault runs
        mut = [x["rid"] for x in infos if json.loads(V.read(os.path.join(root, x["rid"], "provenance.json"))).get("mutated")]
        if mut:
            raise V.InputFail(f"qref fault control: runs {mut} are mutated copies (a fault control judges the gate's real runs and real fault runs)")
    infos_spec = [x for x in infos if x["role"] != HROLE]
    filled, inst = fill_spec(V, spec, infos_spec)
    if fault_ids:
        fx = [x for x in infos if x["role"] == HROLE]
        for x in fx:
            for k, what in (("binary_sha256", "ALF binary"), ("prog_sha", "offline program"), ("parameters_sha256", "parameters")):
                if x[k] != filled[k]:
                    raise V.InputFail(f"qref fault control: fault run {x['rid']} on another {what} ({x[k][:16]}) than the gate's runs "
                                      f"({filled[k][:16]}): a fault run uses the binary and parameters of the main runs")
        envs = {tuple(sorted(acc["runs"][x["rid"]].get("env", []))) for x in fx}
        if len(envs) != 1:
            raise V.InputFail("qref fault control: the fault runs have different envs")
        faults = fault_extra(spec, list(next(iter(envs))))
        filled = derive_fault_spec(filled, faults, [x["seeds"] for x in fx])
        inst = dict(inst, fault_runs={x["rid"]: x["seeds"] for x in fx}, fault_env=faults)
    raw = canon(filled)
    ssha = hashlib.sha256(raw).hexdigest()
    out = acc.get("_out") or V.tmpdir()
    tag = re.sub(r"[^A-Za-z0-9_.-]", "_", g["id"])
    sp, rp = os.path.join(out, f"qref_{tag}.spec.json"), os.path.join(out, f"qref_{tag}.report.json")
    for f in (sp, rp):
        if os.path.lexists(f):
            raise V.InputFail(f"refusing to overwrite {f}")
    with open(sp, "wb") as f:
        f.write(raw)
    env = {k: os.environ[k] for k in ("PATH", "HOME") if k in os.environ}
    env["OMP_NUM_THREADS"] = "4"
    cmd = [sys.executable, "-I", os.path.join(TOOLS, "t207_d5_gate.py"), "--spec", sp, "--spec-sha", ssha, "--prog", infos[0]["program"], "--report", rp] \
        + [x["qdir"] for x in infos]
    tmo = acc.get("qref_gate_timeout_s", GATE_TIMEOUT_S)
    # own process group: on the hang guard the gate and the offline program it runs are stopped together
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env, cwd=out, start_new_session=True)
    try:
        stdout, _stderr = proc.communicate(timeout=tmo)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except OSError:
            pass
        proc.communicate()
        raise V.InputFail(f"qref gate: the 207-2 gate did not finish within {tmo} s (hang guard, decision 16; not a criterion)")
    pr = subprocess.CompletedProcess(cmd, proc.returncode, stdout, _stderr)
    lines = [l for l in pr.stdout.splitlines() if l.strip()]
    for x in infos:  # nothing changed while the gate ran
        check_stamp(V, acc, os.path.join(root, x["rid"]), x["stamp"])
    verdict = GATE_EXIT.get(pr.returncode, f"exit {pr.returncode}")
    try:
        rep = json.load(open(rp))
    except (OSError, ValueError) as e:
        raise V.InputFail(f"qref gate: no readable report ({type(e).__name__}: {e}); gate {verdict}: {' '.join(lines[-2:])[-300:]}")
    if rep.get("exit_code") != pr.returncode or rep.get("verdict") != verdict or not lines or not lines[-1].startswith("GATE " + verdict):
        raise V.InputFail(f"qref gate: report ({rep.get('verdict')}, {rep.get('exit_code')}) and exit status {pr.returncode} / last line disagree")
    if pr.returncode in (0, 1) and rep.get("spec_sha256") != ssha:
        raise V.InputFail("qref gate: the report's spec sha256 is not the one passed")
    res = {"gate_verdict": verdict, "spec_sha256": ssha, "spec_file": sp, "report": rp, "report_sha256": sha(rp), "filled": inst,
           "runs": {x["rid"]: x["role"] for x in infos}, "program": infos[0]["program"],
           "gates": [{k: x.get(k) for k in ("name", "measure", "statistic", "pool", "bound", "device_value", "device_pooled_value", "device_run_values",
                                            "passed")} for x in rep.get("gates", [])],
           "controls": [{"name": c.get("name"), "kind": c.get("kind"), "member": c.get("member"),
                         "checks": [{k: ch.get(k) for k in ("gate", "must_trip", "value", "pooled", "run_values", "ok")} for ch in c.get("checks", [])]}
                        for c in rep.get("controls", [])],
           "authenticity": rep.get("authenticity"), "reasons": rep.get("reasons"), "last_line": lines[-1]}
    if fault_ids:
        return fault_detection(V, g, res, pr.returncode, rp)
    if pr.returncode == 0:
        return res
    summary = "; ".join(rep.get("reasons", []))[:600]
    vals = " ".join(f"{x['name']}: device {x['device_value']:+.4f} bound {x['bound']:+.4f}" for x in res["gates"] if _num(x.get("device_value")))
    if pr.returncode == 1 and g.get("_control_of"):
        raise V.CriterionFail(control_detection(V, g, acc, res) + f" | gate FAIL: {summary} | report {rp}")
    if pr.returncode == 1:
        raise V.CriterionFail(f"gate FAIL: {summary} | {vals} | report {rp}")
    raise V.InputFail(f"gate {verdict}: {summary} | report {rp}")


def control_detection(V, g, acc, res):
    """the harness control (qref_swap copies) counts as a detection only through the device: some gate of the report with passed false and
    device_value > bound, and the device numbers of the copies are exactly the clean report's var8 numbers (the swap really put var8 in the
    device's place).  A FAIL through the gate's internal controls alone (in the copies var8 holds the real device data, which a working gate does
    not kill) is uninformative: INPUT_ERROR, never a detection."""
    failing = [x for x in res["gates"] if x.get("passed") is False and _num(x.get("device_value")) and _num(x.get("bound"))
               and x["device_value"] > x["bound"]]
    if not failing:
        raise V.InputFail(f"uninformative control: the gate FAILs on the {SWAP_KIND} copies without the device failing a bound "
                          f"(reasons: {'; '.join(res.get('reasons') or [])[:300]})")
    clean = (acc.get("_gate_results") or {}).get(g["_control_of"])
    if not isinstance(clean, dict) or not isinstance(clean.get("controls"), list):
        raise V.InputFail(f"uninformative control: no clean result of gate {g['_control_of']} to compare the copies' device with")
    names = [c["name"] for c in g["spec"]["controls"] if c.get("kind") == "variant" and c.get("member") == SWAP_MEMBER]
    cc = [c for c in clean["controls"] if c.get("name") in names and c.get("member") == SWAP_MEMBER]
    if len(cc) != 1:
        raise V.InputFail(f"uninformative control: the spec has no single variant control on member {SWAP_MEMBER} to compare with")
    chk = {ch["gate"]: ch for ch in cc[0]["checks"]}
    compared, hit = [], []
    for x in res["gates"]:
        ch = chk.get(x["name"])
        if ch is None:
            continue
        if x.get("device_pooled_value") != ch.get("pooled") or x.get("device_run_values") != ch.get("run_values"):
            raise V.InputFail(f"uninformative control: gate {x['name']}: the copies' device {x.get('device_pooled_value')} {x.get('device_run_values')} "
                              f"is not the clean report's {SWAP_MEMBER} {ch.get('pooled')} {ch.get('run_values')} (the swap did not put {SWAP_MEMBER} "
                              f"in the device's place)")
        compared.append(x["name"])
        if x in failing:
            hit.append(x)
    if not hit:
        raise V.InputFail(f"uninformative control: no failing gate ({[x['name'] for x in failing]}) is one the clean {SWAP_MEMBER} control is "
                          f"judged by ({compared})")
    return "control detection: " + "; ".join(f"gate {x['name']}: device {x['device_value']:+.4f} > bound {x['bound']:+.4f} (= the clean "
                                             f"report's {SWAP_MEMBER} value)" for x in hit)


def derive_fault_spec(filled, faults, seeds):
    """the spec of a fault control's gate call (fix round 4): the filled spec of the gate plus the fault runs as the run-control role HROLE
    (env = env_roles.main plus the fault variables, members = those of main, n_runs, seeds = the fault runs' acc seed sets) and, per gate of
    the spec, one control HCTL<gate> of kind run on that role that trips the gate: the 207-2 gate applies the gate's statistic, pool and bound
    to the fault runs' device output (member dev).  Nothing else of the spec changes (its own controls stay required)."""
    d = json.loads(json.dumps(filled))
    d["env_roles"][HROLE] = {"extra_env": {k: faults[k] for k in sorted(faults)}, "omit_env": []}
    d["members"][HROLE] = list(d["members"]["main"])
    d["n_runs"][HROLE] = len(seeds)
    d["seeds"][HROLE] = list(seeds)
    d["controls"] = list(d["controls"]) + [{"name": HCTL + x["name"], "kind": "run", "role": HROLE, "trips": x["name"]} for x in d["gates"]]
    return d


def fault_detection(V, g, res, code, rp):
    """outcome of a fault control (fix round 4).  Detection (CriterionFail, outcome FAIL) only through a device statistic: the report shows,
    for some gate of the spec, the fault runs' device value (control HCTL<gate>, the gate's statistic, pool and bound; each_run: every fault run)
    above the bound, while on the same call the device of the main runs passes every gate and every control of the spec is killed (the gate
    behaves as on the clean runs).  The fault runs' device within every bound: the fault is not killed, outcome PASS (never a detection).  A gate
    INPUT_ERROR, DEV-ONLY, TEST-ONLY or any other exit status, or a report without the expected entries: INPUT_ERROR."""
    tail = f" | report {rp}"
    if code not in (0, 1):
        raise V.InputFail(f"fault control: gate {res.get('gate_verdict')} ({'; '.join(res.get('reasons') or [])[:400]}): never a detection" + tail)
    names = [x["name"] for x in g["spec"]["gates"]]
    gates = {x.get("name"): x for x in res["gates"]}
    hc = {c["name"]: c for c in res["controls"] if str(c.get("name", "")).startswith(HCTL)}
    if set(gates) != set(names) or set(hc) != {HCTL + n for n in names}:
        raise V.InputFail(f"fault control: the report lacks gates {sorted(set(names) - set(gates))} or harness controls "
                          f"{sorted({HCTL + n for n in names} - set(hc))}" + tail)
    dev_bad = [n for n in names if gates[n].get("passed") is not True]
    own_bad = [c["name"] for c in res["controls"] if not str(c.get("name", "")).startswith(HCTL)
               and not (c.get("checks") and all(ch.get("ok") is True for ch in c["checks"]))]
    if dev_bad or own_bad:
        raise V.InputFail(f"uninformative control: on the fault control's gate call the device fails {dev_bad} or controls of the spec are not "
                          f"killed {own_bad} (reasons: {'; '.join(res.get('reasons') or [])[:300]})" + tail)
    hits, vals = [], []
    for n in names:
        chs = hc[HCTL + n]["checks"]
        if len(chs) != 1 or chs[0].get("gate") != n or chs[0].get("must_trip") is not True or not _num(chs[0].get("value")) \
                or not _num(gates[n].get("bound")) or not isinstance(chs[0].get("ok"), bool):
            raise V.InputFail(f"fault control: malformed harness check for gate {n}: {chs}" + tail)
        v, b = chs[0]["value"], gates[n]["bound"]
        if chs[0]["ok"] != (v > b):
            raise V.InputFail(f"fault control: gate {n}: report check ok={chs[0]['ok']} disagrees with value {v} vs bound {b}" + tail)
        x = gates[n]
        vals.append(f"gate {n}: fault runs' device {x['statistic']}({x['measure']}) {x['pool']} {v:+.4f} vs bound {b:+.4f}")
        if v > b:
            hits.append(vals[-1].replace(" vs bound", " > bound"))
    if hits:  # exit 0 (every harness check killed) or 1 (device and spec controls fine, so only harness checks of other gates not killed)
        raise V.CriterionFail("control detection: " + "; ".join(hits) + tail)
    if code != 1:
        raise V.InputFail("fault control: no harness check killed but gate PASS" + tail)
    res = dict(res, fault_detected=False, note="fault not killed: the fault runs' device stays within every bound (" + "; ".join(vals) + ")")
    return res


def g_h5_identical(V, g, root, acc):
    """data.h5 with QREF on and off (same build, config, seeds): every dataset byte-identical"""
    res = []
    for on, off in g["pairs"]:
        pa, pb = V.check_prov(os.path.join(root, on), acc, 0), V.check_prov(os.path.join(root, off), acc, 0)
        if not any(t.startswith("ALF_GPU_TAUDIAG_QREF=") for t in pa["extra_env"]) or any(t.startswith("ALF_GPU_") for t in pb["extra_env"]):
            raise V.InputFail(f"{on}/{off}: the 'on' run must have ALF_GPU_TAUDIAG_QREF and the 'off' run no ALF_GPU_* variable")
        if pa["inputs"] != pb["inputs"] or pa["build"].get("name") != pb["build"].get("name"):
            raise V.InputFail(f"{on}/{off}: build, parameters or seeds differ")
        da, db = V.h5_datasets(os.path.join(root, on, "data.h5")), V.h5_datasets(os.path.join(root, off, "data.h5"))
        if set(da) != set(db):
            raise V.InputFail(f"dataset sets differ: {sorted(set(da) ^ set(db))[:5]}")
        if len(da) < g.get("min_datasets", 1):
            raise V.InputFail(f"{len(da)} datasets, expected at least {g.get('min_datasets', 1)}")
        bad = [n for n in sorted(da) if da[n].shape != db[n].shape or da[n].dtype != db[n].dtype or da[n].tobytes() != db[n].tobytes()]
        res.append({"pair": [on, off], "datasets": len(da), "differing": len(bad)})
        if bad:
            raise V.CriterionFail(f"{on} vs {off}: {len(bad)} of {len(da)} datasets differ (first: {bad[0]})")
    return res


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "machine":
        print(json.dumps(machine_record(sys.argv[2]), sort_keys=True))
    elif len(sys.argv) == 3 and sys.argv[1] == "stamp":
        print(json.dumps(stamp_object(sys.argv[2]), sort_keys=True, separators=(",", ":")))
    else:
        sys.exit("usage: qref_gate.py machine PROGRAM | stamp RUNDIR")
