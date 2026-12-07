#!/usr/bin/env python3
"""Case runner of the GPU path against the host variant (used by the CI job gpu_host_tempering with tempering_cases.py).  One case = one parameter file, run twice with the same seeds by the same binary:
  active    default environment (GPU path if gpu_supported accepts the run)
  disabled  ALF_GPU_DISABLE=1 (CPU path)
Verdict per case (printed as one TSV line, appended to <work>/results.tsv):
  works    info says "GPU path (gpu_state): ACTIVE", both runs exit 0, confout byte-identical, every other output file equal to
           max(1e-11, 100 x Precision Green mean of the 'disabled' run, 30 x null) (same rule as testsuite/GPU.tests/gpu_e2e.py, P2.4 step 3;
           null = scaled difference of 'disabled' and a third CPU-only run with Nwrap halved)
  refused  info says "INACTIVE, reason: ..." (reason quoted), both runs exit 0, every output file byte-identical to 'disabled'
  FAIL     anything else (exit code /= 0, active but outside the tolerance, inactive but files differ, unexpected state)
The column 'expect' is what GPU_FEATURES.md predicted; MISMATCH marks a prediction that the run did not confirm.
Usage: p25_run.py --exe ALF.out --start Scripts_and_Parameters_files/Start --work DIR [--mpi N] [--only label,label] cases.py
cases.py defines CASES = [(label, {namelist key: value}, expect, {env}, note)]; expect = "works" | "refused" | "refused:<text>" | "stops".
"""
import argparse, glob, importlib.util, os, re, shutil, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gpu_e2e as e2e   # compare(), green_precision(), numdiff()

def compare(a, b, strict, tol, confout_numeric=False):
    """like gpu_e2e.compare, but .h5 files are compared with h5diff -d tol (absolute; the values are of order 1) unless strict or confout.
    confout_numeric (case env P25_CONFOUT_NUMERIC=1, continuous fields of Langevin runs): confout under the tolerance rule too, since
    the field update uses the forces and round-off of the forces enters the fields"""
    import filecmp
    bad, diffs = [], {}
    for f in e2e.files(a):
        fa, fb = os.path.join(a, f), os.path.join(b, f)
        if not os.path.exists(fb):
            bad.append(f + " (missing)")
        elif f.endswith(".h5"):   # HDF5 files carry creation times: never byte-compared
            exact = strict or (f.startswith("confout") and not confout_numeric)
            if not shutil.which("h5diff"):
                print("note: no h5diff, %s not compared" % f)
            elif subprocess.call(["h5diff"] + ([] if exact else ["-d", repr(tol)]) + [fa, fb], stdout=subprocess.DEVNULL) != 0:
                bad.append(f + (" (h5diff exact)" if exact else " (h5diff -d %.1e)" % tol))
            else:
                diffs[f] = (0.0, 0.0)   # equal (exact or within h5diff -d tol), no number to report
        elif filecmp.cmp(fa, fb, shallow=False):
            diffs[f] = (0.0, 0.0)
        elif strict or (f.startswith("confout") and not confout_numeric):
            bad.append(f)
        else:
            dd = e2e.numdiff(fa, fb)
            if dd is None or dd[1] > tol:
                bad.append("%s (%s)" % (f, "layout differs" if dd is None else "max abs diff %.3g, scaled %.3g" % dd))
            diffs[f] = dd
    return bad, diffs

def edit_parameters(path, edits):
    t = open(path).read()
    for key, val in edits.items():
        if key.startswith("_"): continue   # harness keys (_temp_key), not parameters
        t, n = re.subn(r"(?mi)^(%s\s*=\s*)[^\s!]+" % re.escape(key), r"\g<1>%s" % val, t)   # every namelist that has the key
        if n == 0:   # new key of &VAR_QMC
            t, n = re.subn(r"(?m)^(Ltau\s*=)", "%s = %s\n\\g<1>" % (key, val), t, count=1)
        if n == 0:
            sys.exit("cannot set %s" % key)
    open(path, "w").write(t)

DEBUG_BUILD = False   # --debug-build: the binary reads the debug namelist (ticket #17); debug switches of the cases go there

def prepare(d, start, edits, groups=0):
    if os.path.exists(d):
        shutil.rmtree(d)
    os.makedirs(d)
    if DEBUG_BUILD:
        edits = dict(edits, Debug_file='"debug"')
    accel = {k: v for k, v in edits.items() if k in e2e.ACCEL_KEYS}     # keys of the acceleration file (ADR 0004)
    edits = {k: v for k, v in edits.items() if k not in e2e.ACCEL_KEYS}
    edits["Accel_file"] = '"accel"'                                      # written by run(): these keys + the case's switches
    open(os.path.join(d, "accel_base"), "w").write("".join("%s = %s\n" % kv for kv in accel.items()))
    for f in ("parameters", "seeds"):
        shutil.copy(os.path.join(start, f), os.path.join(d, f))
    edit_parameters(os.path.join(d, "parameters"), edits)
    for k in range(groups):
        os.makedirs(os.path.join(d, "Temp_%d" % k))
        shutil.copy(os.path.join(d, "parameters"), os.path.join(d, "Temp_%d" % k, "parameters"))
        tk = edits.get("_temp_key")   # replicas differ in this parameter: ham_K = 1 + 0.5 k (action only, Z2_Matter) instead of ham_U = 4 - 0.5 k
        edit_parameters(os.path.join(d, "Temp_%d" % k, "parameters"), {tk: "%.1fd0" % (1.0 + 0.5 * k)} if tk else {"ham_U": "%.1fd0" % (4.0 - 0.5 * k)})
        if groups:
            edit_parameters(os.path.join(d, "parameters"), {"mpi_per_parameter_set": "1"})
    if DEBUG_BUILD:
        for t in [d] + [os.path.join(d, "Temp_%d" % k) for k in range(groups)]:
            open(os.path.join(t, "debug"), "w").write("&DEBUG\n/\n")

def subdirs(d, groups):
    return [os.path.join(d, "Temp_%d" % k) for k in range(groups)] if groups else [d]

def run(exe, d, env_extra, mpi, timeout):
    env = dict(os.environ, OMP_NUM_THREADS="1")
    for k in [k for k in env if k.startswith("ALF_GPU_") or k.startswith("ALF_LA_TEST_")]:
        del env[k]
    text, accel, env_extra = e2e.debug_namelist(env_extra)   # debug switches -> debug namelist, speed switches -> acceleration file
    base = open(os.path.join(d, "accel_base")).read()
    for t in [d] + sorted(glob.glob(os.path.join(d, "Temp_*"))):         # next to every parameters file
        open(os.path.join(t, "accel"), "w").write("&ACCEL\n" + base + "".join(accel) + "/\n")
    if DEBUG_BUILD:
        for t in [d] + sorted(glob.glob(os.path.join(d, "Temp_*"))):
            open(os.path.join(t, "debug"), "w").write(text)
    elif text != "&DEBUG\n/\n":
        sys.exit("a debug switch needs a debug build (--debug-build)")
    env.update(env_extra)
    cmd = (os.environ.get("P25_MPIRUN", "mpirun --oversubscribe").split() + ["-np", str(mpi)] if mpi else []) + [exe]   # P25_MPIRUN: e.g. "mpiexec" (Intel MPI)
    t0 = time.time()
    with open(os.path.join(d, "stdout"), "w") as out:
        try:
            rc = subprocess.call(cmd, cwd=d, env=env, stdout=out, stderr=subprocess.STDOUT, timeout=timeout)
        except subprocess.TimeoutExpired:
            rc = -999
    return rc, time.time() - t0

def gpu_lines(d):
    try:
        t = open(os.path.join(d, "info"), errors="replace").read()
    except OSError:
        return []
    return [l.strip() for l in t.splitlines() if l.strip().startswith("GPU path") or l.strip().startswith("GPU observables") or l.strip().startswith("GPU tau pass")]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True); ap.add_argument("--start", required=True); ap.add_argument("--work", required=True)
    ap.add_argument("--mpi", type=int, default=0); ap.add_argument("--build", default="serial", help="label of the build in the first column"); ap.add_argument("--groups", type=int, default=0, help="PARALLEL_PARAMS/TEMPERING layout: Temp_0..Temp_<n-1> with ham_U = 4 - 0.5 k"); ap.add_argument("--restart", action="store_true", help="after the first run copy confout_* to confin_* and run again"); ap.add_argument("--cpu", action="store_true", help="CPU column: GPU=none binary, one run per case (no GPU path to compare); works = exit 0, stops = exit != 0"); ap.add_argument("--only", default=""); ap.add_argument("--timeout", type=int, default=900); ap.add_argument("--debug-build", action="store_true", help="debug build (configure.sh DEBUG): debug switches go to the debug namelist")
    ap.add_argument("cases")
    a = ap.parse_args()
    global DEBUG_BUILD
    DEBUG_BUILD = a.debug_build
    e2e.DEBUG_BUILD = a.debug_build
    spec = importlib.util.spec_from_file_location("cases", a.cases); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    only = [x for x in a.only.split(",") if x]
    os.makedirs(a.work, exist_ok=True)
    res = open(os.path.join(a.work, "results.tsv"), "a")
    for label, edits, expect, env, note in m.CASES:
        if only and label not in only:
            continue
        da, dd = os.path.join(a.work, label, "active"), os.path.join(a.work, label, "disabled")
        dn = os.path.join(a.work, label, "null")
        prepare(da, a.start, edits, a.groups); prepare(dd, a.start, edits, a.groups); prepare(dn, a.start, e2e.null_edits(edits), a.groups)
        if a.cpu:
            rca, ta = run(a.exe, da, env, a.mpi, a.timeout)
            verdict = "works" if rca == 0 else "stops"
            exp = "stops" if expect == "stops" else "works"
            line = "\t".join([a.build, label, exp, verdict, "CPU", "OK" if verdict == exp else "MISMATCH", "", "exit code %d" % rca, "%.1fs" % ta, note])
            print(line, flush=True); res.write(line + "\n"); res.flush()
            continue
        rca, ta = run(a.exe, da, env, a.mpi, a.timeout)
        rcd, td = run(a.exe, dd, dict(env, ALF_GPU_DISABLE="1"), a.mpi, a.timeout)
        rcn, _ = run(a.exe, dn, dict(env, ALF_GPU_DISABLE="1"), a.mpi, a.timeout) if rcd == 0 else (1, 0)    # null pair: CPU, Nwrap halved
        if a.restart and rca == 0 and rcd == 0:
            for d in (da, dd):
                for f in os.listdir(d):
                    if f.startswith("confout_"):
                        shutil.copy(os.path.join(d, f), os.path.join(d, "confin_" + f[8:]))
            rca, ta2 = run(a.exe, da, env, a.mpi, a.timeout)
            rcd, td2 = run(a.exe, dd, dict(env, ALF_GPU_DISABLE="1"), a.mpi, a.timeout)
        lines = gpu_lines(subdirs(da, a.groups)[0])
        state = "ACTIVE" if any("gpu_state): ACTIVE" in l or "ACTIVE (mirror" in l for l in lines) else ("INACTIVE" if any("INACTIVE" in l for l in lines) else "NOINFO")
        reason = next((l.split("reason:", 1)[1].strip() for l in lines if "INACTIVE, reason:" in l), "")
        detail = ""
        if rca != 0 or rcd != 0:
            verdict = "stops" if (rcd != 0 and rca != 0) else "FAIL"
            detail = "exit codes active %d, disabled %d" % (rca, rcd)
            tail = open(os.path.join(da, "stdout"), errors="replace").read().strip().splitlines()[-3:]
            detail += "; " + " | ".join(x.strip() for x in tail)[:300]
        else:
            bad, diffs, tol = [], {}, 1e-11
            for sa, sd, sn in zip(subdirs(da, a.groups), subdirs(dd, a.groups), subdirs(dn, a.groups)):
                gp = e2e.green_precision(sd)
                nl = e2e.null_level(sd, sn) if rcn == 0 else None
                tol = max(tol, e2e.tolerance_rule(gp[0] if gp else None, nl))
                b, df = compare(sa, sd, state != "ACTIVE", tol, env.get("P25_CONFOUT_NUMERIC") == "1")
                bad += b; diffs.update({os.path.basename(sa) + "/" + k: v for k, v in df.items()})
            mx = max([v[1] for v in diffs.values() if v] + [0.0])
            if state == "ACTIVE":
                verdict = "works" if not bad else "FAIL"
            elif state == "INACTIVE":
                verdict = "refused" if not bad else "FAIL"
            else:
                verdict = "FAIL"
            detail = "max scaled diff %.2e (tol %.1e), %d files%s" % (mx, tol, len(diffs), ("; BAD: " + ", ".join(bad)) if bad else "") + ("; .h5 via h5diff (exact for confout/refused, -d tol otherwise)" if any(k.endswith(".h5") for k in diffs) else "")
        ok = (verdict == expect) or (expect.startswith("refused:") and verdict == "refused" and expect[8:] in reason)
        line = "\t".join([a.build, label, expect, verdict, state, "OK" if ok else "MISMATCH", reason, detail, "%.1fs/%.1fs" % (ta, td), note])
        print(line, flush=True); res.write(line + "\n"); res.flush()

if __name__ == "__main__":
    main()
