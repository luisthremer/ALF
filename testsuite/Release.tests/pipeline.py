#!/usr/bin/env python3
"""Pipeline manager v0 (spec luisthremer/ALF#82, ticket #88): submit a pull request, queue it, run the machine gate on
its head commit, write the result block into the PR text, refuse a merge without a passing block for the head commit.

  submit --pr N [--compiler GNU --mode noMPI --gpu host --stab S --gate-args "--debug" --jobs 4 --setup CMD --lock FILE --repo-dir DIR]
  run [--once] [--gate release_gate.py] [--keep]     worker: takes the oldest request, runs it, writes the block
  check --pr N                                       exit 0 only with a passing result block for the PR's head commit

The queue is a folder ($ALF_PIPELINE_DIR, default ~/.alf-pipeline): pending/, running/, done/, failed/ (one JSON
file per request; failed/: the run itself broke, e.g. gh or git), runs/<id>/ (results, gate log), locks/. A worker
claims a request by renaming it; it runs the gate under the lock of the request's GPU (locks/<gpu>.lock, or --lock
FILE), so two requests for one GPU run one after the other, whatever the number of workers.
`gh` is $ALF_PIPELINE_GH (default gh), the repository --repo (default luisthremer/ALF).

Failure rule (ticket #89): a run whose only failures are statistical tests (STATISTICAL) is rerun with fresh seeds
($ALF_TEST_SEED for the testsuite), up to ATTEMPTS runs; every attempt keeps its result files (runs/<id>/attempt-<k>/)
and is listed in the result block. A pass after a failure gives a PASS block that still lists the failed attempts.
After ATTEMPTS failed runs an issue with the evidence is opened and the block says FAIL. Any other failure is not
rerun.
See README.md, section "Pipeline manager"."""
import argparse
import fcntl
import glob
import json
import os
import re
import secrets
import shlex
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import release_gate as g  # noqa: E402

QUEUE = os.path.expanduser(os.environ.get("ALF_PIPELINE_DIR", "~/.alf-pipeline"))
GH = os.environ.get("ALF_PIPELINE_GH", "gh")
DEVICE_GPUS = ("nvidia", "amd", "intel")
# ctest tests that pass or fail by a statistical threshold on Monte Carlo data (a chance failure is possible); they take
# fresh seeds from $ALF_TEST_SEED (Exact.tests/exact_lib.py). Every other test is deterministic: its failure is never rerun.
# pipeline_selftest.py checks that this is exactly the set of Exact.tests ctests whose script takes $ALF_TEST_SEED (#112).
STATISTICAL = ("exact-enum-vs-qmc", "exact-enum-control-U",
               "exact-hmc-vs-exact", "exact-hmc-control-U",                                  # #106
               "exact-mala-sequential", "exact-mala-global-tau", "exact-mala-global", "exact-mala-control-bias")  # #102
ATTEMPTS = 4
BLOCK = re.compile(r"<!-- pipeline-result label=(\S+) commit=(\w+) verdict=(\w+) -->.*?<!-- /pipeline-result -->\n?",
                   re.S)


def gh(*a):
    return subprocess.run([GH, *a], capture_output=True, text=True, check=True).stdout


def pr_view(pr, repo):
    return json.loads(gh("pr", "view", str(pr), "-R", repo, "--json", "headRefOid,headRefName,body"))


def q(sub, name=""):
    """QUEUE/sub/name, with the folder QUEUE/sub made"""
    os.makedirs(os.path.join(QUEUE, sub), exist_ok=True)
    return os.path.join(QUEUE, sub, name)


def submit(a):
    v = pr_view(a.pr, a.repo)
    rid = "%d-pr%s" % (time.time_ns(), a.pr)
    req = dict(id=rid, pr=a.pr, repo=a.repo, repo_dir=os.path.abspath(a.repo_dir), branch=v["headRefName"],
               commit=v["headRefOid"], compiler=a.compiler, mode=a.mode, stab=a.stab, gpu=a.gpu, jobs=a.jobs,
               setup=a.setup, lock=a.lock, gate_args=a.gate_args, submitted=time.strftime("%Y-%m-%d %H:%M"))
    tmp = q("pending", "." + rid)
    json.dump(req, open(tmp, "w"), indent=1)
    os.rename(tmp, q("pending", rid + ".json"))
    print("queued %s: PR #%s %s at %s, %s %s gpu=%s" % (rid, a.pr, req["branch"], req["commit"][:12], a.compiler, a.mode,
                                                       a.gpu))


def claim():
    """oldest pending request, moved to running/ (the rename is atomic: one worker wins); None if the queue is empty"""
    for f in sorted(glob.glob(q("pending", "*.json"))):
        dst = q("running", os.path.basename(f))
        try:
            os.rename(f, dst)
        except FileNotFoundError:
            continue
        return dst
    return None


class FileLock:
    def __init__(self, path):
        self.path = path

    def __enter__(self):
        self.f = open(self.path, "a")
        fcntl.flock(self.f, fcntl.LOCK_EX)

    def __exit__(self, *exc):
        fcntl.flock(self.f, fcntl.LOCK_UN)
        self.f.close()


def export(req, src):
    """the tree of the request's commit in src, with GATE_COMMIT (as `release_gate.py pack`)"""
    rd, sha = req["repo_dir"], req["commit"]
    if subprocess.run(["git", "-C", rd, "cat-file", "-e", sha + "^{commit}"], capture_output=True).returncode:
        subprocess.run(["git", "-C", rd, "fetch", "-q", "origin", "pull/%s/head" % req["pr"]], check=True)
    os.makedirs(src)
    arch = subprocess.Popen(["git", "-C", rd, "archive", sha], stdout=subprocess.PIPE)
    subprocess.run(["tar", "-x", "-C", src], stdin=arch.stdout, check=True)
    if arch.wait():
        raise RuntimeError("git archive %s failed" % sha)
    open(os.path.join(src, "GATE_COMMIT"), "w").write(sha + "\n")


def verdict(res):
    vf = os.path.join(res, "verdict.json")
    return json.load(open(vf)) if os.path.exists(vf) else None


def passed(req, v, rc):
    return bool(v and v["passed"] and rc == 0 and v["commit"] == req["commit"])


def statistical_only(req, v):
    """the run failed, and only in statistical tests (build ok, nothing skipped or not run)"""
    return bool(v and v["commit"] == req["commit"] and v["tests"] and v["failed"] and set(v["failed"]) <= set(STATISTICAL)
                and not v["skipped"] and not v["not_run"])


def seed_text(seed):
    return "ALF_TEST_SEED=%d (fresh)" % seed if seed else "Start seeds (Scripts_and_Parameters_files/Start/seeds)"


def test_seeds(res, names):
    """{test: seeds field of its result file} of the named tests"""
    out = {}
    for n in names:
        f = os.path.join(res, "tests", re.sub(r"[^\w.+-]", "_", n) + ".json")
        out[n] = json.load(open(f))["seeds"] if os.path.exists(f) else None
    return out


def ctest_output(log, name):
    """the --output-on-failure text of one test in a ctest log (from its result line to the next test line)"""
    out, keep = [], False
    for line in log.splitlines():
        if re.match(r"\s*\d+/\d+ Test\s+#\d+: ", line):
            keep = re.match(r"\s*\d+/\d+ Test\s+#\d+: %s \." % re.escape(name), line) is not None
        if keep:
            out.append(line)
    return "\n".join(out)[-3000:]


def attempt_lines(attempts):
    """one line per attempt: seeds, verdict, failed tests with their seeds, result folder"""
    out = []
    for k, at in enumerate(attempts, 1):
        v = at["verdict"]
        out.append("- attempt %d: %s: %s - %s; failed: %s; result files `%s`" % (
            k, seed_text(at["seed"]), "PASS" if at["passed"] else "FAIL", v["summary"] if v else "no verdict file",
            ", ".join("%s seeds `%s`" % (n, json.dumps(sd)) for n, sd in at["seeds"].items()) or "none", at["dir"]))
    return out


def block(req, res, rc, log, attempts=(), issue=""):
    """the result block: verdict line, counts, run fields, failed tests, a table of all per-test files; with more than
    one attempt (failure rule) every attempt, and the issue opened after the last one"""
    v = verdict(res)
    label = v["label"] if v else "-".join(x for x in (req["compiler"], req["mode"], req["stab"], "gpu" + req["gpu"])
                                          if x).lower()
    ok = passed(req, v, rc) and not issue
    out = ["<!-- pipeline-result label=%s commit=%s verdict=%s -->" % (label, req["commit"], "PASS" if ok else "FAIL"),
           "**Machine gate `%s`** (pipeline request `%s`)" % (label, req["id"]), "",
           "VERDICT %s: %s (%s, commit %s) - %s" % (label, "PASS" if ok else "FAIL", v["machine"] if v else "?",
                                                   req["commit"], v["summary"] if v else "no verdict file, exit %d" % rc)]
    if issue:
        out += ["", "**Statistical test failed in %d runs with different seeds: %s. Not merged.**" % (len(attempts), issue)]
    if len(attempts) > 1:
        out += ["", "Attempts (failure rule, ticket #89: a statistical failure is rerun with fresh seeds):"]
        out += attempt_lines(attempts)
    if v:
        out.append("compiler %s, mode %s%s, GPU %s, %s" % (v["compiler"], v["mode"], ", stab " + v["stab"] if v["stab"]
                                                          else "", v["gpu"], v.get("date", "")))
        for k in ("failed", "skipped", "not_run"):
            if v[k]:
                out.append("%s: %s" % (k.replace("_", " "), ", ".join(v[k])))
        rows = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(res, "tests", "*.json")))]
        out += ["", "<details><summary>%d per-test result files</summary>" % len(rows), "",
                "| test | status | seconds | seeds |", "|---|---|---|---|"]
        out += ["| %s | %s | %s | `%s` |" % (r["test"], r["status"], r["seconds"], json.dumps(r["seeds"])) for r in rows]
        out += ["", "</details>"]
    else:
        out += ["```", log[-1500:], "```"]
    return label, "\n".join(out + ["<!-- /pipeline-result -->", ""])


def put_block(req, label, text):
    """replace the block of this configuration in the PR text, or append it"""
    body = pr_view(req["pr"], req["repo"])["body"]
    old = [m for m in BLOCK.finditer(body) if m.group(1) == label]
    if old:
        body = body[:old[0].start()] + text + body[old[0].end():]
    else:
        body = body.rstrip("\n") + "\n\n" + text
    with tempfile.NamedTemporaryFile("w", suffix=".md", delete=False) as f:
        f.write(body)
    try:
        gh("pr", "edit", str(req["pr"]), "-R", req["repo"], "--body-file", f.name)
    finally:
        os.remove(f.name)


def gate_run(req, a, src, d, seed):
    """one machine gate run on src into d/work, d/results with $ALF_TEST_SEED = seed (0: the tests' own seeds);
    returns results folder, exit code, gate log, ctest log (both kept in d)"""
    work, res = os.path.join(d, "work"), os.path.join(d, "results")
    cmd = [sys.executable, a.gate, "machine", "--src", src, "--work", work, "--results", res, "--compiler",
           req["compiler"], "--mode", req["mode"], "--gpu", req["gpu"], "--jobs", str(req["jobs"])]
    cmd += ["--stab", req["stab"]] if req["stab"] else []
    cmd += ["--setup", req["setup"]] if req["setup"] else []
    cmd += shlex.split(req.get("gate_args", ""))   # further machine options, e.g. --debug, --ed, --lowrank-full (#97)
    env = {k: v for k, v in os.environ.items() if k != "ALF_TEST_SEED"}
    if seed:
        env["ALF_TEST_SEED"] = str(seed)
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    log = p.stdout + p.stderr
    open(os.path.join(d, "gate.log"), "w").write(log)
    ctl = sorted(glob.glob(os.path.join(work, "build-*", "gate_ctest.log")))
    ctest_log = open(ctl[0], errors="replace").read() if ctl else ""
    open(os.path.join(d, "gate_ctest.log"), "w").write(ctest_log)
    if not a.keep:
        shutil.rmtree(work, ignore_errors=True)
    return res, p.returncode, log, ctest_log


def open_issue(req, label, attempts):
    """GitHub issue with the evidence of a statistical failure in every attempt; returns its URL"""
    names = sorted({n for at in attempts for n in at["verdict"]["failed"]})
    title = "Statistical test %s failed %d runs: PR #%s (%s, commit %s)" % (
        ", ".join(names), len(attempts), req["pr"], label, req["commit"][:12])
    text = ["Opened by the pipeline manager (`testsuite/Release.tests/pipeline.py`, failure rule of ticket #89).", "",
            "PR #%s, branch `%s`, commit %s, configuration `%s` (compiler %s, mode %s%s, GPU %s), request `%s`." % (
                req["pr"], req["branch"], req["commit"], label, req["compiler"], req["mode"],
                ", stab " + req["stab"] if req["stab"] else "", req["gpu"], req["id"]), "",
            "## What was seen", "",
            "The statistical test(s) %s failed in all %d runs: the first run with the Start seeds, the others with "
            "fresh seeds. A chance failure of a 3-4 sigma test is rare, so %d in a row point to a real deviation. "
            "The PR is not merged until this is understood." % (", ".join(names), len(attempts), len(attempts)), "",
            "## Attempts (seeds, result)", ""] + attempt_lines(attempts)
    text += ["", "## Evidence (ctest output of the failed tests)", ""]
    for k, at in enumerate(attempts, 1):
        for n in at["verdict"]["failed"]:
            text += ["<details><summary>attempt %d: %s</summary>" % (k, n), "", "```",
                     ctest_output(at["ctest_log"], n) or "(no ctest output found)", "```", "", "</details>", ""]
    text += ["The result files and logs of every attempt stay on `%s` in the folders named above." %
             attempts[-1]["verdict"]["machine"]]
    with tempfile.NamedTemporaryFile("w", suffix=".md", delete=False) as f:
        f.write("\n".join(text) + "\n")
    try:
        return gh("issue", "create", "-R", req["repo"], "--title", title, "--body-file", f.name).strip().split()[-1]
    finally:
        os.remove(f.name)


def run_one(path, a):
    req = json.load(open(path))
    d = q("runs", req["id"])
    src = os.path.join(d, "src")
    lock = req["lock"] or q("locks", "%s.lock" % req["gpu"])
    attempts, issue = [], ""
    for k in range(1, ATTEMPTS + 1):
        seed = 0 if k == 1 else secrets.randbelow(2 ** 30 - 1) + 1     # first run: the tests' own seeds
        ad = os.path.join(d, "attempt-%d" % k)
        os.makedirs(ad, exist_ok=True)
        print("run %s: PR #%s at %s, attempt %d (%s), waiting for lock %s" % (
            req["id"], req["pr"], req["commit"][:12], k, seed_text(seed), lock), flush=True)
        with (g.GpuLock(lock) if req["gpu"] in DEVICE_GPUS else FileLock(lock)):
            if not os.path.isdir(src):
                export(req, src)
            res, rc, log, ctest_log = gate_run(req, a, src, ad, seed)
        v = verdict(res)
        ok = passed(req, v, rc)
        attempts.append(dict(seed=seed, dir=ad, verdict=v, passed=ok, ctest_log=ctest_log,
                             seeds=test_seeds(res, v["failed"] if v else [])))
        if ok or not statistical_only(req, v):
            break
        print("run %s: attempt %d failed in statistical tests only: %s" % (req["id"], k, ", ".join(v["failed"])),
              flush=True)
    else:
        issue = open_issue(req, v["label"], attempts)
        print("run %s: %d failed runs, issue %s" % (req["id"], ATTEMPTS, issue), flush=True)
    if not a.keep:
        shutil.rmtree(src, ignore_errors=True)
    label, text = block(req, res, rc, log, attempts, issue)
    put_block(req, label, text)
    os.rename(path, q("done", os.path.basename(path)))
    print(text.splitlines()[3], flush=True)


def run(a):
    while True:
        path = claim()
        if path:
            try:
                run_one(path, a)
            except Exception as e:   # the worker goes on; the request is kept in failed/ with the error
                print("run %s: ERROR %r" % (os.path.basename(path), e), file=sys.stderr, flush=True)
                os.rename(path, q("failed", os.path.basename(path)))
        if a.once:
            return
        if not path:
            time.sleep(30)


def check(a):
    v = pr_view(a.pr, a.repo)
    head = v["headRefOid"]
    blocks = [m.groups() for m in BLOCK.finditer(v["body"] or "")]
    mine = [b for b in blocks if b[1] == head]
    if not mine:
        print("REFUSED: PR #%s has no result block for its head commit %s (blocks for: %s)" % (
            a.pr, head, ", ".join("%s@%s" % (b[0], b[1][:12]) for b in blocks) or "none"))
        sys.exit(1)
    bad = [b[0] for b in mine if b[2] != "PASS"]
    if bad:
        print("REFUSED: PR #%s, head %s: failing result block(s): %s" % (a.pr, head, ", ".join(bad)))
        sys.exit(1)
    print("OK: PR #%s, head %s: %s passed" % (a.pr, head, ", ".join(b[0] for b in mine)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("submit")
    p.add_argument("--pr", required=True)
    p.add_argument("--repo", default="luisthremer/ALF")
    p.add_argument("--repo-dir", default=".", help="local clone that has (or can fetch) the PR's commit")
    p.add_argument("--compiler", default="GNU")
    p.add_argument("--mode", default="noMPI")
    p.add_argument("--stab", default="")
    p.add_argument("--gate-args", default="", help="further options of release_gate.py machine, e.g. \"--debug\" (#97)")
    p.add_argument("--gpu", default="host")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--setup", default="")
    p.add_argument("--lock", default="", help="lock file instead of QUEUE/locks/<gpu>.lock (e.g. the shared GPU lock)")
    p = sub.add_parser("run")
    p.add_argument("--once", action="store_true", help="take at most one request, then stop")
    p.add_argument("--gate", default=os.path.join(HERE, "release_gate.py"))
    p.add_argument("--keep", action="store_true", help="keep the source and build folders of the run")
    p = sub.add_parser("check")
    p.add_argument("--pr", required=True)
    p.add_argument("--repo", default="luisthremer/ALF")
    a = ap.parse_args()
    {"submit": submit, "run": run, "check": check}[a.cmd](a)


if __name__ == "__main__":
    main()
