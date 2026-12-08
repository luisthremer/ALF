#!/usr/bin/env python3
"""Self-test of pipeline.py (ticket luisthremer/ALF#88): submit, queue, run, result block, merge check, GPU lock.

GitHub is a stub `gh` (a JSON file per repository holds the pull requests: head commit, branch, body); the gate is a stub
that writes the files of `release_gate.py machine`, except in the last test, which runs the real machine gate on a
stand-in source tree (a git repository). No real pull request is touched. Exit status 1 on a failure."""
import json
import os
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.join(HERE, "pipeline.py")
FAILED = []


def check(name, ok, what=""):
    print("%-58s %s %s" % (name, "ok" if ok else "FAIL", what))
    if not ok:
        FAILED.append(name)


STUB_GH = r'''#!/usr/bin/env python3
# stub of `gh pr view N --json f1,f2` and `gh pr edit N --body-file F` on the JSON file $STUB_GH_STATE
import fcntl, json, os, sys
state = os.environ["STUB_GH_STATE"]
lk = open(state + ".lock", "a"); fcntl.flock(lk, fcntl.LOCK_EX)   # workers edit PRs at the same time
a = sys.argv[1:]
if "-R" in a:
    i = a.index("-R"); del a[i:i + 2]
assert a[0] == "pr", a
prs = json.load(open(state))
pr = prs[a[2]]
if a[1] == "view":
    print(json.dumps({k: pr[k] for k in a[a.index("--json") + 1].split(",")}))
elif a[1] == "edit":
    pr["body"] = open(a[a.index("--body-file") + 1]).read()
    json.dump(prs, open(state, "w"))
else:
    sys.exit("stub gh: " + " ".join(a))
'''

# stub of `release_gate.py machine`: logs start and end, sleeps $STUB_SLEEP, writes verdict.json and tests/*.json like
# the gate; $STUB_FAIL=1 gives a failing test
STUB_GATE = r'''#!/usr/bin/env python3
import json, os, sys, time
a = sys.argv[1:]
o = {a[i][2:]: a[i + 1] for i in range(1, len(a) - 1, 2)}
log = os.environ["STUB_LOG"]
open(log, "a").write("start %s %s %.3f\n" % (os.path.basename(os.path.dirname(o["results"])), o["gpu"], time.time()))
time.sleep(float(os.environ.get("STUB_SLEEP", "0")))
commit = open(os.path.join(o["src"], "GATE_COMMIT")).read().strip()
fail = os.environ.get("STUB_FAIL") == "1"
label = "-".join(x for x in (o["compiler"], o["mode"], "gpu" + o["gpu"])).lower()
os.makedirs(os.path.join(o["results"], "tests"), exist_ok=True)
same = dict(label=label, machine="stubhost", compiler=o["compiler"], mode=o["mode"], stab="", gpu=o["gpu"], commit=commit)
for t, st in (("free-fermions", "passed"), ("extra-test", "failed" if fail else "passed")):
    json.dump(dict(test=t, status=st, passed=st == "passed", seconds=1.5, seeds={"seeds": [1, 2]}, **same),
              open(os.path.join(o["results"], "tests", t + ".json"), "w"))
json.dump(dict(check="machine", passed=not fail, summary="build ok; ctest: %s" % ("1 failed, 1 passed" if fail else
          "2 passed"), tests=2, failed=["extra-test"] if fail else [], skipped=[], not_run=[], **same),
          open(os.path.join(o["results"], "verdict.json"), "w"))
open(log, "a").write("end %s %s %.3f\n" % (os.path.basename(os.path.dirname(o["results"])), o["gpu"], time.time()))
print("VERDICT %s: %s" % (label, "FAIL" if fail else "PASS"))
sys.exit(1 if fail else 0)
'''


def git(repo, *a):
    return subprocess.run(["git", "-C", repo, *a], capture_output=True, text=True, check=True).stdout.strip()


def setup(d):
    """a git repository with two commits, a stub gh with PRs 7 and 8 at the head commit, a stub gate; returns env"""
    repo = os.path.join(d, "repo")
    os.makedirs(repo)
    git(repo, "init", "-q")
    for i in (1, 2):
        open(os.path.join(repo, "f.txt"), "w").write("%d\n" % i)
        git(repo, "add", "f.txt")
        git(repo, "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-q", "-m", "c%d" % i)
    head, old = git(repo, "rev-parse", "HEAD"), git(repo, "rev-parse", "HEAD~1")
    for name, text in (("gh", STUB_GH), ("gate.py", STUB_GATE)):
        open(os.path.join(d, name), "w").write(text)
        os.chmod(os.path.join(d, name), 0o755)
    state = os.path.join(d, "prs.json")
    json.dump({n: {"headRefOid": head, "headRefName": "cm/fix/x", "body": "Text of PR %s.\n" % n} for n in ("7", "8")},
              open(state, "w"))
    env = dict(os.environ, STUB_GH_STATE=state, STUB_LOG=os.path.join(d, "gate.log"), ALF_PIPELINE_GH=os.path.join(d, "gh"),
               ALF_PIPELINE_DIR=os.path.join(d, "queue"))
    return repo, head, old, state, env


def pipe(env, d, *a):
    return subprocess.run([sys.executable, PIPE, *a], capture_output=True, text=True, env=env, cwd=d)


def body(state, n):
    return json.load(open(state))[str(n)]["body"]


def set_body(state, n, text):
    prs = json.load(open(state))
    prs[str(n)]["body"] = text
    json.dump(prs, open(state, "w"))


# submit -> queued -> run: the gate runs on the head commit, the result block goes into the PR text, the text stays
with tempfile.TemporaryDirectory() as d:
    repo, head, old, state, env = setup(d)
    p = pipe(env, d, "submit", "--pr", "7", "--repo-dir", repo, "--gpu", "host")
    check("submit: exit 0", p.returncode == 0, (p.stdout + p.stderr)[-300:])
    pend = os.listdir(os.path.join(d, "queue", "pending")) if os.path.isdir(os.path.join(d, "queue", "pending")) else []
    check("submit: one request in the queue", len(pend) == 1, str(pend))
    req = json.load(open(os.path.join(d, "queue", "pending", pend[0]))) if pend else {}
    check("submit: the request has the PR's head commit", req.get("commit") == head, str(req)[:200])
    p = pipe(env, d, "check", "--pr", "7")
    check("check: no result block -> refused", p.returncode != 0, p.stdout[-200:])
    p = pipe(env, d, "run", "--once", "--gate", os.path.join(d, "gate.py"))
    check("run: exit 0", p.returncode == 0, (p.stdout + p.stderr)[-300:])
    b = body(state, 7)
    check("run: PR text keeps its own text", b.startswith("Text of PR 7."), b[:100])
    check("run: PR text has a result block for the head commit", "commit=%s" % head in b and "VERDICT" in b, b[-300:])
    check("run: the gate saw the head commit", "commit %s" % head[:12] in b or head in b.split("<!-- /pipeline")[0],
          b[-300:])
    check("run: the request is done", os.listdir(os.path.join(d, "queue", "pending")) == [] and
          len(os.listdir(os.path.join(d, "queue", "done"))) == 1)
    p = pipe(env, d, "check", "--pr", "7")
    check("check: passing block for the head commit -> ok", p.returncode == 0, (p.stdout + p.stderr)[-300:])
    # a second run replaces the block of the same configuration, it does not add one
    pipe(env, d, "submit", "--pr", "7", "--repo-dir", repo, "--gpu", "host")
    pipe(env, d, "run", "--once", "--gate", os.path.join(d, "gate.py"))
    check("run again: one block per configuration", body(state, 7).count("<!-- pipeline-result ") == 1)
    # the block belongs to an older commit: refused
    set_body(state, 7, body(state, 7).replace(head, old))
    p = pipe(env, d, "check", "--pr", "7")
    check("check: block for another commit -> refused", p.returncode != 0, p.stdout[-200:])
    # a failing verdict for the head commit: refused
    pipe(env, d, "submit", "--pr", "8", "--repo-dir", repo, "--gpu", "host")
    pipe(dict(env, STUB_FAIL="1"), d, "run", "--once", "--gate", os.path.join(d, "gate.py"))
    check("run: failing gate -> block says FAIL and names the test", "FAIL" in body(state, 8) and "extra-test" in
          body(state, 8), body(state, 8)[-300:])
    p = pipe(env, d, "check", "--pr", "8")
    check("check: failing block for the head commit -> refused", p.returncode != 0, p.stdout[-200:])

# two requests for the same GPU, two workers: one after the other; another GPU is not held up by the lock
with tempfile.TemporaryDirectory() as d:
    repo, head, old, state, env = setup(d)
    env["STUB_SLEEP"] = "2"
    pipe(env, d, "submit", "--pr", "7", "--repo-dir", repo, "--gpu", "nvidia")
    pipe(env, d, "submit", "--pr", "8", "--repo-dir", repo, "--gpu", "nvidia")
    w = [subprocess.Popen([sys.executable, PIPE, "run", "--once", "--gate", os.path.join(d, "gate.py")], env=env, cwd=d,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) for _ in range(2)]
    out = [x.communicate()[0] for x in w]
    ev = sorted((float(t), k) for k, _, _, t in (l.split() for l in open(os.path.join(d, "gate.log"))))
    kinds = [k for _, k in ev]
    check("same GPU, two workers: both ran", kinds.count("start") == 2, " | ".join(out)[-300:])
    check("same GPU, two workers: one after the other", kinds == ["start", "end", "start", "end"], str(ev))
    check("same GPU: both PRs got a block", "<!-- pipeline-result " in body(state, 7) and "<!-- pipeline-result " in
          body(state, 8))

with tempfile.TemporaryDirectory() as d:
    repo, head, old, state, env = setup(d)
    env["STUB_SLEEP"] = "2"
    pipe(env, d, "submit", "--pr", "7", "--repo-dir", repo, "--gpu", "nvidia")
    pipe(env, d, "submit", "--pr", "8", "--repo-dir", repo, "--gpu", "host")
    w = [subprocess.Popen([sys.executable, PIPE, "run", "--once", "--gate", os.path.join(d, "gate.py")], env=env, cwd=d,
                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL) for _ in range(2)]
    [x.wait() for x in w]
    kinds = [k for _, k in sorted((float(t), k) for k, _, _, t in (l.split() for l in open(os.path.join(d, "gate.log"))))]
    check("different GPUs, two workers: they overlap", kinds == ["start", "start", "end", "end"], str(kinds))

# the real machine gate on a stand-in source tree (as release_gate_selftest.py), committed to a git repository
sys.path.insert(0, HERE)
import release_gate as g  # noqa: E402
from release_gate_selftest_tree import fake_tree  # noqa: E402

with tempfile.TemporaryDirectory() as d:
    _, _, _, state, env = setup(d)
    src = fake_tree(d)
    os.remove(os.path.join(src, "GATE_COMMIT"))
    open(os.path.join(src, "Prog", ".keep"), "w").close()   # git keeps no empty folder
    git(src, "init", "-q")
    git(src, "add", "-A")
    git(src, "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-q", "-m", "tree")
    sha = git(src, "rev-parse", "HEAD")
    set_body(state, 7, "real gate\n")
    prs = json.load(open(state))
    prs["7"]["headRefOid"] = sha
    json.dump(prs, open(state, "w"))
    pipe(env, d, "submit", "--pr", "7", "--repo-dir", src, "--gpu", "host", "--jobs", "2")
    p = pipe(env, d, "run", "--once")
    b = body(state, 7)
    check("real gate: block with PASS for the head commit", "commit=%s" % sha in b and "PASS" in b,
          (p.stdout + p.stderr)[-400:] + b[-300:])
    check("real gate: block counts every test", "%d passed" % (len(g.EXACT_TESTS) + 3) in b, b[-400:])
    check("real gate: merge check ok", pipe(env, d, "check", "--pr", "7").returncode == 0)

print("FAILED: %d" % len(FAILED))
sys.exit(1 if FAILED else 0)
