#!/usr/bin/env python3
"""Check against KNOWN_ISSUES G14: a `!$omp target update` of an array that is use-associated from gpu_state_mod, in a module that names
that array in no target compute region, did not reach the mapped copy with nvfortran 26.11 (stale host or device data, no error).
Such copies must go through the explicit-shape helpers gpu_h2d / gpu_d2h / gpu_d2h_r / gpu_h2d_r of gpu_state_mod.

Usage: check_target_update.py [files ...]   (default: Prog/*.F90 and testsuite/GPU.tests/*.F90 under the repository root)
Exit code 1 and one line per violation (file:line: array) if any is found; WHITELIST lists reviewed exceptions with the reason.

Rules (deliberately simple, so a false alarm is fixed by using a helper or by a reviewed whitelist entry):
- names use-associated from gpu_state_mod: the `only:` lists of `Use gpu_state_mod` statements of the file (with continuation lines);
- a target compute region: an `!$omp target` directive that is not `update`, `data`, `enter data` or `exit data`; for a combined
  construct the region is the loop nest that follows (up to the `enddo` at the indentation of its first `do`), otherwise up to
  `!$omp end target`;
- a violation: `!$omp target update to(...)` / `from(...)` naming such an array that occurs in no target region of the same file.
"""
import glob, os, re, sys

# (file basename, array): reviewed, with the reason (manager review of P2.18, 3 Dec 2026)
WHITELIST = {
}

USE_RE = re.compile(r"^\s*use\s+gpu_state_mod\s*,\s*only\s*:(.*)$", re.I)
TGT_RE = re.compile(r"^\s*!\$omp\s+target\b(.*)$", re.I)
UPD_RE = re.compile(r"^\s*!\$omp\s+target\s+update\s+(.*)$", re.I)
NAME_RE = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")


def strip_comment(line):
    if line.lstrip().startswith("!"):
        return ""
    return line.split("!")[0]


def use_names(lines):
    names = set()
    i = 0
    while i < len(lines):
        m = USE_RE.match(lines[i])
        if m:
            text = m.group(1)
            while text.rstrip().endswith("&") and i + 1 < len(lines):
                i += 1
                text = text.rstrip()[:-1] + " " + lines[i].strip().lstrip("&")
            names.update(n.lower() for n in NAME_RE.findall(text.split("!")[0]))
        i += 1
    return names


def region_names(lines):
    """lower-case names occurring in target compute regions"""
    names = set()
    i = 0
    n = len(lines)
    while i < n:
        m = TGT_RE.match(lines[i])
        if not m:
            i += 1
            continue
        rest = m.group(1).strip().lower()
        if rest.startswith("update") or rest.startswith("data") or rest.startswith("enter") or rest.startswith("exit"):
            i += 1
            continue
        body = []
        combined = any(k in rest for k in ("teams", "parallel", "simd", "loop"))
        j = i + 1
        if combined:
            # the loop nest that follows: up to the enddo at the indentation of the first do
            while j < n and not re.match(r"^\s*do\b", strip_comment(lines[j]), re.I):
                body.append(lines[j]); j += 1
            if j < n:
                ind = len(lines[j]) - len(lines[j].lstrip())
                while j < n:
                    body.append(lines[j])
                    s = strip_comment(lines[j])
                    if re.match(r"^\s*end\s*do\b", s, re.I) and len(lines[j]) - len(lines[j].lstrip()) == ind:
                        break
                    j += 1
        else:
            while j < n and not re.match(r"^\s*!\$omp\s+end\s+target\b", lines[j], re.I):
                body.append(lines[j]); j += 1
        for b in body:
            names.update(x.lower() for x in NAME_RE.findall(strip_comment(b)))
        i = j + 1
    return names


def update_arrays(text):
    out = []
    for clause in re.finditer(r"\b(to|from)\s*\(", text, re.I):
        k = clause.end(); depth = 1; start = k
        while k < len(text) and depth:
            depth += {"(": 1, ")": -1}.get(text[k], 0); k += 1
        inner = text[start:k - 1]
        # top-level comma-separated items; the array name is the first name of each item
        depth = 0; item = ""
        for ch in inner + ",":
            if ch == "," and depth == 0:
                m = NAME_RE.search(item)
                if m:
                    out.append(m.group(0).lower())
                item = ""
                continue
            depth += {"(": 1, ")": -1}.get(ch, 0)
            item += ch
    return out


def check(path):
    lines = open(path, errors="replace").read().split("\n")
    used = use_names(lines)
    if not used:
        return []
    inreg = region_names(lines)
    bad = []
    for no, line in enumerate(lines, 1):
        m = UPD_RE.match(line)
        if not m:
            continue
        text = m.group(1)
        k = no
        while text.rstrip().endswith("&") and k < len(lines):
            text = text.rstrip()[:-1] + " " + lines[k].strip().lstrip("!$omp").lstrip("&"); k += 1
        for a in update_arrays(text):
            if a in used and a not in inreg and (os.path.basename(path), a) not in WHITELIST:
                bad.append("%s:%d: %s" % (path, no, a))
    return bad


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    files = sys.argv[1:] or sorted(glob.glob(os.path.join(root, "Prog", "*.F90")) +
                                   glob.glob(os.path.join(root, "testsuite", "GPU.tests", "*.F90")))
    bad = []
    for f in files:
        bad += check(f)
    for b in bad:
        print("G14 pattern (use gpu_h2d / gpu_d2h): " + b)
    print("check_target_update: %d file(s), %d violation(s)" % (len(files), len(bad)))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
