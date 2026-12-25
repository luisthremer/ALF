#!/usr/bin/env python3
"""Every host/device copy goes through the owner of the device memory (ticket luisthremer/ALF#21, KNOWN_ISSUES G14).

Libraries/accelerate/device_memory_mod.F90 declares, maps and copies the device arrays; a copy is a call of its
synchronisation points (Sync_to_device / Sync_to_host), which are counted. Rules:
  1. `!$omp target update` only in the owner (Prog/, Libraries/).
  2. `!$omp target enter data` / `exit data` not in Prog/ (the owner maps; a backend may map its private workspaces).
  3. no map clause of an array section on a target construct in Prog/ (an uncounted copy; scalars may be mapped).
  4. no data directive (update, enter, exit) in a file that use-associates the array from device_memory_mod
     (G14: the update of an array use-associated from another module did not reach the device with nvfortran 26.11).
Usage: check_device_memory.py [repo-root]. Prints the findings and exits 1 if there is one.
"""
import os
import re
import sys

OWNER = "Libraries/accelerate/device_memory_mod.F90"
FOLDERS = ("Prog", "Libraries", "testsuite")
DIRECTIVE = re.compile(r"^\s*!\$omp\s+(target\s+(update|enter\s+data|exit\s+data)\b.*)$", re.I)
TARGET = re.compile(r"^\s*!\$omp\s+target\b(.*)$", re.I)
SECTION_MAP = re.compile(r"\bmap\s*\(\s*(?:to|from|tofrom)\s*:[^)]*?\b\w+\s*\(", re.I)
USE_OWNER = re.compile(r"^\s*use\s+device_memory_mod\b\s*(?:,\s*only\s*:(.*))?$", re.I)
DECL = re.compile(r"^\s*(?:Complex|Real|Integer|Logical)\b[^:!]*::(.*)$", re.I)


def split_top(s):
    out, depth, cur = [], 0, ""
    for c in s:
        depth += (c == "(") - (c == ")")
        if c == "," and depth == 0:
            out.append(cur)
            cur = ""
        else:
            cur += c
    return out + [cur]


def owner_arrays(root):
    """lower-case names of the variables the owner declares in its specification part"""
    names = set()
    with open(os.path.join(root, OWNER), errors="replace") as f:
        text = f.read()
    for line in text.split("\n"):
        if re.match(r"^\s*contains\s*$", line, re.I):
            break
        m = DECL.match(line)
        if m and "parameter" not in line.lower():
            for item in split_top(m.group(1).split("!")[0]):
                n = re.match(r"\s*([A-Za-z_]\w*)", item)
                if n:
                    names.add(n.group(1).lower())
    return names


def fortran_files(root):
    for folder in FOLDERS:
        for d, _, files in os.walk(os.path.join(root, folder)):
            for n in sorted(files):
                if n.lower().endswith((".f90", ".f")):
                    yield os.path.relpath(os.path.join(d, n), root).replace(os.sep, "/")


def imported(lines, owner):
    """names a file use-associates from the owner (lower case; renames: the local name)"""
    names, i = set(), 0
    while i < len(lines):
        m = USE_OWNER.match(lines[i])
        if m:
            text = m.group(1)
            if text is None:
                return set(owner)
            while text.split("!")[0].rstrip().endswith("&"):
                i += 1
                text = text.split("!")[0].rstrip()[:-1] + " " + lines[i].strip().lstrip("&")
            for item in text.split("!")[0].split(","):
                local = item.split("=>")[0].strip().lower()
                remote = item.split("=>")[-1].strip().lower()
                if remote in owner:
                    names.add(local)
        i += 1
    return names


def directives(lines):
    """(number of the first line, text) of every line; an OpenMP directive continued with & is one text."""
    i = 0
    while i < len(lines):
        first, text = i, lines[i]
        if re.match(r"\s*!\$omp\b", text, re.I):
            while text.split("!")[1].rstrip().endswith("&") and i + 1 < len(lines) and \
                    re.match(r"\s*!\$omp\b", lines[i+1], re.I):
                i += 1
                more = re.sub(r"^\s*!\$omp\s*&?", "", lines[i], flags=re.I).split("!")[0]
                text = text.split("!")[0] + "!" + text.split("!")[1].rstrip()[:-1] + " " + more
        yield first + 1, text
        i += 1


def findings(root):
    owner = owner_arrays(root)
    out = []
    for rel in fortran_files(root):
        if rel == OWNER:
            continue
        with open(os.path.join(root, rel), errors="replace") as f:
            lines = f.read().split("\n")
        used = imported(lines, owner)
        prog, lib = rel.startswith("Prog/"), rel.startswith("Libraries/")
        for no, line in directives(lines):
            m = DIRECTIVE.match(line)
            if m:
                kind = re.sub(r"\s+", " ", m.group(2).lower())
                text = m.group(1).strip()
                if kind == "update" and (prog or lib):
                    out.append("%s:%d: target update outside %s (use Sync_to_device / Sync_to_host): %s" % (rel, no, OWNER, text))
                elif kind != "update" and prog:
                    out.append("%s:%d: target %s outside %s (map in the owner, Dev_map_*): %s" % (rel, no, kind, OWNER, text))
                else:
                    hit = sorted(n for n in re.findall(r"\b([A-Za-z_]\w*)\b", text.split("!")[0].lower()) if n in used)
                    if hit:
                        out.append("%s:%d: data directive names %s of device_memory_mod (G14): %s" % (rel, no, ", ".join(hit), text))
                continue
            t = TARGET.match(line)
            if prog and t and SECTION_MAP.search(t.group(1)):
                out.append("%s:%d: map of an array section on a target construct (an uncounted copy): %s" % (rel, no, line.strip()))
    return out


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
    found = findings(os.path.abspath(root))
    for line in found:
        print(line)
    sys.exit(1 if found else 0)


if __name__ == "__main__":
    main()
