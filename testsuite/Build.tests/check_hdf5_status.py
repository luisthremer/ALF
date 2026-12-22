#!/usr/bin/env python3
"""Every HDF5 call of the checkpoint codec is followed by its status check (#372, #265).
The runtime tests fail the checks that exist, one at a time; a removed check only shortens that sweep.
In Libraries/io/io_adapter_restart_smod.F90 the statement after a 'Call h5...' must be 'Call Check(s,err)' or
'Call Push(s,...,err)', possibly after 'err = min(err,0)' or the Else branch of the same If. The close calls of
Release share one check after their Select. io_conf_read_h5 and io_conf_write_h5 must not call HDF5 themselves.
The submodule must not use a private entity of io_adapter_mod: GCC 12 and 14 do not export a private contained
procedure, so the program does not link.
Usage: check_hdf5_status.py [ALF root]; exit 1 on a problem."""
import os
import re
import sys

SMOD = "Libraries/io/io_adapter_restart_smod.F90"
PARENT = "Libraries/io/io_adapter_mod.F90"
CALL = re.compile(r"(?i)\bcall\s+h5(?!_status\b)\w+")


def statements(text):
    """(line number, statement) without comments, preprocessor lines and continuations."""
    out, held, start = [], "", 0
    for number, line in enumerate(text.splitlines(), 1):
        if line.lstrip().startswith("#"):
            continue
        line = re.sub(r"""("[^"]*"|'[^']*')|!.*""", lambda m: m.group(1) or "", line).strip()
        if not line:
            continue
        start = start or number
        line = line.lstrip("&").strip()
        if line.endswith("&"):
            held += line[:-1]
            continue
        out.append((start, " ".join((held + line).split())))
        held, start = "", 0
    return out


def checked(rest):
    """True if the statements after a call reach its status check."""
    i = 0
    while i < len(rest):
        s = rest[i][1].lower().replace(" ", "")
        if s == "else":
            while i < len(rest) and rest[i][1].lower().replace(" ", "") != "endif":
                i += 1
            i += 1
        elif s in ("endif", "err=min(err,0)"):
            i += 1
        else:
            return s == "callcheck(s,err)" or re.fullmatch(r"callpush\(s,.*,err\)", s) is not None
    return False


def body(lines, name):
    """Statements of one subroutine."""
    inside, out = False, []
    for number, s in lines:
        if re.match(r"(?i)(module )?subroutine %s\b" % name, s):
            inside = True
        elif inside and re.match(r"(?i)end ?subroutine", s):
            return out
        elif inside:
            out.append((number, s))
    return out


def problems(root):
    with open(os.path.join(root, SMOD)) as f:
        lines = statements(f.read())
    with open(os.path.join(root, PARENT)) as f:
        parent = statements(f.read())
    found = []
    release = body(lines, "Release")
    closes = {number for number, s in release if CALL.search(s)}
    text = [s.lower().replace(" ", "") for _, s in release]
    if "endselect" not in text or "callcheck(s,err)" not in text[text.index("endselect"):]:
        found.append("%s: Release does not check the close status" % SMOD)
    for i, (number, s) in enumerate(lines):
        if not CALL.search(s) or number in closes:
            continue
        if not re.search(r"\berr\b", s) or not checked(lines[i + 1:]):
            found.append("%s:%d: status not checked: %s" % (SMOD, number, s))
    for name, needed in (("Check", ("callh5_status(err)", "if(err<0)s%ok=.false.")), ("Push", ("callcheck(s,err)",))):
        have = [s.lower().replace(" ", "") for _, s in body(lines, name)]
        found += ["%s: %s lacks %s" % (SMOD, name, n) for n in needed if n not in have]
    for name in ("io_conf_read_h5", "io_conf_write_h5"):
        routine = body(parent, name)
        if not routine:
            found.append("%s: %s not found" % (PARENT, name))
        found += ["%s:%d: unchecked HDF5 call in %s" % (PARENT, n, name) for n, s in routine if CALL.search(s)]
    return found + private_uses(parent, lines)


def private_uses(parent, lines):
    """Private variables and contained procedures of the parent module that the submodule names."""
    public, own, contained = set(), set(), False
    for _, s in parent:
        low = s.lower()
        if low == "contains":
            contained = True
        if re.match(r"public\s*::", low):
            public.update(re.findall(r"\w+", low.split("::")[1]))
        # any prefix, such as "pure integer(kind=kind(0)) function"
        procedure = re.search(r"\b(?:subroutine|function)\s+(\w+)\s*(?:\(|bind\b|result\b|$)", low)
        if contained and procedure and not re.match(r"end\b|call\b", low):
            own.add(procedure.group(1))
        variable = re.match(r"(?:(?:integer|logical|real|complex|character|double)\b|(?:type|class)\s*\()[^:]*::(.*)", low)
        if not contained and variable and "parameter" not in low and "intent" not in low:
            own.update(re.findall(r"(?:^|,)\s*(\w+)", variable.group(1)))
    used = {w for _, s in lines for w in re.findall(r"\w+", re.sub(r"""("[^"]*"|'[^']*')""", "", s.lower()))}
    return ["%s: uses %s, private in %s" % (SMOD, name, PARENT) for name in sorted((own - public) & used)]


if __name__ == "__main__":
    out = problems(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
    for line in out:
        print(line)
    sys.exit(1 if out else 0)
