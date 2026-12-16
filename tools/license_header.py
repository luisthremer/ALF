#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""License headers of ALF source files (luisthremer/ALF#311, #312).

  license_header.py check [BASE]   every source file ADDED since the merge-base with BASE (default
                                   origin/Code-modularity-GPU-luis) under Prog/, Libraries/, Analysis/ must carry the
                                   ALF copyright and GPL notice in its first 40 lines; exit 1 otherwise (CI job
                                   license_headers). Existing files are not checked.
  license_header.py add FILE...    put the header for the current year at the top of each FILE (after a #! line);
                                   a file that already has one is left alone.

A new file gets the year it was written (`Copyright (C) <year> The ALF project`); existing headers keep their years.
Fortran files get the full notice of Prog/main.F90, other languages a one-line notice.
"""
import datetime
import os
import re
import subprocess
import sys

CHECKED_DIRS = ("Prog/", "Libraries/", "Analysis/")
# third-party code with its own license (LICENSES/BSD-3-Clause-Open-MPI.txt), never given an ALF header
EXEMPT = ("Libraries/linalg/qrref/",)
FORTRAN = (".F90", ".f90", ".F", ".f")
HASH = (".py", ".sh")
SLASH = (".c", ".cpp", ".cu", ".h", ".hpp")
SOURCE = FORTRAN + HASH + SLASH

FORTRAN_HEADER = """!  Copyright (C) {year} The ALF project
!
!     The ALF project is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
!
!     The ALF project is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with ALF.  If not, see http://www.gnu.org/licenses/.
!
!     Under Section 7 of GPL version 3 we require you to fulfill the following additional terms:
!
!     - It is our hope that this program makes a contribution to the scientific community. Being
!       part of that community we feel that it is reasonable to require you to give an attribution
!       back to the original authors if you have benefitted from this program.
!       Guidelines for a proper citation can be found on the project's homepage
!       http://alf.physik.uni-wuerzburg.de .
!
!     - We require the preservation of the above copyright notice and this license in all original files.
!
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain
!       the original source files please visit the homepage http://alf.physik.uni-wuerzburg.de .
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version.
"""
SHORT = "{c}  Copyright (C) {year} The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.\n"

HAS_COPYRIGHT = re.compile(r"Copyright\s*(\([cC]\))?\s*\d{4}.*The ALF project", re.I)
HAS_LICENSE = re.compile(r"GNU General Public License|GPL v3 or later")


def is_source(path):
    return path.endswith(SOURCE) or path.endswith(".hip.cpp")


def has_header(path):
    with open(path, errors="replace") as f:
        head = "".join(f.readline() for _ in range(40))
    return bool(HAS_COPYRIGHT.search(head) and HAS_LICENSE.search(head))


def header_for(path, year):
    if path.endswith(FORTRAN):
        return FORTRAN_HEADER.format(year=year) + "\n"
    return SHORT.format(c="#" if path.endswith(HASH) else "//", year=year)


def add(paths):
    year = datetime.date.today().year
    for p in paths:
        if has_header(p):
            print("%s: has a header, unchanged" % p)
            continue
        with open(p) as f:
            text = f.read()
        shebang = ""
        if text.startswith("#!"):
            shebang, _, text = text.partition("\n")
            shebang += "\n"
        with open(p, "w") as f:
            f.write(shebang + header_for(p, year) + text)
        print("%s: header added (%d)" % (p, year))


def check(base):
    try:
        mb = subprocess.run(["git", "merge-base", base, "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
    except subprocess.CalledProcessError:
        print("license_header: base %s not found (fetch it, or pass another base)" % base)
        return 1
    head = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
    if mb == head:
        # HEAD is on the base branch itself (a push to it): compare with the first parent, as tools/lint_new_code.sh does,
        # so that the files this commit or merge adds are checked and not an empty difference
        parent = subprocess.run(["git", "rev-parse", "--verify", "--quiet", "HEAD~1"], capture_output=True, text=True)
        if parent.returncode == 0:
            mb = parent.stdout.strip()
    added = subprocess.run(["git", "diff", "--diff-filter=A", "--name-only", mb, "HEAD"],
                           capture_output=True, text=True, check=True).stdout.split()
    bad = [p for p in added
           if p.startswith(CHECKED_DIRS) and not p.startswith(EXEMPT) and is_source(p) and not has_header(p)]
    for p in bad:
        print("%s: new source file without the ALF license header (fix: tools/license_header.py add %s)" % (p, p))
    print("license_header: %d new source files checked, %d without header" %
          (sum(1 for p in added if p.startswith(CHECKED_DIRS) and is_source(p)), len(bad)))
    return 1 if bad else 0


if __name__ == "__main__":
    os.chdir(subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip() or ".")
    if len(sys.argv) >= 2 and sys.argv[1] == "check":
        sys.exit(check(sys.argv[2] if len(sys.argv) > 2 else "origin/Code-modularity-GPU-luis"))
    if len(sys.argv) >= 3 and sys.argv[1] == "add":
        add(sys.argv[2:])
        sys.exit(0)
    print(__doc__)
    sys.exit(2)
