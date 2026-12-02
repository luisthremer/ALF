#!/usr/bin/env python3
"""mkp217.py TEMPLATE L1 L2 NSWEEP NBIN 'Key=Value;Key=Value' > parameters
Medium-size parameter file for the p217 A30 harness. Base = Start/parameters with L1, L2, Beta=4.d0, Dtau=0.1d0,
Nwrap=10, NSweep, NBin; then the case edits (namelist key = Fortran value) are applied to every namelist that has the key
(same rule as p25_runs/p25_run.py). A key that is not in the template is inserted before Ltau."""
import re, sys
tmpl, L1, L2, NS, NB, edits = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6]
base = {"L1": L1, "L2": L2, "Beta": "4.d0", "Dtau": "0.1d0", "Nwrap": "10", "NSweep": NS, "NBin": NB}
ed = dict(base)
for item in [x for x in edits.split(";") if x.strip()]:
    k, v = item.split("=", 1)
    ed[k.strip()] = v.strip()
t = open(tmpl).read()
for key, val in ed.items():
    t, n = re.subn(r"(?mi)^(%s\s*=\s*)[^\s!]+" % re.escape(key), lambda m: m.group(1) + val, t)
    if n == 0:
        t, n = re.subn(r"(?m)^(Ltau\s*=)", lambda m: "%s = %s\n%s" % (key, val, m.group(1)), t, count=1)
    if n == 0:
        sys.exit("cannot set %s" % key)
sys.stdout.write(t)
