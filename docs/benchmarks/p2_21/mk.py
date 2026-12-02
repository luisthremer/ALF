#!/usr/bin/env python3
"""mk.py TEMPLATE MODEL L LTAU NRANKS NBIN [BETA|THETA] > parameters
MODEL: hub (Hubbard, grant set), hubp (Hubbard projector, Theta), kondo (Bilayer_square), tv (Square, N_SUN=1)."""
import re, sys
tmpl, model, L, ltau, nr, nbin = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5], sys.argv[6]
x = sys.argv[7] if len(sys.argv) > 7 else None
ed = {"L1": str(L), "L2": str(L), "Dtau": "0.1d0", "Beta": f"{x or 4}.d0" if model != "hubp" else "4.d0", "Ltau": ltau, "NSweep": __import__("os").environ.get("NSW","1"), "NBin": nbin, "CPU_MAX": "0.0",
      "mpi_per_parameter_set": nr, "Sequential_scheme": '"%s"' % __import__("os").environ.get("SCHEME","auto"), "N_delay": __import__("os").environ.get("NDELAY","64"), "Nwrap": "10", "Checkerboard": ".T."}
block = None
if model in ("hub", "hubp"):
    ed.update(N_Phi=str(L * L // 2), ham_h0="0.d0", ham_U="5.25d0", Mz=".F.", Symm=".T.", N_FL="2")
    if model == "hubp":
        ed.update(Projector=".T.", Theta=f"{x or 2}.d0")
elif model == "kondo":
    ed.update(ham_name='"Kondo"', Model='"Kondo"', Lattice_type='"Bilayer_square"', N_SUN="2", N_FL="1", N_Phi="0", Symm=".T.")
    block = "&VAR_Kondo\nham_T = 1.d0\nHam_chem = 0.d0\nHam_Uc = 0.d0\nham_Uf = 1.d0\nHam_JK = 2.d0\n/\n"
elif model == "tv":
    ed.update(ham_name='"tV"', Model='"tV"', Lattice_type='"Square"', N_SUN="1", N_FL="1", N_Phi="0", Symm=".T.")
    block = "&VAR_tV\nham_T = 1.d0\nHam_chem = 0.d0\nham_V = -1.d0\nham_T2 = 0.d0\nham_V2 = 0.d0\nham_Tperp = 0.d0\nham_Vperp = 0.d0\n/\n"
elif model == "sp":
    ed.update(ham_name='"Spin_Peierls"', Model='"Spin_Peierls"', Lattice_type='"Square"', N_SUN="2", N_FL="1", N_Phi="0", Symm=".T.")
    block = "&VAR_Spin_Peierls\nham_U = 1.5d0\nham_Lambda = 0.1d0\nham_omega0 = 0.5d0\n/\n"
else:
    sys.exit("model?")
out = []; skip = False; seen = set()
for line in open(tmpl):
    s = line.rstrip("\n")
    if block and s.startswith("&VAR_Hubbard"):
        skip = True
    if skip:
        if s.strip() == "/":
            skip = False
        continue
    m = re.match(r"^(\s*)(\w+)(\s*=\s*)(.*)$", s)
    if m and m.group(2) in ed:
        s = f"{m.group(1)}{m.group(2)}{m.group(3)}{ed[m.group(2)]}"; seen.add(m.group(2))
    out.append(s)
miss = set(ed) - seen
if miss: sys.exit(f"keys not in template: {sorted(miss)}")
txt = "\n".join(out) + "\n" + (block or "")
print(txt, end="")
