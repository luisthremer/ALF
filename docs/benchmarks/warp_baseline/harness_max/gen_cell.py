#!/usr/bin/env python3
"""gen_cell.py SRC_DIR CELL RUN_DIR NSWEEP [--nbin N] [--beta B] [--nwrap N] [--ltau N] [--uprof] [--accel k=v ...] [--seed N]
Writes parameters, seeds, accel (&ACCEL) (and debug with --uprof) into RUN_DIR. Template = SRC_DIR/Scripts_and_Parameters_files/Start/parameters.
Anchor cells (default Beta 4, Dtau 0.1, Nwrap 10, Ltau 0, NBin per option, Checkerboard T, Symm T, Sequential_scheme "auto", N_delay 64, N_walkers 1):
  H256   Hubbard Square L16, N_Phi=L^2/2 (pi flux), U 5.25, N_FL 2, N_SUN 2, Mz F, h0 0   (= sng2 mk.py 'hub')
  H576   same, L24;  H1024 same, L32;  H1024tau = H1024 with Ltau 1
  T1024  tV, Square, L32, N_SUN 1, N_FL 1, ham_T 1, ham_chem 0, ham_V -1, other couplings 0, N_Phi 0   (sng2 mk.py 'tv')
  K1152  Kondo, Bilayer_square, L24 (2*L^2 = 1152 sites), N_SUN 2, N_FL 1, N_Phi 0, Uc 0, Uf 1, JK 2, T 1, chem 0  (sng2 mk.py 'kondo')
  S576   Spin_Peierls, Square, L24, N_SUN 2, N_FL 1, N_Phi 0, Jx=Jy=1, U 1.5, Lambda 0.1, omega0 0.5   (U/Lambda/omega0 as in testsuite/GPU.tests/gpu_e2e.py SP set, which uses L6 beta 2)
  Kxxx/Hxxx-style extras: T576 (tV L24)."""
import argparse, os, re, shutil, sys, random
ap = argparse.ArgumentParser()
ap.add_argument("src"); ap.add_argument("cell"); ap.add_argument("run"); ap.add_argument("nsweep", type=int)
ap.add_argument("--nbin", type=int, default=4); ap.add_argument("--beta", default="4.d0"); ap.add_argument("--nwrap", default="10")
ap.add_argument("--ltau", default=None); ap.add_argument("--uprof", action="store_true"); ap.add_argument("--accel", action="append", default=[])
ap.add_argument("--seed", type=int, default=None); ap.add_argument("--noaccel", action="store_true"); ap.add_argument("--thr", default=None); ap.add_argument("--seedoff", type=int, default=0)
a = ap.parse_args()
HUB = {"ham_name": '"Hubbard"', "Model": '"Hubbard"', "Mz": ".F.", "ham_U": "5.25d0", "ham_h0": "0.d0", "N_FL": "2", "N_SUN": "2"}
def hub(L, ltau=0): return dict(HUB, L1=str(L), L2=str(L), N_Phi=str(L*L//2), Ltau=str(ltau))
def tv(L): return {"ham_name": '"tV"', "Model": '"tV"', "L1": str(L), "L2": str(L), "N_SUN": "1", "N_FL": "1", "N_Phi": "0", "ham_T": "1.d0", "ham_chem": "0.d0",
           "ham_V": "-1.d0", "ham_T2": "0.d0", "ham_V2": "0.d0", "ham_Tperp": "0.d0", "ham_Vperp": "0.d0", "Ltau": "0"}
CELLS = {
 "H256": hub(16), "H576": hub(24), "H1024": hub(32), "H1024tau": hub(32, 1), "T1024": tv(32), "T576": tv(24),
 "K1152": {"ham_name": '"Kondo"', "Model": '"Kondo"', "Lattice_type": '"Bilayer_square"', "L1": "24", "L2": "24", "N_SUN": "2", "N_FL": "1", "N_Phi": "0",
           "ham_T": "1.d0", "ham_chem": "0.d0", "ham_Uc": "0.d0", "ham_Uf": "1.d0", "ham_JK": "2.d0", "Ltau": "0"},
 "S576": {"ham_name": '"Spin_Peierls"', "Model": '"Spin_Peierls"', "L1": "24", "L2": "24", "N_SUN": "2", "N_FL": "1", "N_Phi": "0", "ham_Jx": "1.d0",
          "ham_Jy": "1.d0", "ham_U": "1.5d0", "ham_Lambda": "0.1d0", "ham_omega0": "0.5d0", "Ltau": "0"},
}
# ticket #42 (warp-baseline): generic cells MODEL_L for the seven supported models (Ltau through the LTAU token)
def generic(c):
    m, L = c.rsplit("_", 1); L = int(L)
    if m == "hub": return hub(L)
    if m == "tv": return tv(L)
    if m == "pv": return {"ham_name": '"Hubbard_Plain_Vanilla"', "Model": '"Hubbard_Plain_Vanilla"', "L1": str(L), "L2": str(L), "N_Phi": "0", "ham_U": "4.d0", "ham_chem": "0.d0", "Ltau": "0"}
    if m == "kondo": return dict(CELLS["K1152"], L1=str(L), L2=str(L))
    if m == "sp": return dict(CELLS["S576"], L1=str(L), L2=str(L))
    if m == "z2": return {"ham_name": '"Z2_Matter"', "Model": '"Z2_Matter"', "L1": str(L), "L2": str(L), "N_SUN": "2", "N_FL": "1", "N_Phi": "0", "Ltau": "0"}
    if m == "lrc": return {"ham_name": '"LRC"', "Model": '"LRC"', "L1": str(L), "L2": str(L), "N_SUN": "2", "N_FL": "1", "N_Phi": "0", "ham_chem": "0.0", "ham_U": "4.0", "ham_alpha": "0.1", "Ltau": "0"}
    return None
if a.cell not in CELLS and "_" in a.cell and generic(a.cell): CELLS[a.cell] = generic(a.cell)
if a.cell not in CELLS: sys.exit("cell? %s" % sorted(CELLS))
ed = dict(CELLS[a.cell], Dtau="0.1d0", Beta=a.beta, Nwrap=a.nwrap, NSweep=str(a.nsweep), NBin=str(a.nbin), CPU_MAX="0.0", Symm=".T.", Checkerboard=".T.", N_walkers="1")
if not a.noaccel: ed["Accel_file"] = '"accel"'
if a.ltau is not None: ed["Ltau"] = a.ltau
if a.thr: ed["Unstable_threshold"] = a.thr
if a.uprof: ed["Debug_file"] = '"debug"'
os.makedirs(a.run, exist_ok=True)
st = os.path.join(a.src, "Scripts_and_Parameters_files", "Start")
seed = (a.seed if a.seed is not None else random.Random(1000 + int(ed["L1"])).randint(1, 2**30)) + a.seedoff
open(os.path.join(a.run, "seeds"), "w").write("%12d\n" % seed)
t = open(os.path.join(st, "parameters")).read()
for k, v in ed.items():
    t, n = re.subn(r"(?mi)^(%s\s*=\s*)[^\s!]+" % re.escape(k), lambda m: m.group(1) + v, t)  # all namelists carrying the key (as sng2 mk.py)
    if n == 0: sys.exit("key %s not in template" % k)
open(os.path.join(a.run, "parameters"), "w").write(t)
if not a.noaccel:
    acc = ['Sequential_scheme = "auto"', "N_delay = 64"]
    for kv in a.accel:  # later entries override earlier ones with the same key
        k = kv.split("=")[0].strip(); acc = [l for l in acc if l.split("=")[0].strip() != k] + [kv.replace("=", " = ", 1)]
    open(os.path.join(a.run, "accel"), "w").write("&ACCEL\n" + "\n".join(acc) + "\n/\n")
if a.uprof: open(os.path.join(a.run, "debug"), "w").write('&DEBUG\ngpu_uprof = "1"\n/\n')
