#!/usr/bin/env python3
"""gen_cell.py <src_dir> <cell> <run_dir> <nsweep> [--nbin N] [--host] [--uprof] [--accel k=v ...]
Writes parameters, seeds, accel (&ACCEL) and, with --uprof, debug (&DEBUG gpu_uprof) into run_dir.  Template = <src_dir>/Scripts_and_Parameters_files/Start.
Anchor cells (all: Beta 4, Dtau 0.1, Nwrap 10, Ltau 0 unless stated, NBin 1, Checkerboard T, Symm T, Sequential_scheme "auto", N_delay 64):
  H256   Hubbard L16, square, N_Phi=L^2/2 (pi flux), U 5.25, N_FL 2, N_SUN 2, Mz F, h0 0
  H1024  same, L32;  H1024tau = H1024 with Ltau 1
  T1024  tV, Square, L32, N_SUN 1, N_FL 1, ham_T 1, ham_V -1, others 0, N_Phi 0   (docs/benchmarks/sng2 mk.py 'tv')
  K1152  Kondo, Bilayer_square, L24 (Ndim 2*L^2=1152), N_SUN 2, N_FL 1, Uf 1, JK 2, Uc 0, T 1, chem 0
  S576   Spin_Peierls, Square, L24, N_SUN 2, N_FL 1, Jx=Jy=1, U 1.5, Lambda 0.1, omega0 0.5, h 0 (SP set of testsuite/GPU.tests/gpu_e2e.py, at beta 4)"""
import argparse, os, re, shutil, sys
ap = argparse.ArgumentParser()
ap.add_argument("src"); ap.add_argument("cell"); ap.add_argument("run"); ap.add_argument("nsweep", type=int)
ap.add_argument("--nbin", type=int, default=1); ap.add_argument("--host", action="store_true"); ap.add_argument("--uprof", action="store_true")
ap.add_argument("--accel", action="append", default=[]); ap.add_argument("--ltau", default=None)
a = ap.parse_args()
HUB = {"ham_name": '"Hubbard"', "Model": '"Hubbard"', "Mz": ".F.", "ham_U": "5.25d0", "ham_h0": "0.d0", "N_FL": "2", "N_SUN": "2"}
def hub(L, ltau): return dict(HUB, L1=str(L), L2=str(L), N_Phi=str(L*L//2), Ltau=str(ltau))
CELLS = {
 "H256": hub(16, 0), "H1024": hub(32, 0), "H1024tau": hub(32, 1),
 "T1024": {"ham_name": '"tV"', "Model": '"tV"', "L1": "32", "L2": "32", "N_SUN": "1", "N_FL": "1", "N_Phi": "0", "ham_T": "1.d0", "ham_chem": "0.d0",
           "ham_V": "-1.d0", "ham_T2": "0.d0", "ham_V2": "0.d0", "ham_Tperp": "0.d0", "ham_Vperp": "0.d0", "Ltau": "0"},
 "K1152": {"ham_name": '"Kondo"', "Model": '"Kondo"', "Lattice_type": '"Bilayer_square"', "L1": "24", "L2": "24", "N_SUN": "2", "N_FL": "1", "N_Phi": "0",
           "ham_T": "1.d0", "ham_chem": "0.d0", "ham_Uc": "0.d0", "ham_Uf": "1.d0", "ham_JK": "2.d0", "Ltau": "0"},
 "S576": {"ham_name": '"Spin_Peierls"', "Model": '"Spin_Peierls"', "L1": "24", "L2": "24", "N_SUN": "2", "N_FL": "1", "N_Phi": "0", "ham_Jx": "1.d0",
          "ham_Jy": "1.d0", "ham_U": "1.5d0", "ham_Lambda": "0.1d0", "ham_omega0": "0.5d0", "Ltau": "0"},
}
def generic(c):   # ticket #42 (warp-baseline): MODEL_L cells for the seven supported models, same physics as the Max harness
    m, L = c.rsplit("_", 1); L = int(L)
    if m == "hub": return hub(L, 0)
    if m == "tv": return dict(CELLS["T1024"], L1=str(L), L2=str(L))
    if m == "pv": return {"ham_name": '"Hubbard_Plain_Vanilla"', "Model": '"Hubbard_Plain_Vanilla"', "L1": str(L), "L2": str(L), "N_Phi": "0", "ham_U": "4.d0", "ham_chem": "0.d0", "Ltau": "0"}
    if m == "kondo": return dict(CELLS["K1152"], L1=str(L), L2=str(L))
    if m == "sp": return dict(CELLS["S576"], L1=str(L), L2=str(L))
    if m == "z2": return {"ham_name": '"Z2_Matter"', "Model": '"Z2_Matter"', "L1": str(L), "L2": str(L), "N_SUN": "2", "N_FL": "1", "N_Phi": "0", "Ltau": "0"}
    if m == "lrc": return {"ham_name": '"LRC"', "Model": '"LRC"', "L1": str(L), "L2": str(L), "N_SUN": "2", "N_FL": "1", "N_Phi": "0", "ham_chem": "0.0", "ham_U": "4.0", "ham_alpha": "0.1", "Ltau": "0"}
if a.cell not in CELLS and "_" in a.cell: CELLS[a.cell] = generic(a.cell)
if a.cell not in CELLS or CELLS[a.cell] is None: sys.exit("cell? %s" % sorted(CELLS))
ed = dict(CELLS[a.cell], Dtau="0.1d0", Beta="4.d0", Nwrap="10", NSweep=str(a.nsweep), NBin=str(a.nbin), CPU_MAX="0.0", Symm=".T.", Checkerboard=".T.",
          Accel_file='"accel"', N_walkers="1")
if a.ltau is not None: ed["Ltau"] = a.ltau
if a.uprof: ed["Debug_file"] = '"debug"'
os.makedirs(a.run, exist_ok=True)
st = os.path.join(a.src, "Scripts_and_Parameters_files", "Start")
shutil.copy(os.path.join(st, "seeds"), os.path.join(a.run, "seeds"))
t = open(os.path.join(st, "parameters")).read()
for k, v in ed.items():
    t, n = re.subn(r"(?mi)^(%s\s*=\s*)[^\s!]+" % re.escape(k), lambda m: m.group(1) + v, t)
    if n == 0: sys.exit("key %s not in template" % k)
open(os.path.join(a.run, "parameters"), "w").write(t)
acc = ['Sequential_scheme = "auto"', "N_delay = 64"] + (["gpu_disable = .true."] if a.host else []) + a.accel
open(os.path.join(a.run, "accel"), "w").write("&ACCEL\n" + "\n".join(acc) + "\n/\n")
if a.uprof: open(os.path.join(a.run, "debug"), "w").write('&DEBUG\ngpu_uprof = "1"\n/\n')
