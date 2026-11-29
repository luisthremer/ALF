#!/usr/bin/env python3
"""Prints the per-backend verdict cells of GPU_FEATURES.md section 1 from the results_*.tsv files.
usage: make_features_table.py   (run in p25_runs/).  A row = regexes on 'build/case'; the cell is the verdict count of the matching runs."""
import re, collections, os
FILES = [("CPU", "results_cpu.tsv"), ("host", "results.tsv"), ("nvidia", "results_h100.tsv"), ("amd", "results_amd.tsv"), ("intel", "results_max1550.tsv")]
D = {}
for b, f in FILES:
    D[b] = []
    if os.path.exists(f):
        for l in open(f).read().splitlines()[1:]:
            c = l.split("\t")
            if len(c) >= 9: D[b].append(("%s/%s" % (c[0], c[1]), c[3], c[6]))
def cell(b, pat):
    if not D[b]: return "untested (needs owner login)" if b == "intel" else "untested"
    m = [(k, v, r) for k, v, r in D[b] if re.fullmatch(pat, k)]
    if not m: return "untested"
    c = collections.Counter(v for _, v, _ in m)
    if len(c) == 1: return "%s (%d)" % (m[0][1], len(m))
    return ", ".join("%s %d" % (v, n) for v, n in c.most_common()) + " of %d" % len(m)
ROWS = [  # (feature, pattern on build/case, evidence)
 ("Hubbard Mz / SU(2), 4x4 .. 6x6, ladder, bilayer", r"serial/hub-(mz|su2)-.*|serial/hub-ladder|serial/hub-bilayer-square", "serial/hub-*"),
 ("Kondo", r"serial/(kondo-.*|mod-kondo)", "serial/mod-kondo; p26 cases_p26"), ("tV", r"serial/(tV-.*|mod-tV)", "serial/mod-tV; p26 cases_p26"),
 ("Spin_Peierls (field type 4, non-diagonal)", r"serial/(sp-.*|mod-spin-peierls)", "serial/mod-spin-peierls; p26 cases_p26"),
 ("Z2_Matter", r"serial/mod-Z2-matter", "serial/mod-Z2-matter"),
 ("LRC (field type 3, Langevin)", r"serial/(lrc-lang-.*|mod-LRC)", "serial/mod-LRC, lrc-lang-*"), ("Plain_Vanilla (Calc_Fl)", r"serial/(pv-.*|mod-plain-vanilla)", "serial/mod-plain-vanilla, pv-*"),
 ("HS field type 3, sequential (Hubbard Continuous)", r"serial/(t3-.*|mv-continuous-seq)", "serial/t3-*, mv-continuous-seq"),
 ("N_SUN 4", r"serial/hub-nsun4-.*", "serial/hub-nsun4-*"), ("Complex hopping", r"serial/hub-complex-.*", "serial/hub-complex-*"), ("Dense hopping (Checkerboard = F)", r"serial/hub-checkerboard-F", "serial/hub-checkerboard-F"),
 ("Symm = F", r"serial/hub-symm-F", "serial/hub-symm-F"), ("Delayed (Hubbard)", r"serial/(sch-delayed-.*|hub-dly4)", "serial/sch-delayed-*"), ("Submatrix (Hubbard)", r"serial/(sch-submatrix-N4|hub-sub4)", "serial/sch-submatrix-N4"),
 ("Sequential_scheme = auto", r"serial/sch-auto", "serial/sch-auto"), ("N_delay = -1 (timed)", r"serial/sch-timed-N-1", "serial/sch-timed-N-1"),
 ("Global moves", r"serial/mv-global", "serial/mv-global"), ("Global moves, discrete Hubbard", r"serial/mv-global-discrete", "serial/mv-global-discrete"), ("Global tau moves", r"serial/mv-global-tau", "serial/mv-global-tau"),
 ("Propose_S0", r"serial/mv-propose-S0", "serial/mv-propose-S0"), ("Langevin (Hubbard, ladder)", r"serial/(lang-.*|mv-langevin)", "serial/lang-*, mv-langevin"), ("HMC", r"serial/mv-hmc", "serial/mv-hmc"), ("MALA", r"serial/mv-mala-.*", "serial/mv-mala-*"),
 ("Stabilisation default", r"serial/hub-mz-4x4", "serial/hub-mz-4x4 (all serial runs)"), ("LOG", r"LOG/hub-.*", "LOG/hub-* (17 cases)"), ("STAB3", r"(STAB3|stab3)/.*", "stab3/*, STAB3/* (P2.6 cases)"), ("STAB1 / STAB2", r"(stab1|stab2)/.*", "stab1/*, stab2/*"), ("QRREF", r"QRREF/.*", "QRREF/*"),
 ("Ltau = 1 tau pass", r"serial/(hub-mz-4x4|tV-std-tau|lang-mz-4x4-tau)", "serial/hub-mz-4x4, tV-std-tau, lang-mz-4x4-tau"), ("Ltau = 0", r"serial/hub-ltau0", "serial/hub-ltau0"),
 ("Projector", r"serial/(proj-hubbard|mod-plain-vanilla-proj)", "serial/proj-hubbard, mod-plain-vanilla-proj"),
 ("MPI independent walkers (Hubbard)", r"MPI-np2/(hub-.*|sch-.*)", "MPI-np2/hub-*, sch-*"), ("MPI + Kondo / Global_moves", r"MPI-np2/(mod-kondo|mv-global)", "MPI-np2/mod-kondo, mv-global"), ("PARALLEL_PARAMS", r"PP-np2/.*", "PP-np2/*"),
 ("Tempering with exchange", r"TEMPERING-np2/(tp-(?!neg|nodet).*|temper-.*)", "TEMPERING-np2/temper-*, tp-*"),
 ("Tempering without determinant (tp-mz-nodet)", r"TEMPERING-np2/tp-mz-nodet", "TEMPERING-np2/tp-mz-nodet"),
 ("HDF5", r"HDF5/.*", "HDF5/*"), ("Restart", r"serial/restart-.*", "serial/restart-*"),
]
def verdict_all_works(name, pat):
    return all(cell(b, pat).startswith("works (") for b, _ in FILES)
def emit(rows):
    print("| Feature | " + " | ".join(b for b, _ in FILES) + " | Evidence `[build/case]` |"); print("|---" * (len(FILES) + 2) + "|")
    for name, pat, ev in rows:
        print("| %s | %s | `%s` |" % (name, " | ".join(cell(b, pat) for b, _ in FILES), ev))
def counts():
    for b, _ in FILES:
        c = collections.Counter(v for _, v, _ in D[b]); print("%-7s %3d runs  %s" % (b, len(D[b]), dict(c)))
if __name__ == "__main__":
    import sys
    if "--counts" in sys.argv: counts(); sys.exit()
    arch = [r for r in ROWS if verdict_all_works(r[0], r[1])]; main = [r for r in ROWS if r not in arch]
    print("### main table (%d rows)\n" % len(main)); emit(main); print("\n### archive (%d rows)\n" % len(arch)); emit(arch)
