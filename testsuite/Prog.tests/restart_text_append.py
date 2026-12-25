#!/usr/bin/env python3
"""#417: a text measurement file that cannot be written stops the run; its bin leaves no trace in the other files and
no checkpoint counts it. With the file back in place the continuation equals an undisturbed run.
usage: restart_text_append.py <ALF.out> [--mpiexec <mpiexec>] [--sets]
--sets (PARALLEL_PARAMS build): two parameter sets, the fault in the second one only."""
import argparse, os, shutil, sys, tempfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import proc_run

ap = argparse.ArgumentParser()
ap.add_argument('exe'); ap.add_argument('--mpiexec'); ap.add_argument('--mpiexec-flags', default='-n'); ap.add_argument('--sets', action='store_true')
a = ap.parse_args()
EXE = os.path.abspath(a.exe)
TMP = Path(tempfile.mkdtemp(prefix='restart_text_append_'))
PARAMS = """&VAR_ham_name
ham_name = 'Hubbard'
/
&VAR_lattice
Lattice_type = 'N_leg_ladder', Model = 'Hubbard', L1 = 4, L2 = 1
/
&VAR_Model_Generic
Checkerboard = .false., Symm = .true., Dtau = 0.1, Beta = 1.0
/
&VAR_Hubbard
ham_T = 1.0, ham_U = 4.0, Mz = .true., Continuous = .false., ham_h0 = 0.1
/
&VAR_QMC
Nwrap = 5, NSweep = 2, NBin = 1, Ltau = 1
/
"""
folders = ['Temp_0', 'Temp_1'] if a.sets else ['.']
faulty = folders[-1]
extra = '&VAR_TEMP\nN_exchange_steps = 0, N_Tempering_frequency = 10, mpi_per_parameter_set = 1\n/\n' if a.sets else ''

def run(d):
    cmd = [a.mpiexec] + a.mpiexec_flags.split() + ['2'] if a.mpiexec else []
    return proc_run.run([EXE], d, 60, None, launcher=cmd)

def take_over(d):
    (d / 'RUNNING').unlink(missing_ok=True)
    for f in folders:
        for p in (d / f).glob('confout_*'): shutil.copy(p, p.with_name(p.name.replace('confout', 'confin')))

def bins(d, f):
    return {p.name: p.read_bytes() for p in (d / f).iterdir() if p.is_file()
            and p.name.endswith(('_scal', '_eq', '_tau', '_local', '_localtau', '_info'))}

def checkpoints(d, f): return {p.name: p.read_bytes() for p in (d / f).glob('confout_*')}

first = TMP / 'first'; first.mkdir()
(first / 'seeds').write_text('8752143\n6469788\n7345512\n5521091\n')
(first / 'parameters').write_text(PARAMS + extra)
for f in folders:
    (first / f).mkdir(exist_ok=True)
    (first / f / 'parameters').write_text(PARAMS + extra)
rc, out = run(first)
if rc: sys.exit(f'SETUP FAIL: rc={rc}: {out[-800:]}')
take_over(first)
second = TMP / 'second'; shutil.copytree(first, second)
rc, out = run(second)
if rc: sys.exit(f'SETUP FAIL: continuation: rc={rc}: {out[-800:]}')

failed = 0
kinds = ['folder'] + (['/dev/full'] if os.path.exists('/dev/full') else [])
for kind in kinds:
    for name in ('Ener_scal', 'Green_eq', 'SpinZ_local', 'Green_tau', 'Green_tau_info'):
        d = TMP / (name + kind.replace('/', '_')); shutil.copytree(first, d)
        file = d / faulty / name
        if not file.is_file(): sys.exit(f'SETUP FAIL: no {name}')
        why = []
        if name.endswith('_info') and kind == 'folder': continue    # an existing entry is not written again
        file.unlink()
        if kind == 'folder': file.mkdir()
        else: file.symlink_to(kind)
        if name.endswith('_info'):    # a link to nowhere: the file cannot be created
            file.unlink(); file.symlink_to('missing/folder')
        before, kept = bins(d, faulty), checkpoints(d, faulty)
        rc, out = run(d)
        if rc in (0, None): why.append(f'the run succeeded (rc={rc})')
        if 'no checkpoint is written' not in out: why.append('message: ' + out[-300:])
        if checkpoints(d, faulty) != kept: why.append('checkpoint published')
        after = bins(d, faulty)
        if after != before: why.append(f'files changed: {[n for n in sorted(after | before) if after.get(n) != before.get(n)]}')
        # the other parameter sets are not stopped in the middle of a bin
        for f in folders:
            if f != faulty and bins(d, f) != bins(second, f): why.append(f'{f} differs from its undisturbed run')
        if not why:
            file.rmdir() if kind == 'folder' else file.unlink()
            shutil.copy(first / faulty / name, file)
            for f in folders:
                if f != faulty: shutil.rmtree(d / f); shutil.copytree(first / f, d / f)
            take_over(d)
            rc, out = run(d)
            if rc: why.append(f'rerun: rc={rc}: {out[-300:]}')
            if any(bins(d, f) != bins(second, f) or checkpoints(d, f) != checkpoints(second, f) for f in folders):
                why.append('rerun differs from the undisturbed run')
        failed += bool(why)
        print(f"{'FAIL' if why else 'PASS'} {name} -> {kind}" + (': ' + '; '.join(why) if why else ''), flush=True)

print(f'{failed} failed, work in {TMP}')
if not failed:
    print('PASS: restart text append')
    shutil.rmtree(TMP)
sys.exit(1 if failed else 0)
