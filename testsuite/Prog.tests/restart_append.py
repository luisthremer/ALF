#!/usr/bin/env python3
"""#266: a failed HDF5 append stops the run before a checkpoint is published.
usage: restart_append.py <ALF.out> [--h5fault <ALF with h5_fault.c>] [--mpiexec <mpiexec>] [--sets]
--sets (PARALLEL_PARAMS build): two parameter sets, the fault in the second one only."""
import argparse, os, shutil, subprocess as sp, sys, tempfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import h5mini
import proc_run

ap = argparse.ArgumentParser()
ap.add_argument('exe'); ap.add_argument('--mpiexec'); ap.add_argument('--mpiexec-flags', default='-n'); ap.add_argument('--sets', action='store_true'); ap.add_argument('--h5fault')
a = ap.parse_args()
EXE = os.path.abspath(a.exe)
NP = 2 if a.mpiexec else 1
TMP = Path(tempfile.mkdtemp(prefix='restart_append_'))
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')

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
ham_T = 1.0, ham_U = 4.0, Mz = .true., Continuous = .false.
/
&VAR_QMC
Nwrap = 5, NSweep = 2, NBin = 1, Ltau = 1
/
"""

def run(d, exe=EXE, env=None):
    cmd = [a.mpiexec] + a.mpiexec_flags.split() + [str(NP)] if a.mpiexec else []
    return proc_run.run(cmd + [exe], d, 60, dict(os.environ, **env) if env else None)

folders = ['Temp_0', 'Temp_1'] if a.sets else ['.']
first = TMP / 'first'; first.mkdir()
(first / 'seeds').write_text('8752143\n6469788\n7345512\n5521091\n')
extra = '&VAR_TEMP\nN_exchange_steps = 0, N_Tempering_frequency = 10, mpi_per_parameter_set = 1\n/\n' if a.sets else ''
(first / 'parameters').write_text(PARAMS + extra)
for f in folders:
    (first / f).mkdir(exist_ok=True)
    (first / f / 'parameters').write_text(PARAMS + extra)
rc, out = run(first)
if rc: sys.exit(f'SETUP FAIL: rc={rc}: {out[-800:]}')
for f in folders:
    for p in (first / f).glob('confout_*'): shutil.copy(p, p.with_name(p.name.replace('confout', 'confin')))

faulty = folders[-1]
targets = [n for n, _, _ in h5mini.datasets(first / faulty / 'data.h5') if n.split('/')[-1] in ('obser', 'back', 'sign')]
pick = [n for n in ('Ener_scal/obser', 'Ener_scal/sign', 'Green_eq/obser', 'Green_eq/back', 'Green_eq/sign', 'Green_tau/obser',
                    'Green_tau/sign') if n in targets]
if len(pick) < 5: sys.exit(f'SETUP FAIL: datasets {targets}')

def checkpoints(d): return {str(p.relative_to(d)): p.read_bytes() for p in d.rglob('confout_*')}

def shape(name): return next(e for n, e, _ in h5mini.datasets(first / faulty / 'data.h5') if n == name)
def reshape(name, extents): return lambda f: h5mini.tool('reshape', f, name, *extents)
def freeze(name): return lambda f: h5mini.tool('freeze', f, name)    # the dataset can not grow any more

# name -> what happens to data.h5 before the run
CASES = {'control': None}
CASES.update({f'frozen {n}': freeze(n) for n in pick})
CASES.update({f'missing {n}': (lambda f, n=n: h5mini.tool('remove', f, n)) for n in ('Ener_scal/obser', 'Green_eq/back')})
e = shape('Ener_scal/obser')
CASES['shape larger'] = reshape('Ener_scal/obser', (e[0], e[1] + 1) + e[2:])
CASES['shape smaller'] = reshape('Ener_scal/obser', e[:-1] + (e[-1] - 1,))
CASES['rank of obser'] = reshape('Ener_scal/obser', e + (1,))
CASES['rank of sign'] = reshape('Ener_scal/sign', shape('Ener_scal/sign') + (2,))
g = shape('Green_eq/obser')
CASES['sites'] = reshape('Green_eq/obser', g[:-2] + (1, g[-1]))

failed = 0
def report(name, why):
    global failed
    failed += bool(why)
    print(f"{'FAIL' if why else 'PASS'} {name}" + (': ' + '; '.join(why) if why else ''), flush=True)

def check(name, d, rc, out, before):
    changed = sorted(k for k, v in checkpoints(d).items() if before.get(k) != v)
    why = [] if rc not in (0, None) else [f'the run succeeded (rc={rc})']
    # other parameter sets may or may not have finished their own bin when the run stops
    if [k for k in changed if faulty == '.' or k.startswith(faulty)]: why.append(f'checkpoint published: {changed}')
    if 'no checkpoint is written' not in out: why.append('message: ' + out[-300:])
    return why

for name, fault in CASES.items():
    d = TMP / name.replace('/', '-').replace(' ', '_'); shutil.copytree(first, d)
    if fault: fault(d / faulty / 'data.h5')
    before = checkpoints(d)
    rc, out = run(d)
    if fault: report(name, check(name, d, rc, out, before))
    else: report(name, [] if rc == 0 and checkpoints(d) != before else [f'rc={rc}: {out[-300:]}'])

# A run that stopped in the middle of an observable is not continued on top of what it left.
d = TMP / 'frozen_Ener_scal-sign'
(d / 'RUNNING').unlink(missing_ok=True)    # what the user does after a stopped run
before = checkpoints(d), (d / faulty / 'data.h5').read_bytes()
rc, out = run(d)
why = [] if rc not in (0, None) and 'different numbers of bins' in out else [f'rc={rc}: {out[-300:]}']
if (checkpoints(d), (d / faulty / 'data.h5').read_bytes()) != before: why.append('files changed')
report('continuation after a stopped append', why)

# Observables may hold different numbers of bins: here the time-displaced ones miss a segment.
d = TMP / 'ltau'; shutil.copytree(first, d)
why = []
for ltau in (0, 1):
    for f in folders + ['.']:
        text = (d / f / 'parameters').read_text()
        (d / f / 'parameters').write_text(text.replace(f'Ltau = {1 - ltau}', f'Ltau = {ltau}'))
    rc, out = run(d)
    if rc: why.append(f'Ltau = {ltau}: rc={rc}: {out[-300:]}')
report('Ltau changed between segments', why)

# H5Dwrite, H5Dclose and H5Fclose reporting a failure (h5_fault.c, linked into a second ALF).
if a.h5fault:
    for call, what in (('H5Dwrite', 'Ener_scal/sign'), ('H5Dclose', 'Ener_scal/sign'), ('H5Fclose', 'data.h5')):
        d = TMP / f'fail_{call}'; shutil.copytree(first, d)
        before = checkpoints(d)
        rc, out = run(d, os.path.abspath(a.h5fault), {'ALF_H5FAIL': f'{call}:{what}'})
        why = check(call, d, rc, out, before)
        if 'ALF_H5FAIL fired' not in out: why.append('the fault did not fire')
        report(f'{call} fails', why)

print(f'{failed} failed, work in {TMP}')
if not failed:
    print('PASS: restart append')
    shutil.rmtree(TMP)
sys.exit(1 if failed else 0)
