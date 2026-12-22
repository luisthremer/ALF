#!/usr/bin/env python3
"""#266: a failed HDF5 append stops the run before a checkpoint is published.
usage: restart_append.py <ALF.out> [--mpiexec <mpiexec>] [--sets]
--sets (PARALLEL_PARAMS build): two parameter sets, the fault in the second one only."""
import argparse, os, shutil, subprocess as sp, sys, tempfile
from pathlib import Path

try:
    import h5py
except ImportError:
    print('SKIP: h5py is not available'); sys.exit(77)

ap = argparse.ArgumentParser()
ap.add_argument('exe'); ap.add_argument('--mpiexec'); ap.add_argument('--mpiexec-flags', default='-n'); ap.add_argument('--sets', action='store_true')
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

def run(d):
    cmd = [a.mpiexec] + a.mpiexec_flags.split() + [str(NP)] if a.mpiexec else []
    p = sp.run(cmd + [EXE], cwd=d, stdout=sp.PIPE, stderr=sp.STDOUT, timeout=60)
    return p.returncode, p.stdout.decode(errors='replace')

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
with h5py.File(first / faulty / 'data.h5') as h:
    targets = []
    h.visititems(lambda n, o: targets.append(n) if isinstance(o, h5py.Dataset) and n.split('/')[-1] in ('obser', 'back', 'sign') else None)
pick = [n for n in ('Ener_scal/obser', 'Ener_scal/sign', 'Green_eq/obser', 'Green_eq/back', 'Green_eq/sign', 'Green_tau/obser',
                    'Green_tau/sign') if n in targets]
if len(pick) < 5: sys.exit(f'SETUP FAIL: datasets {targets}')

def checkpoints(d): return {str(p.relative_to(d)): p.read_bytes() for p in d.rglob('confout_*')}

failed = 0
for name in ['control'] + pick:
    d = TMP / name.replace('/', '-'); shutil.copytree(first, d)
    if name != 'control':
        with h5py.File(d / faulty / 'data.h5', 'r+') as h:       # the dataset can not grow any more
            old = h[name]
            data, chunks, attrs = old[()], old.chunks, dict(old.attrs)
            del h[name]
            new = h.create_dataset(name, data=data, chunks=chunks, maxshape=data.shape)
            new.attrs.update(attrs)
    before = checkpoints(d)
    rc, out = run(d)
    changed = sorted(k for k, v in checkpoints(d).items() if before.get(k) != v)
    if name == 'control':
        why = [] if rc == 0 and changed else [f'rc={rc}, changed {changed}']
    else:
        why = [] if rc else ['the run succeeded']
        # other parameter sets may or may not have finished their own bin when the run stops
        if [k for k in changed if faulty == '.' or k.startswith(faulty)]: why.append(f'checkpoint published: {changed}')
        if 'no checkpoint is written' not in out: why.append('message: ' + out[-300:])
    failed += bool(why)
    print(f"{'FAIL' if why else 'PASS'} {name}" + (': ' + '; '.join(why) if why else ''), flush=True)
print(f'{failed} failed, work in {TMP}')
if not failed:
    print('PASS: restart append')
    shutil.rmtree(TMP)
sys.exit(1 if failed else 0)
