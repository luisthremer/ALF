#!/usr/bin/env python3
"""#266: a bin that could not be appended completely leaves no trace, and no checkpoint is published.
usage: restart_append.py <ALF.out> [--h5fault <ALF with h5_fault.c>] [--undo <restart-undo>] [--mpiexec <mpiexec>] [--sets]
--sets (PARALLEL_PARAMS build): two parameter sets, the fault in the second one only."""
import argparse, os, re, shutil, sys, tempfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import h5mini
import proc_run

ap = argparse.ArgumentParser()
ap.add_argument('exe'); ap.add_argument('--mpiexec'); ap.add_argument('--mpiexec-flags', default='-n'); ap.add_argument('--sets', action='store_true'); ap.add_argument('--h5fault'); ap.add_argument('--undo')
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
ham_T = 1.0, ham_U = 4.0, Mz = .true., Continuous = .false., ham_h0 = 0.1
/
&VAR_QMC
Nwrap = 5, NSweep = 2, NBin = 1, Ltau = 1
/
"""

def run(d, exe=EXE, env=None):
    cmd = [a.mpiexec] + a.mpiexec_flags.split() + [str(NP)] if a.mpiexec else []
    return proc_run.run([exe], d, 60, dict(os.environ, **env) if env else None, launcher=cmd)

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
                    'Green_tau/sign', 'SpinZ_local/obser', 'SpinZ_local/sign') if n in targets]
if len(pick) < 9: sys.exit(f'SETUP FAIL: datasets {targets}')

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
# the three writers (vector, lattice, local lattice) each name the shape of their sign themselves
for n in ('Ener_scal/sign', 'Green_eq/sign', 'SpinZ_local/sign'):
    CASES[f'rank of {n}'] = reshape(n, shape(n) + (2,))
g = shape('Green_eq/obser')
CASES['sites'] = reshape('Green_eq/obser', g[:-2] + (1, g[-1]))
def retype(name, stored): return lambda f: h5mini.tool('retype', f, name, stored)
CASES.update({f'{stored} {n}': retype(n, stored) for n, stored in
              (('Ener_scal/obser', 'real4'), ('Green_eq/sign', 'int4'), ('Green_eq/back', 'int8'))})

failed = 0
def report(name, why):
    global failed
    failed += bool(why)
    print(f"{'FAIL' if why else 'PASS'} {name}" + (': ' + '; '.join(why) if why else ''), flush=True)

def data(d): return {f: h5mini.datasets(d / f / 'data.h5') for f in folders}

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
    before, kept = checkpoints(d), h5mini.datasets(d / faulty / 'data.h5')
    rc, out = run(d)
    if fault:
        why = check(name, d, rc, out, before)
        now = h5mini.datasets(d / faulty / 'data.h5')
        if now != kept: why.append(f'datasets changed: {[n[0] for n, o in zip(now, kept) if n != o][:4]}')
        report(name, why)
    else: report(name, [] if rc == 0 and checkpoints(d) != before else [f'rc={rc}: {out[-300:]}'])

def set_nbin(d, n):
    for p in [d / 'parameters'] + [d / f / 'parameters' for f in folders]:
        p.write_text(re.sub(r'NBin = \d+', f'NBin = {n}', p.read_text()))

def take_over(d):
    """What the user does after a stopped run."""
    (d / 'RUNNING').unlink(missing_ok=True)
    for f in folders:
        for p in (d / f).glob('confout_*'): shutil.copy(p, p.with_name(p.name.replace('confout', 'confin')))

# Observables hold different numbers of bins, as after a killed run or with files of older versions: refused at the
# start, naming the number every dataset has to be cut to.
d = TMP / 'unequal'; shutil.copytree(first, d)
e = shape('Ener_scal/sign')
h5mini.tool('reshape', d / faulty / 'data.h5', 'Ener_scal/sign', e[0] + 1, *e[1:])
before = checkpoints(d), (d / faulty / 'data.h5').read_bytes()
rc, out = run(d)
why = [] if rc not in (0, None) and 'different numbers of bins' in out else [f'rc={rc}: {out[-300:]}']
# The number for the observables written before it, and how to see theirs.
for word in (f'Ener_scal/sign: {e[0] + 1} bins, cut to {e[0]}', f'Ener_scal/obser: {e[0]} bins',
             f'cut those that hold {e[0] + 1} bins to {e[0]}', 'h5ls -r'):
    if word not in out: why.append(f'message without "{word}": {out[-600:]}')
if (checkpoints(d), (d / faulty / 'data.h5').read_bytes()) != before: why.append('files changed')
report('continuation with unequal bins', why)

d = TMP / 'unequal_back'; shutil.copytree(first, d)
e = shape('Green_eq/back')
h5mini.tool('reshape', d / faulty / 'data.h5', 'Green_eq/back', e[0] + 1, *e[1:])
before = checkpoints(d), (d / faulty / 'data.h5').read_bytes()
rc, out = run(d)
why = [] if rc not in (0, None) and f'Green_eq/back: {e[0] + 1} bins, cut to {e[0]}' in out else [f'rc={rc}: {out[-600:]}']
if (checkpoints(d), (d / faulty / 'data.h5').read_bytes()) != before: why.append('files changed')
report('continuation with more bins of the background', why)
# Two interrupted observables with different histories have no common target for earlier observables.
d = TMP / 'unequal_two'; shutil.copytree(first, d)
file = d / faulty / 'data.h5'
n = shape('Ener_scal/sign')[0]
for dataset, bins in (('Ener_scal/sign', n + 1), ('Green_eq/obser', n + 1),
                      ('Green_eq/sign', n + 1), ('Green_eq/back', n + 2)):
    h5mini.tool('reshape', file, dataset, bins, *shape(dataset)[1:])
before = checkpoints(d), file.read_bytes()
rc, out = run(d)
why = [] if rc not in (0, None) and 'different numbers of bins' in out else [f'rc={rc}: {out[-300:]}']
for word in (f'Ener_scal/sign: {n + 1} bins, cut to {n}', f'Green_eq/back: {n + 2} bins, cut to {n + 1}',
             'Cut each observable that holds one bin more than those measured in the same runs'):
    if word not in out: why.append(f'message without "{word}": {out[-600:]}')
if 'cut those that hold' in out: why.append('one target given for different histories')
if (checkpoints(d), file.read_bytes()) != before: why.append('files changed')
report('continuation with two different cut counts', why)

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

# H5Dset_extent, H5Dwrite, H5Dclose and H5Fclose reporting a failure (h5_fault.c, linked into a second ALF), in the
# first and in a later bin of a run. What is left equals an undisturbed run of as many bins as were published, and the
# rerun of the rest equals the undisturbed run.
if a.h5fault:
    H5FAULT = os.path.abspath(a.h5fault)
    NBIN = 3
    refs = [first]
    for k in range(1, NBIN + 1):
        d = TMP / f'ref{k}'; shutil.copytree(first, d); set_nbin(d, k)
        rc, out = run(d)
        if rc: sys.exit(f'SETUP FAIL: reference {k}: rc={rc}: {out[-800:]}')
        refs.append(d)
    names = [n for n, _, _ in h5mini.datasets(first / faulty / 'data.h5') if n.split('/')[-1] == 'sign']
    last = 'Den_tau/sign' if 'Den_tau/sign' in names else names[-1]
    in_file = {'ALF_H5FAILFILE': faulty + '/'} if a.sets else {}

    def confout(d, f):    # HDF5 files carry time stamps: compare what is stored
        return {p.name: h5mini.datasets(p) if p.suffix == '.h5' else p.read_bytes() for p in (d / f).glob('confout_*')}

    # (fault, bins published before it); the check at the start closes every dataset once, before the first bin
    for spec, k in (('H5Dwrite:Ener_scal/sign', 0), ('H5Dwrite:Green_eq/sign:2', 1), ('H5Dset_extent:Green_eq/obser:2', 1),
                    ('H5Dclose:' + last + ':4', 2), ('H5Dwrite:Ener_scal/obser:3', 2), ('H5Fclose:data.h5:12', None),
                    ('H5Fclose_after_write:Ener_scal/sign', 0), ('H5Fclose_after_write:Green_eq/sign:2', 1),
                    ('H5Fclose_after_write:SpinZ_local/sign:3', 2),
                    ('H5Fopen_after_write:Ener_scal/sign:2', 1)):
        d = TMP / ('fail_' + spec.replace('/', '-').replace(':', '_')); shutil.copytree(first, d); set_nbin(d, NBIN)
        rc, out = run(d, H5FAULT, dict(in_file, ALF_H5FAIL=spec))
        why = [] if rc not in (0, None) else [f'the run succeeded (rc={rc})']
        if 'no checkpoint is written' not in out: why.append('message: ' + out[-300:])
        if 'ALF_H5FAIL fired' not in out: why.append('the fault did not fire')
        if k is None:    # which bin this close belongs to depends on the number of observables
            k = next((i for i in range(NBIN) if confout(d, faulty) == confout(refs[i], faulty)), 0)
        if confout(d, faulty) != confout(refs[k], faulty): why.append(f'checkpoint is not the one after {k} bins')
        if h5mini.datasets(d / faulty / 'data.h5') != h5mini.datasets(refs[k] / faulty / 'data.h5'):
            why.append(f'data.h5 is not the one of {k} bins')
        # The other parameter sets are not stopped in the middle of a bin.
        for f in folders:
            if f != faulty and data(d)[f] != data(refs[NBIN])[f]: why.append(f'{f} differs from its undisturbed run')
        if not why:
            take_over(d); set_nbin(d, NBIN - k)
            if a.sets:    # the other sets are complete: rerun them from where the faulty one is
                for f in folders:
                    if f != faulty: shutil.rmtree(d / f); shutil.copytree(refs[k] / f, d / f)
                take_over(d); set_nbin(d, NBIN - k)
            rc, out = run(d)
            if rc: why.append(f'rerun: rc={rc}: {out[-300:]}')
            if data(d) != data(refs[NBIN]): why.append('rerun: data differ from the undisturbed run')
            if any(confout(d, f) != confout(refs[NBIN], f) for f in folders): why.append('rerun: checkpoint differs')
        report(f'{spec} fails', why)

    # The very first bin of a new run: no observable stays behind.
    d = TMP / 'fresh'; d.mkdir()
    for p in ['seeds', 'parameters'] + [f + '/parameters' for f in folders if f != '.']:
        (d / p).parent.mkdir(exist_ok=True); shutil.copy(first / p, d / p)
    rc, out = run(d, H5FAULT, dict(in_file, ALF_H5FAIL='H5Dwrite:Green_eq/sign'))
    why = [] if rc not in (0, None) else [f'rc={rc}: {out[-300:]}']
    if 'ALF_H5FAIL fired' not in out: why.append('the fault did not fire')
    if h5mini.datasets(d / faulty / 'data.h5'): why.append(f"datasets left: {[n for n, _, _ in h5mini.datasets(d / faulty / 'data.h5')][:4]}")
    if not why:
        (d / 'RUNNING').unlink()
        rc, out = run(d)
        if rc or data(d)[faulty] != data(first)[faulty]: why.append(f'rerun differs, rc={rc}: {out[-300:]}')
    report('first bin of a new run', why)

    # Setting back fails as well: the message says what to cut by hand, and the next run refuses the file.
    d = TMP / 'undo'; shutil.copytree(first, d)
    n = shape('Ener_scal/obser')[0]
    rc, out = run(d, H5FAULT, dict(in_file, ALF_H5FAIL='H5Dwrite:Green_eq/sign,H5Dset_extent:Ener_scal/obser:2'))
    why = [] if rc not in (0, None) else [f'the run succeeded (rc={rc})']
    for call in ('H5Dwrite', 'H5Dset_extent'):
        if f'ALF_H5FAIL fired: {call}' not in out: why.append(f'the fault did not fire: {call}')
    word = f'data.h5: cut Ener_scal/obser to {n} bins by hand'
    if word not in out: why.append(f'message without "{word}": {out[-600:]}')
    now = {m: (e, b) for m, e, b in h5mini.datasets(d / faulty / 'data.h5')}
    for m, e, b in h5mini.datasets(first / faulty / 'data.h5'):
        if (now.get(m) != (e, b)) != (m == 'Ener_scal/obser'): why.append(f'{m}: {now.get(m, (None,))[0]}')
    (d / 'RUNNING').unlink(missing_ok=True)
    rc, out = run(d)
    if rc in (0, None) or 'different numbers of bins' not in out: why.append(f'next run: rc={rc}: {out[-300:]}')
    report('setting back fails', why)

# A dataset that grew more than once in one bin, and a group that did: the latest is taken back first.
if a.undo:
    d = TMP / 'undo_order'; d.mkdir()
    rc, out = proc_run.run([os.path.abspath(a.undo)], d, 60)
    got = {m: e[0] for m, e, _ in h5mini.datasets(d / 'undo.h5')} if (d / 'undo.h5').exists() else {}
    why = [] if rc == 0 else [f'rc={rc}']
    if 'by hand' in out: why.append('message: ' + out[-300:])
    if sorted(got) != ['kept/obser', 'kept/sign'] or set(got.values()) != {1}: why.append(f'datasets {got}')
    report('a dataset that grew twice', why)

print(f'{failed} failed, work in {TMP}')
if not failed:
    print('PASS: restart append')
    shutil.rmtree(TMP)
sys.exit(1 if failed else 0)
