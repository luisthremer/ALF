#!/usr/bin/env python3
"""#373: whole ALF.out runs with rng = "philox".
usage: restart_philox.py <ALF.out> <restart-seed> <out_to_in.sh> [--mpiexec "<launcher and flags>"] [--h5tool P] [--only NAME ...]
A split run (2 bins, out_to_in.sh, 2 bins) must end in the same set as 4 bins at once: fields, key, counter,
spare Gaussian, position, caches and counts; and write the same measurements."""
import argparse, os, re, shutil, struct, subprocess as sp, sys, tempfile
from pathlib import Path
import h5mini
import proc_run
import philox_reference

ap = argparse.ArgumentParser()
ap.add_argument('exe'); ap.add_argument('seed_tool'); ap.add_argument('out_to_in'); ap.add_argument('--mpiexec')
ap.add_argument('--h5tool'); ap.add_argument('--only', nargs='*'); ap.add_argument('--keep')
ap.add_argument('--device', action='store_true', help='GPU=host build: the device path')
ap.add_argument('--sets', choices=('tempering', 'parallel_params'), help='that build: parameter sets Temp_0, Temp_1')
a = ap.parse_args()
EXE, SEED_TOOL, OUT_TO_IN = (os.path.abspath(p) for p in (a.exe, a.seed_tool, a.out_to_in))
NP = 2 if a.mpiexec else 1
FOLDERS = ['.']
if a.sets:
    FOLDERS = ['Temp_0', 'Temp_1']
    NP = 2 if a.sets == 'tempering' else 4    # ranks per parameter set: 1 and 2
TMP = Path(a.keep or tempfile.mkdtemp(prefix='restart_philox_')); TMP.mkdir(exist_ok=True)
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
if a.h5tool: os.environ['ALF_H5TOOL'] = a.h5tool

SEQUENTIAL = 'Sequential = .true., Ltau = 1'
SEEDS = [8752143, 6469788, 7345512, 5521091, 1928374, 5647382, 9182736, 4455667]
ACCEL = 'rng = "philox"\n'

class Failed(Exception): pass

class Setup:
    """One ALF input: update settings, model, walkers, acceleration lines."""
    rng = ACCEL
    def __init__(self, qmc=SEQUENTIAL, var='', continuous=False, model='', accel='', ham='', exchange=0):
        self.qmc, self.var, self.continuous, self.model, self.accel, self.ham = qmc, var, continuous, model, accel, ham
        self.exchange = exchange    # N_exchange_steps (tempering)

    def write(self, d, bins):
        d.mkdir(exist_ok=True)
        lines = self.rng + self.accel
        text = f"""&VAR_ham_name
ham_name = 'Hubbard'
/
&VAR_lattice
Lattice_type = 'N_leg_ladder', Model = 'Hubbard', L1 = 4, L2 = 1
/
&VAR_Model_Generic
{self.model}Checkerboard = .false., Symm = .true., Dtau = 0.1, Beta = 1.0
/
&VAR_Hubbard
ham_T = 1.0, ham_U = 4.0, Mz = .true., Continuous = {'.true.' if self.continuous else '.false.'}{self.ham}
/
&VAR_QMC
Accel_file = 'acceleration', Nwrap = 5, NSweep = 4, NBin = {bins}, {self.qmc}
{self.var}
/
"""
        for i, folder in enumerate(FOLDERS):
            (d / folder).mkdir(exist_ok=True)
            if a.sets:    # the sets differ in U, so that an exchange is a real decision
                text_i = text.replace('ham_U = 4.0', f'ham_U = {4.0 + 0.5 * i}') + (
                    f'&VAR_TEMP\nN_exchange_steps = {self.exchange}, N_Tempering_frequency = 1, '
                    f'mpi_per_parameter_set = {NP // 2}\n/\n')
            else: text_i = text
            (d / folder / 'parameters').write_text(text_i)
            (d / folder / 'acceleration').write_text(f'&ACCEL\n{lines}/\n')
            if folder == 'Temp_0':
                (d / 'parameters').write_text(text_i)
                (d / 'acceleration').write_text(f'&ACCEL\n{lines}/\n')
        (d / 'seeds').write_text(''.join(f'{s}\n' for s in SEEDS))
        return d

def run(d, timeout=120, exe=EXE):
    launch = a.mpiexec.split() + ['-n', str(NP)] if a.mpiexec else []
    return proc_run.run(launch + [exe], d, timeout)

def ok(d):
    rc, out = run(d)
    if rc != 0: raise Failed(f'{d.name}: rc={rc}: ' + ' | '.join(out.strip().splitlines()[-8:])[-700:])
    info = (d / FOLDERS[-1] / 'info').read_text() if (d / FOLDERS[-1] / 'info').exists() else ''
    if 'effective=philox' not in info: raise Failed(f'{d.name}: info does not say effective=philox')
    if 'gpu_resident = .true.' in (d / FOLDERS[-1] / 'acceleration').read_text() and 'resident groups' not in info:
        raise Failed(f'{d.name}: the resident path did not run')
    return out

def shift(d):
    p = sp.run(['bash', OUT_TO_IN], cwd=d, capture_output=True, text=True, timeout=60)
    if p.returncode: raise Failed(f'{d.name}: out_to_in rc={p.returncode}: {p.stdout}{p.stderr}'[-700:])

def manifest(d):
    lines = (d / 'confout.manifest').read_text().splitlines()
    if lines[0] != 'ALF-restart-manifest 1' or lines[-1] != 'end': raise Failed(f'{d.name}: manifest is not complete')
    return [dict(zip('tag group id g folder suffix length digest bins sweeps equal tau'.split(), l.split())) for l in lines[1:-1]]

def named(d):
    return [d / o['folder'] / f"confout_{o['id']}.g{o['g']}{'.h5' if o['suffix'] == 'h5' else ''}" for o in manifest(d)]

def content(path):
    """Everything in a record but the generation: fields, stream state and position, cache, counts."""
    if path.suffix == '.h5':
        return sorted((n, v) for n, v in h5mini.dump(path).items() if not n.endswith('generation'))
    return [l for l in path.read_text().splitlines() if l.split(' ')[0] != 'generation']

def measurements(d):
    found = {}
    for f in sorted(d.rglob('*')):
        key = str(f.relative_to(d))
        if f.name == 'data.h5': found[key] = h5mini.datasets(f)
        elif f.name.endswith(('_scal', '_eq', '_tau')): found[key] = f.read_bytes()
    return found

NUMBER = re.compile(rb'[-+]?\d+\.\d+(?:[EeDd][-+]?\d+)?')

def same_measurements(got, want):
    """Byte for byte on the CPU. A device-path continuation differs from the uninterrupted run in the last digits
    of the observables, with the native generator as well, so there the numbers agree to 1e-10 (walker_gate.py);
    fields, streams and counts stay byte for byte."""
    if not want or got.keys() != want.keys(): return False
    if not a.device: return got == want
    for key in want:
        x, y = got[key], want[key]
        if isinstance(x, list):    # datasets of data.h5: name, extents, doubles
            if [(n, e) for n, e, _ in x] != [(n, e) for n, e, _ in y]: return False
            pairs = [(struct.unpack('<%dd' % (len(u[2]) // 8), u[2]), struct.unpack('<%dd' % (len(v[2]) // 8), v[2]))
                     for u, v in zip(x, y)]
        else:
            # list-directed output: a blank where the other has the minus sign of a rounding error
            layout = lambda t: re.sub(rb' *#', b'#', NUMBER.sub(b'#', t))
            if layout(x) != layout(y): return False
            pairs = [tuple([float(n.replace(b'D', b'E')) for n in NUMBER.findall(t)] for t in (x, y))]
        for u, v in pairs:
            if any(abs(p - q) > 1e-10 * max(1.0, abs(p), abs(q)) for p, q in zip(u, v)): return False
    return True

def compare(got, want, name):
    bad = []
    if len(manifest(got)) != len(manifest(want)): return [f'{name}: {len(manifest(got))} owners']
    for x, y, u, v in zip(named(got), named(want), manifest(got), manifest(want)):
        if content(x) != content(y): bad.append(f'{name}: {x.name} differs from the uninterrupted run')
        counts = lambda o: [o[k] for k in ('group', 'id', 'bins', 'sweeps', 'equal', 'tau')]
        if counts(u) != counts(v): bad.append(f'{name}: counts {counts(u)}, uninterrupted {counts(v)}')
    if not same_measurements(measurements(got), measurements(want)): bad.append(f'{name}: measurements differ')
    return bad

def split(name, setup, second=None):
    """4 bins at once against 2 + 2; second: the setup of the second half, if it differs."""
    whole = setup.write(TMP / f'{name}_whole', 4); ok(whole)
    part = setup.write(TMP / f'{name}_split', 2); ok(part)
    shift(part)
    if second is not None: second.write(part, 2)
    ok(part)
    if 'input=v2' not in (part / FOLDERS[-1] / 'info').read_text(): return [f'{name}: the second half did not read a set']
    return compare(part, whole, name)

def snapshot(d): return sorted((str(f.relative_to(d)), f.read_bytes()) for f in d.rglob('*')
                               if f.is_file() and f.name not in ('RUNNING', 'info', 'info_git'))

def refused(name, setup, word):
    """A configuration without a passing test stops with its reason before anything changes."""
    d = setup.write(TMP / name, 1)
    before = snapshot(d)
    rc, out = run(d)
    bad = []
    if rc in (0, None) or word not in out:
        bad.append(f'{name}: rc={rc}, no "{word}" in: ' + ' | '.join(out.strip().splitlines()[-5:])[-400:])
    if snapshot(d) != before: bad.append(f'{name}: files changed')
    return bad

def read_field(path):
    """The field values of a set record, in the order of the file: time slice by time slice."""
    lines = path.read_text().splitlines()
    n = {w[0]: int(w[1]) for w in (l.split() for l in lines) if w and w[0] in ('n_op', 'n_time')}
    start = lines.index('configuration') + 1
    hexes = [l.split()[0] for l in lines[start:start + n['n_op'] * n['n_time']]]
    return [struct.unpack('>d', bytes.fromhex(h))[0] for h in hexes]

def t_fresh_blocks():
    """A fresh run before its first sweep: the Ising fields are the first uniforms of each owner's stream."""
    bad = []
    d = Setup().write(TMP / 'fresh', 1)
    rc, out = run(d, exe=SEED_TOOL)
    if rc != 0: raise Failed(f'fresh: rc={rc}: ' + out[-600:])
    if a.h5tool: return bad      # the text build compares the values
    for owner, path in enumerate(named(d)):
        values = read_field(path)
        key, counter = philox_reference.fresh(SEEDS[len(named(d)) - 1 - owner], 0, owner)      # the last owner reads the first line
        words = philox_reference.take_words(key, counter, 0, 2 * len(values))[0]
        want = [-1 if philox_reference.uniform(*words[2 * n:2 * n + 2]) > 0.5 else 1 for n in range(len(values))]
        if values != want: bad.append(f'fresh: owner {owner}: {values[:8]} instead of {want[:8]}')
    return bad

SETUPS = {
    'sequential': Setup(),
    'sequential_ltau0': Setup('Sequential = .true., Ltau = 0'),
    'projector': Setup(model='Projector = .true., Theta = 0.5, '),
    'global_tau': Setup(var='Global_tau_moves = .true., N_Global_tau = 2'),
    'global_moves': Setup(var='Global_moves = .true., N_Global = 2'),
    'su2': Setup(ham=', Mz = .false.'),
}
WALKERS = lambda n, g=1: Setup(var=f'N_walkers = {n}', accel=f'walker_group_size = {g}\n' if g > 1 else '')
SETUPS.update({'walkers2': WALKERS(2), 'walkers4': WALKERS(4), 'groups2': WALKERS(4, 2), 'groups4': WALKERS(4, 4)})
# name -> setup of the second half, where it differs: another group width, or the generator taken from the set
SECOND = {'width_2_to_4': (WALKERS(4, 2), WALKERS(4, 4)), 'auto_resume': (Setup(), Setup(accel=''))}
SECOND['auto_resume'][1].rng = ''
REFUSED = {
    'langevin': (Setup('Sequential = .false., Ltau = 0', var='Langevin = .true., Delta_t_Langevin_HMC = 0.01',
                       continuous=True), 'Philox is not tested'),
    'hmc': (Setup('Sequential = .false., Ltau = 0', var='HMC = .true., Delta_t_Langevin_HMC = 0.1, Leapfrog_steps = 2',
                  continuous=True), 'Philox is not tested'),
    'mala': (Setup(var='Global_MALA_moves = .true., N_Global_MALA_sweeps = 1, Delta_t_MALA_global = 0.1, '
                       'Max_Force_MALA_global = 1.5', continuous=True), 'Philox is not tested'),
    'continuous': (Setup(continuous=True), 'Philox is not tested'),
}

def splits(*names):
    return lambda: sum((split(n, SETUPS[n]) for n in names), [])

def imported(d, source, name, seeds):
    """A new folder d that imports the configuration of the set in source; returns its parameters' owner files."""
    setup = Setup(var='N_walkers = 2')
    setup.write(d, 1)
    edit = (d / 'parameters').read_text().replace('NBin = 1', 'NBin = 1, Restart_import_configuration = .true.')
    (d / 'parameters').write_text(edit)
    (d / 'seeds').write_text(''.join(f'{s}\n' for s in seeds))
    for f in source.glob('confin*'): shutil.copy(f, d / f.name)

def t_import():
    """An import takes the fields and nothing else: new streams from seeds, and never the imported ones again (C2)."""
    source = WALKERS(2).write(TMP / 'import_source', 2); ok(source)
    fields = [read_field(f) for f in named(source)] if not a.h5tool else None
    shift(source)
    d = TMP / 'import_same'; imported(d, source, 'same', SEEDS)
    before = snapshot(d)
    rc, out = run(d, exe=SEED_TOOL)
    bad = []
    if rc in (0, None) or 'repeat the random numbers' not in out: bad.append(f'import: same seeds rc={rc}: {out[-300:]}')
    if snapshot(d) != before: bad.append('import: the refused run changed files')
    d = TMP / 'import_new'; imported(d, source, 'new', [s + 1 for s in SEEDS])
    rc, out = run(d, exe=SEED_TOOL)
    if rc != 0: raise Failed(f'import: rc={rc}: ' + out[-600:])
    if a.h5tool: return bad
    if [read_field(f) for f in named(d)] != fields: bad.append('import: other fields than the source')
    for path, owner in zip(named(d), manifest(d)):
        lines = dict(l.split(' ', 1) for l in path.read_text().splitlines() if l.startswith('rng/'))
        if lines['rng/position'] != '0': bad.append(f'import: {path.name} at position {lines["rng/position"]}')
        if [owner[k] for k in ('bins', 'sweeps')] != ['0', '0']: bad.append(f'import: counts {owner}')
    return bad

def t_queued():
    """A draw handed out to a device window and not yet used stops the publication."""
    d = Setup().write(TMP / 'queued', 1)
    launch = a.mpiexec.split() + ['-n', str(NP)] if a.mpiexec else []
    rc, out = proc_run.run(launch + [SEED_TOOL, 'queued'], d, 120)
    bad = []
    if rc in (0, None) or 'ending decision' not in out: bad.append(f'queued: rc={rc}: {out[-300:]}')
    if list(d.glob('confout*')): bad.append('queued: a checkpoint was written')
    return bad

def t_conflict():
    """The set keeps its generator, and a legacy checkpoint is native."""
    d = Setup().write(TMP / 'conflict', 1); ok(d); shift(d)
    other = Setup(); other.rng = 'rng = "fortran"\n'; other.write(d, 1)
    before = snapshot(d)
    rc, out = run(d)
    bad = []
    if rc in (0, None) or 'conflicts with the saved RNG' not in out: bad.append(f'conflict: rc={rc}: {out[-300:]}')
    if snapshot(d) != before: bad.append('conflict: files changed')
    old = TMP / 'legacy'; other.write(old, 1)
    rc, out = run(old)
    if rc != 0: raise Failed(f'legacy: rc={rc}: ' + out[-600:])
    shift(old); Setup().write(old, 1)
    before = snapshot(old)
    rc, out = run(old)
    if rc in (0, None) or 'conflicts with the saved RNG' not in out: bad.append(f'legacy: rc={rc}: {out[-300:]}')
    if snapshot(old) != before: bad.append('legacy: files changed')
    return bad

# The device path of a GPU=host build (DESIGN 6.1): individual walkers draw on the host, resident groups on the device.
def device(width, mz=True, resident=True, qmc=SEQUENTIAL, var='N_walkers = 4', **more):
    accel = ''
    if width > 1: accel = f'allow_experimental = .true.\ngpu_resident = .true.\nwalker_group_size = {width}\n'
    if not resident: accel = 'gpu_disable = .true.\n' + (f'walker_group_size = {width}\n' if width > 1 else '')
    return Setup(qmc, var=var, accel=accel, ham='' if mz else ', Mz = .false.', **more)

DEVICE = {}
for mz, tag in ((True, 'mz'), (False, 'su2')):
    for width in (1, 2, 4):
        DEVICE[f'{tag}_width{width}'] = (device(width, mz), None)
    DEVICE[f'{tag}_width_2_to_4'] = (device(2, mz), device(4, mz))
    DEVICE[f'{tag}_host_to_device'] = (device(2, mz, resident=False), device(2, mz))
    DEVICE[f'{tag}_device_to_host'] = (device(4, mz), device(1, mz, resident=False))
DEVICE['ltau0_width2'] = (device(2, qmc='Sequential = .true., Ltau = 0'), None)
# The reference of a change of path is the run on the first path.
DEVICE_REFUSED = {
    'projector': device(2, model='Projector = .true., Theta = 0.5, '),
    'global_tau': device(2, var='N_walkers = 4, Global_tau_moves = .true., N_Global_tau = 2'),
    'global_moves': device(2, var='N_walkers = 4, Global_moves = .true., N_Global = 2'),
    'continuous': device(2, continuous=True),
}

def t_exchange():
    """Exchange steps draw from the walkers' streams and survive a split run."""
    bad = split('exchange', Setup(exchange=6))
    plain = Setup().write(TMP / 'no_exchange', 4); ok(plain)
    positions = lambda d: [l for f in named(d) for l in f.read_text().splitlines() if l.startswith('rng/position')]
    if not a.h5tool and positions(plain) == positions(TMP / 'exchange_whole'):
        bad.append('exchange: no stream drew for an exchange')
    return bad

if a.sets:
    TESTS = [(f'split_{n}', lambda n=n: split(n, SETUPS[n])) for n in ('sequential', 'sequential_ltau0', 'su2')]
    if a.sets == 'tempering': TESTS.append(('exchange', t_exchange))
    TESTS.append(('refused_langevin', lambda: refused('refused_langevin', *REFUSED['langevin'])))
elif a.device:
    TESTS = [('queued', t_queued)]
    TESTS += [(f'split_{n}', lambda n=n: split(n, *DEVICE[n])) for n in DEVICE]
    TESTS += [(f'refused_{n}', lambda n=n: refused(f'refused_{n}', DEVICE_REFUSED[n], 'Philox')) for n in DEVICE_REFUSED]
else:
    TESTS = [('fresh_blocks', t_fresh_blocks), ('import', t_import), ('conflict', t_conflict), ('queued', t_queued)]
    TESTS += [(f'split_{n}', lambda n=n: split(n, *SECOND[n])) for n in SECOND]
if not a.device and not a.sets:
    TESTS += [(f'split_{n}', splits(n)) for n in SETUPS]
    TESTS += [(f'refused_{n}', lambda n=n: refused(f'refused_{n}', *REFUSED[n])) for n in REFUSED]

failures = []
for name, test in TESTS:
    if a.only and name not in a.only: continue
    try: bad = test()
    except (Failed, OSError, KeyError, IndexError, ValueError, sp.TimeoutExpired) as e: bad = [f'{name}: {type(e).__name__}: {e}']
    print(('ok   ' if not bad else 'FAIL ') + name, flush=True)
    failures += bad
for f in failures: print('  ' + f)
if failures: sys.exit(f'FAIL: restart philox ({len(failures)} problems), kept in {TMP}')
if not a.keep: shutil.rmtree(TMP)
print('PASS: restart philox')
