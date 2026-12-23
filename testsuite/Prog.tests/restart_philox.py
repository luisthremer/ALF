#!/usr/bin/env python3
"""#373: whole ALF.out runs with rng = "philox".
usage: restart_philox.py <ALF.out> <restart-seed> <out_to_in.sh> [--mpiexec "<launcher and flags>"] [--h5tool P] [--only NAME ...]
A split run (2 bins, restart, 2 bins) must end in the same set as 4 bins at once: fields, key, counter,
spare Gaussian, position, caches and counts; and write the same measurements."""
import argparse, copy, math, os, re, shutil, struct, subprocess as sp, sys, tempfile
from pathlib import Path
import h5mini
import proc_run
import philox_reference

ap = argparse.ArgumentParser()
ap.add_argument('exe'); ap.add_argument('seed_tool'); ap.add_argument('out_to_in'); ap.add_argument('--mpiexec')
ap.add_argument('--h5tool'); ap.add_argument('--only', nargs='*'); ap.add_argument('--keep')
ap.add_argument('--device', action='store_true', help='test the device path and its refusals')
ap.add_argument('--host-target', '--individual', action='store_true', help='full individual-walker suite')
ap.add_argument('--expect-backend', help='require this backend in active runs')
ap.add_argument('--backend-refusal', action='store_true', help='backend excludes Philox in this build')
ap.add_argument('--trace', help='debug driver with raw-word tracing')
ap.add_argument('--no-groups', action='store_true', help='LOG and STAB3 builds have no resident groups')
ap.add_argument('--sets', choices=('tempering', 'parallel_params'), help='that build: parameter sets Temp_0, Temp_1')
a = ap.parse_args()
EXE, SEED_TOOL, OUT_TO_IN = (os.path.abspath(p) for p in (a.exe, a.seed_tool, a.out_to_in))
NP = 2 if a.mpiexec else 1
FOLDERS = ['.']
RANKS_PER_SET = 2 if a.sets == 'parallel_params' else 1
if a.sets:
    FOLDERS = ['Temp_0', 'Temp_1']
    NP = len(FOLDERS) * RANKS_PER_SET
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
    def __init__(self, qmc=SEQUENTIAL, var='', continuous=False, model='', accel='', ham='', exchange=0, odd=False):
        self.qmc, self.var, self.continuous, self.model, self.accel, self.ham = qmc, var, continuous, model, accel, ham
        self.exchange = exchange    # N_exchange_steps (tempering)
        self.odd = odd              # 27 sites and 9 time slices: an odd number of fields, so a Gaussian is left over

    def write(self, d, bins, couplings=(4.0, 4.5), hopping=1.0, sweeps=4):
        d.mkdir(exist_ok=True)
        lines = self.rng + self.accel
        if self.odd: sweeps = 3    # 3 x 243 Gaussians in a bin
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
ham_T = {hopping}, ham_U = 4.0, Mz = .true., Continuous = {'.true.' if self.continuous else '.false.'}{self.ham}
/
&VAR_QMC
Accel_file = 'acceleration', Nwrap = 5, NSweep = {sweeps}, NBin = {bins}, {self.qmc}
{self.var}
/
"""
        if self.odd: text = text.replace("'N_leg_ladder', Model = 'Hubbard', L1 = 4, L2 = 1", "'Kagome', Model = 'Hubbard', L1 = 3, L2 = 3").replace(
            'Beta = 1.0', 'Beta = 0.9')
        folders = [f'Temp_{i}' for i in range(len(couplings))] if a.sets else FOLDERS
        for i, folder in enumerate(folders):
            (d / folder).mkdir(exist_ok=True)
            if a.sets:    # the sets differ in U, so that an exchange is a real decision
                text_i = text.replace('ham_U = 4.0', f'ham_U = {couplings[i]}') + (
                    f'&VAR_TEMP\nN_exchange_steps = {self.exchange}, N_Tempering_frequency = 1, '
                    f'mpi_per_parameter_set = {RANKS_PER_SET}\n/\n')
            else: text_i = text
            (d / folder / 'parameters').write_text(text_i)
            (d / folder / 'acceleration').write_text(f'&ACCEL\n{lines}/\n')
            if folder == 'Temp_0':
                (d / 'parameters').write_text(text_i)
                (d / 'acceleration').write_text(f'&ACCEL\n{lines}/\n')
        (d / 'seeds').write_text(''.join(f'{s}\n' for s in SEEDS))
        return d

class Model(Setup):
    """Another Hamiltonian, or other options, on the parameters file that ships with ALF."""
    def __init__(self, **fields):
        super().__init__()
        self.fields = fields

    def write(self, d, bins):
        d.mkdir(exist_ok=True)
        text = (Path(OUT_TO_IN).parent / 'parameters').read_text()
        values = dict(Accel_file='"acceleration"', Beta='1.0d0', NSweep=4, NBin=bins, Nwrap=5, L1=4, L2=4, **self.fields)
        for name, value in values.items():
            if isinstance(value, bool): value = '.true.' if value else '.false.'
            text, n = re.subn(rf'(?im)^([ \t]*{name}[ \t]*=)[^!\n]*', lambda m: f'{m[1]} {value} ', text)
            if not n: raise Failed(f'{name} is not in the parameters file')
        (d / 'parameters').write_text(text)
        (d / 'acceleration').write_text(f'&ACCEL\n{self.rng}{self.accel}/\n')
        (d / 'seeds').write_text(''.join(f'{s}\n' for s in SEEDS))
        return d

def run(d, timeout=120, exe=EXE, ranks=NP):
    launch = a.mpiexec.split() + ['-n', str(ranks)] if a.mpiexec else []
    return proc_run.run([exe], d, timeout, launcher=launch)

def ok(d, ranks=NP):
    rc, out = run(d, ranks=ranks)
    if rc != 0: raise Failed(f'{d.name}: rc={rc}: {out[:450]} ... {out[-300:]}')
    info = (d / FOLDERS[-1] / 'info').read_text() if (d / FOLDERS[-1] / 'info').exists() else ''
    if 'effective=philox' not in info: raise Failed(f'{d.name}: info does not say effective=philox')
    if 'gpu_resident = .true.' in (d / FOLDERS[-1] / 'acceleration').read_text() and 'resident groups' not in info:
        raise Failed(f'{d.name}: the resident path did not run')
    return out

def shift(d):
    p = sp.run(['bash', OUT_TO_IN], cwd=d, capture_output=True, text=True, timeout=60)
    if p.returncode: raise Failed(f'{d.name}: out_to_in rc={p.returncode}: {p.stdout}{p.stderr}'[-700:])

def manifest(d, name='confout.manifest'):
    lines = (d / name).read_text().splitlines()
    if lines[0] != 'ALF-restart-manifest 1' or lines[-1] != 'end': raise Failed(f'{d.name}: manifest is not complete')
    return [dict(zip('tag group id g folder suffix length digest bins sweeps equal tau'.split(), l.split())) for l in lines[1:-1]]

def named(d, name='confout.manifest'):
    return [d / o['folder'] / f"confout_{o['id']}.g{o['g']}{'.h5' if o['suffix'] == 'h5' else ''}" for o in manifest(d, name)]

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

def split(name, setup, second=None, half=2):
    """2 half bins at once against half + half; second: the setup of the second half, if it differs."""
    whole = setup.write(TMP / f'{name}_whole', 2 * half); ok(whole)
    part = setup.write(TMP / f'{name}_split', half); ok(part)
    if second is not None: second.write(part, half)
    ok(part)
    if 'input=v2' not in (part / FOLDERS[-1] / 'info').read_text(): return [f'{name}: the second half did not read a set']
    if a.device and a.sets:
        require_path(whole)
        require_path(part)
    if name == 'type_4' and not all(any(read_field(f, 1)) for f in named(whole)):
        return ['type_4: missing imaginary field displacements']
    return compare(part, whole, name)

def snapshot(d): return sorted((str(f.relative_to(d)), f.read_bytes()) for f in d.rglob('*')
                               if f.is_file() and f.name not in ('info', 'info_git'))

# out_to_in.sh and out_to_in_temper.sh of ddd7fa9a, as run folders still hold them: they know plain checkpoints only.
OLD_MOVE = """  if [ -e confout_0.h5 ]; then
    for file_out in confout_+([0-9]).h5; do mv "$file_out" "${file_out/out/in}"; done
  elif [ -e confout_0 ]; then
    for file_out in confout_+([0-9]); do mv "$file_out" "${file_out/out/in}"; done
  fi
"""
OLD_OUT_TO_IN = 'shopt -s extglob\n' + OLD_MOVE
OLD_OUT_TO_IN_TEMPER = 'shopt -s extglob\nout_to_in()\n{\n' + OLD_MOVE + '}\nfor i in Temp_*; do (cd "$i" && out_to_in); done\n'

def t_before_setup():
    """Neither model setup (Coulomb_Rep) nor the Temp_* directory probes may run before this refusal."""
    d = (Setup() if a.sets else SETUPS['lrc']).write(TMP / 'before_setup', 1)
    ok(d)
    if a.sets:
        for folder in FOLDERS: (d / folder / '.alf_dir_probe').write_text('kept')
    else:
        (d / 'Coulomb_Rep').unlink()
    bad = []
    for case in ('damaged', 'missing', 'changed', 'owners', 'conflict'):
        copy = TMP / f'before_{case}'
        shutil.copytree(d, copy)
        path = named(copy)[-1]
        if case == 'missing': path.unlink()
        if case == 'changed': path.write_bytes(path.read_bytes() + b'x')
        if case in ('damaged', 'owners'):
            m = copy / 'confout.manifest'
            lines = m.read_text().splitlines()
            m.write_text('' if case == 'damaged' else '\n'.join(lines[:-1] + lines[-2:]) + '\n')
        if case == 'conflict':
            for acc in copy.rglob('acceleration'): acc.write_text('&ACCEL\nrng = "fortran"\n/\n')
        before = snapshot(copy)
        rc, out = run(copy)
        if rc in (0, None) or 'confout.manifest' not in out: bad.append(f'{case} before setup: rc={rc}: {out[-500:]}')
        if snapshot(copy) != before: bad.append(f'{case}: setup wrote files before refusing the published set')
    for f in measurements(d): (d / f).unlink()
    for path in d.rglob('parameters'):
        path.write_text(path.read_text().replace('&VAR_QMC', '&VAR_QMC\nRestart_import_configuration = .true.'))
    before = snapshot(d)
    rc, out = run(d)
    if rc in (0, None) or 'repeat the random numbers' not in out or snapshot(d) != before:
        bad.append(f'repeated seed: expected refusal without side effects: rc={rc}: {out[-300:]}')
    return bad

def t_old_script():
    """Both scripts leave the set untouched. Explicit and default RNG choices continue it."""
    d = Setup().write(TMP / 'old_script', 1); ok(d)
    before = snapshot(d)
    p = sp.run(['bash', '-c', OLD_OUT_TO_IN_TEMPER if a.sets else OLD_OUT_TO_IN],
               cwd=d, capture_output=True, text=True, timeout=60)
    if p.returncode or snapshot(d) != before: return [f'old script: rc={p.returncode} {p.stderr[-300:]}']
    before = snapshot(d)
    shift(d)
    if snapshot(d) != before: return ['script changed a restart set']
    for rng in ('philox', 'auto'):
        setup = Setup()
        setup.rng = f'rng = "{rng}"\n'
        setup.write(d, 1)
        ok(d)
    whole = Setup().write(TMP / 'old_script_whole', 3); ok(whole)
    return compare(d, whole, 'old script')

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

def read_field(path, component=0):
    """The field values of a set record, in the order of the file: time slice by time slice."""
    if path.suffix == '.h5': return h5mini.values(path, 'configuration')[1][component::2]
    lines = path.read_text().splitlines()
    n = {w[0]: int(w[1]) for w in (l.split() for l in lines) if w and w[0] in ('n_op', 'n_time')}
    start = lines.index('configuration') + 1
    hexes = [l.split()[component] for l in lines[start:start + n['n_op'] * n['n_time']]]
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
HMC = 'Sequential = .false., HMC = .true., Leapfrog_Steps = 2, Delta_t_Langevin_HMC = 0.1'
LANGEVIN = 'Sequential = .false., Langevin = .true., Max_Force = 0.25, Delta_t_Langevin_HMC = 0.1'
MALA = ('Sequential = .true., Global_MALA_moves = .true., N_Global_MALA_sweeps = 1, Delta_t_MALA_global = 0.1, '
        'Max_Force_MALA_global = 1.5')
# Continuous fields: proposals, Gaussian spares, the adaptive step and the force caches must survive the split.
CONTINUOUS = {'langevin': LANGEVIN + ', Ltau = 1', 'langevin_ltau0': LANGEVIN + ', Ltau = 0',
              'hmc': HMC + ', Ltau = 1', 'hmc_ltau0': HMC + ', Ltau = 0', 'mala': MALA + ', Ltau = 1',
              'hmc_mala': HMC + ', Global_MALA_moves = .true., N_Global_MALA_sweeps = 2, Ltau = 1, '
                                'Delta_t_MALA_global = 0.1, Max_Force_MALA_global = 1.5',
              'continuous_sequential': SEQUENTIAL}
SETUPS.update({n: Setup(q, continuous=True) for n, q in CONTINUOUS.items()})
SETUPS['propose_s0'] = Setup(var='Propose_S0 = .true.')
WALKERS = lambda n, g=1: Setup(var=f'N_walkers = {n}', accel=f'walker_group_size = {g}\n' if g > 1 else '')
SETUPS.update({'walkers2': WALKERS(2), 'walkers4': WALKERS(4), 'groups2': WALKERS(4, 2), 'groups4': WALKERS(4, 4)})
# name -> setup of the second half, where it differs: another group width, or the generator taken from the set
SECOND = {'width_2_to_4': (WALKERS(4, 2), WALKERS(4, 4)), 'auto_resume': (Setup(), Setup(accel=''))}
SECOND['auto_resume'][1].rng = ''
SETUPS.update({
    'partial_sequential': Setup('Sequential = .true., Ltau = 0, Nt_sequential_start = 2, Nt_sequential_end = 7'),
    'walkers_global': Setup(var='N_walkers = 2, Global_tau_moves = .true., N_Global_tau = 2, Propose_S0 = .true.'),
    'tv': Model(ham_name='"tV"', Model='"tV"', Ltau=1),
    'kondo': Model(ham_name='"Kondo"', Model='"Kondo"', Lattice_type='"Bilayer_square"', Ltau=1),
    'plain_vanilla': Model(ham_name='"Hubbard_Plain_Vanilla"', Model='"Hubbard_Plain_Vanilla"', Ltau=1),
    'lrc': Model(ham_name='"LRC"', Model='"LRC"', Ltau=0, Global_tau_moves=True),
    'z2_matter': Model(ham_name='"Z2_Matter"', Model='"Z2_Matter"', Ltau=0, Global_tau_moves=True),
})
SEQ_MALA = 'Sequential_MALA = .true., Delta_t_MALA_sequential = 1.0, Max_Force_MALA_sequential = 5.0'
TAU_MALA = ('Global_tau_MALA_moves = .true., N_Global_tau_MALA = 1, '
            'Delta_t_MALA_global_tau = 1.0, Max_Force_MALA_global_tau = 5.0')
SWEEP_MALA = {
    'sequential_mala': SEQ_MALA,
    'global_tau_mala': TAU_MALA,
    'mixed_mala': SEQ_MALA + ', ' + TAU_MALA + ', Nt_sequential_start = 1, Nt_sequential_end = 2',
    'hmc_seq_mala': SEQ_MALA + ', HMC = .true., Leapfrog_Steps = 2, Delta_t_Langevin_HMC = 0.1',
}
SETUPS.update({n: Setup(var=var, continuous=True) for n, var in SWEEP_MALA.items()})
SETUPS['type_4'] = Model(ham_name='"Spin_Peierls"', Model='"Spin_Peierls"', Ltau=0)

def splits(*names):
    return lambda: sum((split(n, SETUPS[n]) for n in names), [])

def imported(d, source, name, seeds, walkers=2):
    """A new folder d that imports the configuration of the set in source; returns its parameters' owner files."""
    setup = WALKERS(walkers)
    setup.write(d, 1)
    edit = (d / 'parameters').read_text().replace('NBin = 1', 'NBin = 1, Restart_import_configuration = .true.')
    (d / 'parameters').write_text(edit)
    (d / 'seeds').write_text(''.join(f'{s}\n' for s in seeds))
    for f, owner in zip(named(source), manifest(source)):
        shutil.copy(f, d / (f"confin_{owner['id']}" + ('.h5' if owner['suffix'] == 'h5' else '')))

def refused_import(d, name):
    before = snapshot(d)
    rc, out = run(d, exe=SEED_TOOL)
    bad = []
    if rc in (0, None) or 'repeat the random numbers' not in out: bad.append(f'import: {name}: rc={rc}: {out[-300:]}')
    if snapshot(d) != before: bad.append(f'import: {name}: the refused run changed files')
    return bad

def t_import(walkers=2):
    """An import takes the fields and nothing else: new streams from seeds, and never the imported ones again (C2)."""
    source = WALKERS(walkers).write(TMP / 'import_source', 2); ok(source)
    fields = [read_field(f) for f in named(source)] if not a.h5tool else None
    shift(source)
    d = TMP / 'import_same'; imported(d, source, 'same', SEEDS, walkers)
    bad = refused_import(d, 'same seeds')
    # walker c reads line n - c: only line 1 is the source's, so the second walker (of the last rank) repeats
    d = TMP / 'import_second'; imported(d, source, 'second', [SEEDS[0]] + [s + 1 for s in SEEDS[1:]], walkers)
    bad += refused_import(d, 'second walker')
    negative = WALKERS(walkers).write(TMP / 'import_negative_source', 1)
    (negative / 'seeds').write_text(''.join(f'{-s}\n' for s in SEEDS)); ok(negative); shift(negative)
    d = TMP / 'import_negative'; imported(d, negative, 'negative', [-s for s in SEEDS], walkers)
    bad += refused_import(d, 'negative seeds')
    d = TMP / 'import_new'; imported(d, source, 'new', [s + 1 for s in SEEDS], walkers)
    rc, out = run(d, exe=SEED_TOOL)
    if rc != 0: raise Failed(f'import: rc={rc}: ' + out[-600:])
    # A published set supersedes the plain input of this import, even if a script runs.
    continued = TMP / 'import_continue'
    shutil.copytree(d, continued)
    for rng in ('philox', 'auto', 'fortran'):
        (continued / 'acceleration').write_text(f'&ACCEL\nrng = "{rng}"\n/\n')
        before = snapshot(continued)
        rc, out = run(continued)
        if (rc in (0, None) or 'Restart_import_configuration=.false.' not in out or 'new folder' not in out
                or snapshot(continued) != before): bad.append(f'import again {rng}: rc={rc} {out[-400:]}')
    clean = TMP / 'import_clean'
    shutil.copytree(d, clean)
    for f in clean.glob('confin_*'): f.unlink()
    for part in (clean, continued):
        setup = WALKERS(walkers)
        setup.rng = 'rng = "auto"\n'
        setup.write(part, 1)
        (part / 'seeds').unlink()
        if part == continued: shift(part)
        ok(part)
    bad += compare(continued, clean, 'after import')
    if a.h5tool: return bad
    if [read_field(f) for f in named(d)] != fields: bad.append('import: other fields than the source')
    for path, owner in zip(named(d), manifest(d)):
        lines = dict(l.split(' ', 1) for l in path.read_text().splitlines() if l.startswith('rng/'))
        if lines['rng/position'] != '0': bad.append(f'import: {path.name} at position {lines["rng/position"]}')
        if [owner[k] for k in ('bins', 'sweeps')] != ['0', '0']: bad.append(f'import: counts {owner}')
    return bad

def t_set_import():
    """Import the same fields via the published names and the plain reader, with changed parameters."""
    d = Setup().write(TMP / 'in_place', 2)
    ok(d)
    m = 'confout.manifest'
    saved = {f: f.read_bytes() for f in named(d)}
    original = (d / m).read_bytes()
    setup = Setup(var='Restart_import_configuration = .true.')
    setup.write(d, 1, hopping=0.75)
    bad = []

    def reject(word):
        before = snapshot(d)
        rc, out = run(d)
        if rc in (0, None) or word not in out or snapshot(d) != before:
            bad.append(f'set import: expected {word}, rc={rc}: {out[-300:]}')

    reject('Restart_import_configuration=.false.')
    for f in measurements(d): (d / f).unlink()
    reject('repeat the random numbers')
    (d / 'seeds').write_text(''.join(f'{seed + 1}\n' for seed in SEEDS))
    last = named(d)[-1]
    last.write_bytes(saved[last] + b'x')
    reject('missing or changed')
    last.write_bytes(saved[last])
    for name in ('confin_0', 'confout_7.h5'):
        path = d / FOLDERS[-1] / name
        path.touch()
        reject(name)
        path.unlink()
    if a.sets == 'parallel_params':
        path = d / FOLDERS[-1] / 'parameters'
        old = path.read_text()
        path.write_text(old.replace('configuration = .true.', 'configuration = .false.'))
        reject('differs between parameter sets')
        path.write_text(old)

    ref = setup.write(TMP / 'via_plain', 1, hopping=0.75)
    shutil.copy(d / 'seeds', ref)
    for f, owner in zip(named(d), manifest(d)):
        shutil.copy(f, ref / owner['folder'] / ('confin_' + owner['id'] + ('.h5' if f.suffix == '.h5' else '')))
    ok(ref)
    ok(d)
    bad += compare(d, ref, 'set import')
    if (d / (m + '.start')).read_bytes() != original or any(f.read_bytes() != b for f, b in saved.items()):
        bad.append('set import lost its source')
    if (d / (m + '.import')).exists() or any(o['g'] != '3' for o in manifest(d)):
        bad.append('set import did not rotate or advance the generation')
    reject('Restart_import_configuration=.false.')
    for part in (ref, d):
        Setup().write(part, 1, hopping=0.75)
        shift(part)
        ok(part)
    return bad + compare(d, ref, 'continued set import')

def t_nwrap_import():
    """Only a continuation compares Nwrap with the identity published by the preceding run."""
    setup = Setup(CONTINUOUS['langevin'], continuous=True)
    d = setup.write(TMP / 'nwrap_import', 1)
    ok(d)
    for f in measurements(d): (d / f).unlink()
    setup.var = 'Restart_import_configuration = .true.'
    setup.write(d, 1)
    for f in d.rglob('parameters'):
        f.write_text(f.read_text().replace('Nwrap = 5', 'Nwrap = 10'))
    (d / 'seeds').write_text(''.join(f'{seed + 1}\n' for seed in SEEDS))
    warning = 'WARNING: restart Nwrap'
    out = ok(d)
    if warning in out or any(warning in (d / folder / 'info').read_text() for folder in FOLDERS):
        return ['Nwrap warning during import']
    setup.var = ''
    setup.write(d, 1)
    ok(d)
    for folder in FOLDERS:
        info = (d / folder / 'info').read_text()
        if [l.strip() for l in info.splitlines() if warning in l] != [warning + ' old=10 new=5']:
            return [f'{folder}: wrong Nwrap warning after import']
    return []

def t_plain_after_set():
    """Switch generators. Either copy of the script can move only the new, plain checkpoints."""
    d = Setup().write(TMP / 'plain_after_set', 2)
    ok(d)
    saved = (d / 'confout.manifest').read_bytes()
    # Keep only generation 2 so a plain import publishing g1 cannot replace its files.
    for f in named(d, 'confout.manifest.previous'): f.unlink()
    (d / 'confout.manifest.previous').unlink()
    for f in measurements(d): (d / f).unlink()
    setup = Setup(var='Restart_import_configuration = .true.')
    setup.rng = 'rng = "fortran"\n'
    setup.write(d, 1)
    rc, out = run(d)
    if rc or (d / 'confout.manifest').exists(): return [f'plain after set: rc={rc}: {out[-400:]}']
    marker = d / 'confout.manifest.import'
    setup.var = ''
    setup.write(d, 1)
    bad = []
    for move in ('old', 'shipped'):
        before = snapshot(d)
        rc, out = run(d)
        if rc in (0, None) or snapshot(d) != before or 'confout.manifest.import' not in out:
            bad.append(f'{move}: accepted stale inputs or started fresh: {out[-300:]}')
        if 'out_to_in' not in out or 'mv confout.manifest.import' in out:
            bad.append(f'{move}: finish out_to_in before offering rollback: {out[-500:]}')
        if move == 'old':
            guard = d / FOLDERS[-1] / 'confout.import.partial'
            guard.touch()
            sp.run(['bash', '-c', OLD_OUT_TO_IN_TEMPER if a.sets else OLD_OUT_TO_IN], check=True, cwd=d, timeout=60)
            before = snapshot(d)
            rc, out = run(d)
            if rc in (0, None) or snapshot(d) != before or 'interrupted' not in out:
                bad.append('old script bypassed the partial checkpoint guard')
            guard.unlink()  # synthetic marker on a known complete output
        else:
            shift(d)
        rc, out = run(d)
        if rc or marker.read_bytes() != saved or (d / 'confout.manifest').exists():
            bad.append(f'{move}: plain continuation failed: {out[-300:]}')
        for folder in FOLDERS:
            if 'input=legacy' not in (d / folder / 'info').read_text(): bad.append(f'{move}: no plain continuation')
    # A later import must never offer the old fields as the source of the plain run.
    shift(d)
    for f in measurements(d): (d / f).unlink()
    setup.var = 'Restart_import_configuration = .true.'
    setup.write(d, 1)
    before = snapshot(d)
    rc, out = run(d)
    if rc in (0, None) or snapshot(d) != before or 'newer plain' not in out or 'mv confout.manifest.import' in out:
        bad.append(f'plain reimport: unsafe choice or advice: {out[-500:]}')

    # A plain-to-Philox import after retiring the old source. Simulate an older
    # executable that did not know about .import by putting it back after publication.
    marker.unlink()
    Setup(var=setup.var).write(d, 1)
    (d / 'seeds').write_text(''.join(f'{seed + 1}\n' for seed in SEEDS))
    ok(d)
    Setup().write(d, 1)
    marker.write_bytes(saved)
    before = snapshot(d)
    rc, out = run(d)
    if rc in (0, None) or snapshot(d) != before or 'plain' not in out or (d / 'confout.manifest.start').exists():
        bad.append(f'ancient .import treated as interrupted rotation: {out[-500:]}')
    for f in d.rglob('confin_*'): f.unlink()
    before = snapshot(d)
    rc, out = run(d)
    if rc in (0, None) or snapshot(d) != before or 'generation' not in out:
        bad.append('a newer .import became the start of an older generation')
    return bad

def t_plain_import():
    """Import actual plain Fortran output into Philox. Restart with the old inputs still present."""
    setup = Setup()
    setup.rng = ''
    source = setup.write(TMP / 'plain_source', 1)
    rc, out = run(source)
    if rc != 0 or 'effective=fortran' not in (source / 'info').read_text() or (source / 'confout.manifest').exists():
        return [f'plain source: rc={rc}: {out[-500:]}']
    shift(source)
    parts = []
    for name, bins in (('part', 1), ('whole', 2)):
        d = Setup(var='Restart_import_configuration = .true.').write(TMP / f'plain_{name}', bins)
        for f in source.glob('confin_*'): shutil.copy(f, d)
        (d / 'seeds').write_text(''.join(f'{s + 1}\n' for s in SEEDS))
        ok(d)
        parts.append(d)
    d, whole = parts
    before = snapshot(d)
    rc, out = run(d)
    if rc in (0, None) or 'Restart_import_configuration=.false.' not in out or 'new folder' not in out or snapshot(d) != before:
        return [f'plain import repeated: rc={rc}: {out[-500:]}']
    setup.write(d, 1)
    (d / 'seeds').unlink()
    shift(d); ok(d)
    return compare(d, whole, 'plain import')

def on_device(test, *folders):
    """A test of the host suite in a device build. Its runs in these folders must have been on the device path."""
    bad = test()
    if not bad:
        for folder in folders: require_path(TMP / folder)
    return bad

def t_device_plain_import():
    """Also the same import on the host variant: same fields, streams and counts."""
    bad = on_device(t_plain_import, 'plain_part', 'plain_whole')
    if bad: return bad
    whole = TMP / 'plain_whole'
    host = Setup(var='Restart_import_configuration = .true.', accel='gpu_disable = .true.\n').write(TMP / 'plain_host', 2)
    for f in (TMP / 'plain_source').glob('confin_*'): shutil.copy(f, host)
    shutil.copy(whole / 'seeds', host)
    ok(host)
    require_path(host, False)
    return compare(whole, host, 'plain import against host')

def t_redistribute():
    """Four streams keep their identities when the walker count per rank changes."""
    source = WALKERS(2).write(TMP / 'redistribute', 1)
    ok(source)
    whole = WALKERS(2).write(TMP / 'redistribute_whole', 2)
    ok(whole)
    want = [content(f) for f in named(whole)]
    bad = []
    for ranks in (1, 3, 4):
        d = TMP / f'ranks_{ranks}'
        shutil.copytree(source, d)
        WALKERS(4 // ranks).write(d, 1)
        (d / 'seeds').unlink()
        if ranks == 3:
            before = snapshot(d)
            rc, out = run(d, ranks=ranks)
            if rc in (0, None) or 'exactly the walkers' not in out or snapshot(d) != before: bad.append('accepted three walkers')
        else:
            ok(d, ranks=ranks)
            if [content(f) for f in named(d)] != want: bad.append(f'redistribution to {ranks} ranks changed walker state')
    return bad

def t_queued():
    """A draw handed out to a device window and not yet used stops the publication."""
    d = Setup().write(TMP / 'queued', 1)
    launch = a.mpiexec.split() + ['-n', str(NP)] if a.mpiexec else []
    rc, out = proc_run.run([SEED_TOOL, 'queued'], d, 120, launcher=launch)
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
PLAIN, UPDATES = 'plain sequential sweeps', 'continuous fields or updates in GPU builds'
NO_SWEEP = 'to measure a bin' if a.host_target else PLAIN
# Exercise the proposal limit independently of the serial-only resident schedule.
REFUSAL_WIDTH = 1 if a.mpiexec else 2
DEVICE_REFUSED = {
    'propose_s0': (Setup(var='Propose_S0 = .true.'), PLAIN),
    'non_sequential': (Setup('Sequential = .false., Ltau = 0'), NO_SWEEP),
    'projector': (device(REFUSAL_WIDTH, model='Projector = .true., Theta = 0.5, '), PLAIN),
    'global_tau': (device(REFUSAL_WIDTH, var='N_walkers = 4, Global_tau_moves = .true., N_Global_tau = 2'), PLAIN),
    'global_moves': (device(REFUSAL_WIDTH, var='N_walkers = 4, Global_moves = .true., N_Global = 2'), PLAIN),
    'type_4': (SETUPS['type_4'], 'fields of type 4'),
    'continuous': (device(2, continuous=True), UPDATES),
    'hmc': (Setup(HMC + ', Ltau = 1', continuous=True), UPDATES),
    'host_langevin': (Setup(LANGEVIN + ', Ltau = 1', continuous=True, accel='gpu_disable = .true.\n'), UPDATES),
}

def t_individual(scheme):
    """Individual walkers keep their host streams in all three storage builds."""
    name = f'individual_{scheme}'
    accel = f'Sequential_scheme = "{scheme}"\nN_delay = 2\n'
    bad = split(name, Setup(accel=accel))
    whole = TMP / f'{name}_whole'
    for d, starts in ((whole, 1), (TMP / f'{name}_split', 2)):
        info = (d / 'info').read_text()
        if info.count(f'GPU {scheme} update:') != starts or info.count('GPU update path: ACTIVE') != starts:
            bad.append(f'{d.name}: expected {starts} starts of the {scheme} device variant')
    host = Setup(accel=accel + 'gpu_disable = .true.\n').write(TMP / f'{name}_host', 4)
    ok(host)
    if 'GPU path (gpu_state): INACTIVE' not in (host / 'info').read_text():
        bad.append(f'{name}: host variant did not run')
    return bad + compare(whole, host, f'{name} against host')

def t_spare():
    """A Gaussian spare left at the checkpoint is used by the continuation, not lost or drawn again."""
    bad, left = [], 0
    for n in ('langevin', 'hmc'):
        name = f'spare_{n}'
        bad += split(name, Setup(CONTINUOUS[n], continuous=True, odd=True), half=1)
        for path in named(TMP / f'{name}_split', 'confout.manifest.start'):
            if a.h5tool: left += h5mini.values(path, 'rng/has_spare')[1][0]
            else: left += 'rng/has_spare 1' in path.read_text()
    if not left: bad.append('spare: no checkpoint held a spare, the test tests nothing')
    return bad

def stream_state(path):
    """The owner key, raw cursor and scalar draw count of one published stream."""
    if path.suffix == '.h5':
        def values(name): return tuple(h5mini.values(path, 'rng/' + name)[1])
    else:
        lines = dict(l.split(' ', 1) for l in path.read_text().splitlines() if l.startswith('rng/'))
        def values(name): return tuple(map(int, lines['rng/' + name].split()))
    return values('key'), values('counter'), values('p')[0], values('position')[0]

def check_draws(d):
    """The debug driver writes (position, raw words) before converting each uniform or Gaussian pair."""
    records = manifest(d)
    events = {}
    for owner, path in zip(records, named(d)):
        group, index = int(owner['group']), int(owner['id'])
        key, start = philox_reference.fresh(SEEDS[len(records) - 1 - index], group, index)
        raw, steps = [], []
        for row in (d / f'draws.{group}.{index}').read_text().splitlines():
            pos, *words = map(int, row.split())
            if pos * 2 != len(raw) or len(words) not in (2, 4):
                raise Failed(f'{path.name}: unexpected draw at {pos}')
            raw.extend(words)
            steps.append(len(words))
        expected, counter, p = philox_reference.take_words(key, start, 0, len(raw))
        if not raw or tuple(raw) != expected or stream_state(path) != (key, counter, p, len(raw) // 2):
            raise Failed(f'{path.name}: words or cursor differ from the independent Philox reference')
        events[index] = steps
    decisions = {f.name: [tuple(map(int, row.split()[:2])) for row in f.read_text().splitlines()]
                 for f in d.glob('replay_decisions*.txt')}
    if len(decisions) != len(records): raise Failed(f'{d.name}: missing decision records')
    return events, decisions

def trace_pair(name, setup):
    # The per-vertex device variant exposes natural decisions to the replay recorder.
    traces = []
    for side in ('host', 'device'):
        probe = copy.copy(setup)
        probe.accel += 'gpu_disable = .true.\n' if side == 'host' else 'allow_experimental = .true.\ngpu_vxb = .false.\n'
        if isinstance(probe, Model): probe.fields = dict(probe.fields, Debug_file='"debug"')
        else: probe.var += '\nDebug_file = "debug"'
        d = probe.write(TMP / f'{name}_trace_{side}', 1)
        (d / 'debug').write_text('&DEBUG\nreplay = "record"\n/\n')
        rc, out = run(d, exe=a.trace)
        if rc != 0: raise Failed(f'{d.name}: rc={rc}: {out[-600:]}')
        require_path(d, side == 'device')
        events, decisions = check_draws(d)
        if 'Langevin = .true.' not in setup.qmc and not all(decisions.values()):
            raise Failed(f'{name}: empty decision log')
        for flag, site in (('Sequential_MALA', 2), ('Global_tau_MALA_moves', 3)):
            if flag not in probe.var: continue
            outcomes = {bit for rows in decisions.values() for kind, bit in rows if kind == site}
            if outcomes != {0, 1}: raise Failed(f'{name}: missing acceptance or rejection at {flag}')
        traces.append((events, decisions))
    if traces[0] != traces[1]: raise Failed(f'{name}: raw draw order or natural decisions differ')

def require_path(d, active=True):
    for folder in FOLDERS:
        marker = 'GPU path (gpu_state): ' + ('ACTIVE' if active else 'INACTIVE')
        info = (d / folder / 'info').read_text()
        if marker not in info: raise Failed(f'{d.name}/{folder}: expected {marker}')
        if active and a.expect_backend and f'GPU build: backend {a.expect_backend}' not in info:
            raise Failed(f'{d.name}/{folder}: expected {a.expect_backend}')

def compare_dynamics(device_run, host_run, name):
    """Forces on different variants round differently. Compare the full RNG state, schedule and bins.
    The separate same-variant split check includes every field, force, determinant and adaptive step bit."""
    def state(folder):
        result = []
        for o, f in zip(manifest(folder), named(folder)):
            meta = tuple(o[k] for k in ('group', 'id', 'bins', 'sweeps', 'equal', 'tau'))
            if f.suffix == '.h5':
                stream = sorted((k, v) for k, v in h5mini.dump(f).items() if k.startswith('/rng/'))
            else:
                stream = [line for line in f.read_text().splitlines() if line.startswith('rng/')]
            if not stream: raise Failed(f'{name}: missing stream')
            result.append((meta, stream))
        return result
    bad = []
    if state(device_run) != state(host_run): bad.append(f'{name}: streams or counts differ from host')
    if not same_measurements(measurements(device_run), measurements(host_run)):
        bad.append(f'{name}: measurements differ from host')
    return bad

def individual(name, setup):
    """Require actual device execution, exact restart and agreement with a separate host run."""
    bad = split(name, setup)
    whole = TMP / f'{name}_whole'
    require_path(whole)
    require_path(TMP / f'{name}_split')
    host = copy.copy(setup)
    host.accel += 'gpu_disable = .true.\n'
    baseline = host.write(TMP / f'{name}_host', 4)
    ok(baseline)
    require_path(baseline, False)
    if a.trace: trace_pair(name, setup)
    for flag, label in (('Sequential_MALA', 'sequential MALA sweeps'), ('Global_tau_MALA_moves', 'global tau MALA sweeps')):
        if flag in setup.var and label not in (whole / 'info').read_text():
            bad.append(f'{name}: host variant missing from coverage for {flag}')
    if setup.continuous and name != 'continuous_sequential':
        return bad + compare_dynamics(whole, baseline, name)
    return bad + compare(whole, baseline, f'{name} against host')

def t_strict_mala(name):
    """A device mirror does not turn a MALA host sweep into a device variant."""
    setup = copy.copy(SETUPS[name])
    setup.accel += 'coverage_strict = .true.\n'
    d = setup.write(TMP / f'strict_{name}', 1)
    rc, out = run(d)
    if rc in (0, None) or 'this run would use host variants' not in out or list(d.glob('confout*')):
        return [f'{name}: missing strict coverage refusal or checkpoint published, rc={rc}: {out[-450:]}']
    return []

def t_device_redistribute():
    """Two ranks with two walkers resume on one rank. IDs must keep their original streams."""
    whole = WALKERS(2).write(TMP / 'ranks_whole', 4); ok(whole)
    part = WALKERS(2).write(TMP / 'ranks_split', 2); ok(part)
    WALKERS(4).write(part, 2)
    (part / 'seeds').unlink()
    ok(part, ranks=1)
    require_path(part)
    return compare(part, whole, 'redistribute')

def t_exchange_draws():
    """Four sets distinguish both neighbours. An empty local range leaves only exchange draws after setup."""
    couplings = (1, 2, 4, 8)
    # ALF honours the range only with Global_tau_moves enabled. Keep measurements, with zero local or global moves.
    setup = Setup('Sequential = .true., Ltau = 0, Global_tau_moves = .true., N_Global_tau = 0',
                  var='Nt_sequential_start = 2, Nt_sequential_end = 1', exchange=1)
    d = setup.write(TMP / 'exchange_draws', 1, couplings=couplings, hopping=0.0, sweeps=1)

    # At zero hopping the two spin determinants factor by site. All initial fields are +/-1,
    # so the HS prefactors cancel and (1 + exp(x)) (1 + exp(-x)) = 2 + 2 cosh(x).
    def weight(group, fields):
        scale = math.sqrt(0.1 * couplings[group] * (3 - math.sqrt(6)))
        return math.prod(2 + 2 * math.cosh(scale * sum(fields[i::4])) for i in range(4))

    def reference(group, count):
        key, start = philox_reference.fresh(SEEDS[3 - group], group, 0)
        words, counter, p = philox_reference.take_words(key, start, 0, 2 * count)
        return [philox_reference.uniform(x, y) for x, y in zip(words[::2], words[1::2])], (key, counter, p, count)

    # Four sites x ten slices. Only the configurations move, each stream stays with its group.
    fields = [[-1 if u > 0.5 else 1 for u in reference(g, 40)[0]] for g in range(4)]
    bad = []
    for step in range(1, 5):
        ok(d, ranks=4)
        # Rank 0 chooses the direction, the odd member of each pair tests acceptance.
        draws, expected = zip(*(reference(g, 40 if g == 2 else 40 + step) for g in range(4)))
        direction = -1 if draws[0][-1] > 0.5 else 1
        for i in (0, 2):
            j = (i + direction) % 4
            ratio = (weight(i, fields[j]) * weight(j, fields[i])) / (weight(i, fields[i]) * weight(j, fields[j]))
            if ratio > draws[j][-1]:
                fields[i], fields[j] = fields[j], fields[i]
        records = {int(o['group']): path for o, path in zip(manifest(d), named(d))}
        if set(records) != set(range(4)): return [f'exchange {step}: groups {sorted(records)}']
        for g, path in records.items():
            state = stream_state(path)
            if state != expected[g]:
                bad.append(f'exchange {step}, group {g}: stream {state}, expected {expected[g]}')
            if read_field(path) != fields[g]:
                bad.append(f'exchange {step}, group {g}: wrong fields after partner and acceptance draws')
    return bad

def t_exchange():
    """Exchange steps draw from the walkers' streams and survive a split run."""
    bad = split('exchange', Setup(exchange=6))
    plain = Setup().write(TMP / 'no_exchange', 4); ok(plain)
    # One rank per set, one partner and one acceptance draw on different ranks per exchange.
    def positions(d): return [stream_state(f)[-1] for f in named(d)]
    extra = [x - y for x, y in zip(positions(TMP / 'exchange_whole'), positions(plain))]
    if extra != [4 * 4 * 6] * 2: bad.append(f'exchange: extra draws {extra}, expected 96 on each rank')
    return bad

def t_nwrap(name):
    """Continue the same set twice. Theta/Dtau=5 puts the two Tau_p calls on opposite sides of the change."""
    setup = Setup(exchange=2) if a.sets == 'tempering' else SETUPS[name]
    d = setup.write(TMP / ('nwrap_' + name), 1, sweeps=1)
    ok(d)
    fixed = TMP / ('fixed_' + name)
    shutil.copytree(d, fixed)
    ok(fixed)
    whole = setup.write(TMP / ('whole_' + name), 2, sweeps=1)
    ok(whole)
    bad = compare(fixed, whole, name)
    # Tempering broadcasts VAR_QMC from the root file. PP reads one file per group.
    pp = a.sets == 'parallel_params'
    f = d / ('Temp_1' if pp else '.') / 'parameters'
    f.write_text(f.read_text().replace('Nwrap = 5', 'Nwrap = 10'))
    ok(d)
    for folder in FOLDERS:
        changed = not pp or folder == 'Temp_1'
        for path, warn in ((fixed, False), (d, changed)):
            info = (path / folder / 'info').read_text()
            warnings = [l.strip() for l in info.splitlines() if 'WARNING: restart Nwrap' in l]
            if warnings != (['WARNING: restart Nwrap old=5 new=10'] if warn else []):
                bad.append(f'{path.name}/{folder}: wrong Nwrap warnings {warnings}')
            if 'input=v2' not in info: bad.append(f'{path.name}/{folder}: did not continue the set')

    def stream(path):
        if a.h5tool: return [(k, v) for k, v in content(path) if k.startswith('/rng/')]
        return [l for l in content(path) if l.startswith('rng/')]

    counts = lambda path: [[o[k] for k in ('group', 'id', 'bins', 'sweeps', 'equal', 'tau')] for o in manifest(path)]
    if counts(d) != counts(fixed) or any(o['bins'] != '2' for o in manifest(d)):
        bad.append(f'{name}: wrong counts')
    if name == 'projector' and any(o['tau'] != '2' for o in manifest(d)):
        bad.append('projector: missing Tau_p measurement')
    for x, y in zip(named(d), named(fixed)):
        expected = stream(y)
        if not expected or stream(x) != expected: bad.append(f'{name}/{x.name}: stream changed')
        got, want = read_field(x), read_field(y)
        # One sweep on four sites. Allow the ADR 0009 production round-off bound for recomputed forces.
        tol = 1.e-14 if setup.continuous else 0.
        if not want or len(got) != len(want) or not all(abs(u-v) <= tol * max(1., abs(v)) for u, v in zip(got, want)):
            bad.append(f'{name}/{x.name}: wrong fields after continuation')
    return bad

def t_nwrap_refused():
    """A second difference on either side of q:nwrap, or different saved intervals within one group."""
    setup = SETUPS['walkers2']
    source = setup.write(TMP / 'old_wrap', 1)
    ok(source)
    donor = setup.write(TMP / 'new_wrap', 1)
    f = donor / 'parameters'
    f.write_text(f.read_text().replace('Nwrap = 5', 'Nwrap = 10'))
    ok(donor)
    bad = []
    for case in ('model', 'update', 'mixed', 'mixed_ranks'):
        if case == 'mixed_ranks' and not a.mpiexec: continue
        d = TMP / ('nwrap_and_' + case)
        shutil.copytree(source, d)
        if case.startswith('mixed'):
            # Replace one walker or a whole rank, including each file's valid manifest line.
            n = 2 if case == 'mixed_ranks' else 1
            for path in named(donor)[-n:]: shutil.copy(path, d)
            m = d / 'confout.manifest'
            lines = m.read_text().splitlines()
            lines[-n-1:-1] = (donor / m.name).read_text().splitlines()[-n-1:-1]
            m.write_text('\n'.join(lines) + '\n')
        else:
            text = f.read_text()
            if case == 'model': text = text.replace('ham_U = 4.0', 'ham_U = 5.0')
            else: text = text.replace('Ltau = 1', 'Ltau = 1, Propose_S0 = .true.')
            (d / 'parameters').write_text(text)
        before = snapshot(d)
        rc, out = run(d)
        if rc in (0, None) or 'damaged, or written by another model, update scheme, build or walker' not in out:
            bad.append(f'{case}: expected the model refusal, rc={rc}: {out[-500:]}')
        if snapshot(d) != before or 'WARNING: restart Nwrap' in (d / 'info').read_text():
            bad.append(f'{case}: files changed or unexpected warning')
    return bad

if a.sets:
    TESTS = [(f'split_{n}', lambda n=n: split(n, SETUPS[n]))
             for n in ('sequential', 'sequential_ltau0', 'su2', 'langevin', 'hmc', 'mala')]
    if a.sets == 'tempering':
        TESTS.append(('exchange', t_exchange))
        TESTS.append(('exchange_draws', t_exchange_draws))
    TESTS += [(f'split_{n}', splits(n)) for n in SWEEP_MALA]
elif a.backend_refusal:
    TESTS = [('refused_backend_' + name, lambda name=name, accel=accel:
              refused(name, Setup(accel=accel), 'Philox is not tested with this GPU backend'))
             for name, accel in (('active', ''), ('disabled', 'gpu_disable = .true.\n'),
                                 ('experimental', 'allow_experimental = .true.\n'))]
elif a.device and a.mpiexec and not a.host_target:
    TESTS = [('refused_mpi', lambda: refused('refused_mpi', Setup(), 'Philox on the device path is tested in serial builds only'))]
elif a.device:
    TESTS = [('queued', t_queued)]
    if not a.host_target:
        TESTS += [(f'refused_{n}', lambda n=n: refused(n, SETUPS[n], 'sequential or global-tau MALA'))
                  for n in SWEEP_MALA]
    TESTS += [(f'individual_{s}', lambda s=s: t_individual(s)) for s in ('delayed', 'submatrix')]
    TESTS += [(f'split_{n}', lambda n=n: split(n, *DEVICE[n])) for n in DEVICE
              if not ((a.no_groups or a.mpiexec) and any(s is not None and 'gpu_resident' in s.accel for s in DEVICE[n]))]
    TESTS += [(f'refused_{n}', lambda n=n: refused(f'refused_{n}', *DEVICE_REFUSED[n])) for n in DEVICE_REFUSED
              if not (a.host_target and n in ('propose_s0', 'projector', 'global_tau', 'global_moves', 'hmc', 'host_langevin', 'type_4'))]
else:
    TESTS = [('fresh_blocks', t_fresh_blocks), ('import', t_import), ('conflict', t_conflict), ('queued', t_queued)]
    TESTS += [(f'split_{n}', lambda n=n: split(n, *SECOND[n])) for n in SECOND]
    TESTS += [('spare', t_spare), ('plain_import', t_plain_import)]
    if a.mpiexec: TESTS.append(('redistribute', t_redistribute))
if a.device and a.host_target and not a.sets:
    SETUPS['hmc_sequential'] = Setup(HMC.replace('Sequential = .false.', 'Sequential = .true.') + ', Ltau = 1', continuous=True)
    SETUPS['hmc_global'] = Setup(HMC + ', Ltau = 1', var='Global_moves = .true., N_Global = 2', continuous=True)
    SETUPS['mala_only'] = Setup(MALA.replace('Sequential = .true.', 'Sequential = .false.') + ', Ltau = 1', continuous=True)
    for n in ('hmc', 'langevin'):
        SETUPS['projector_' + n] = Setup(CONTINUOUS[n], continuous=True, model='Projector = .true., Theta = 0.5, ')
    for n in ('sequential', 'su2', 'walkers2', 'type_4', 'projector', 'propose_s0', 'global_tau', 'global_moves', 'walkers_global',
              *CONTINUOUS, *SWEEP_MALA, 'hmc_sequential', 'hmc_global', 'mala_only', 'projector_hmc', 'projector_langevin'):
        TESTS.append((f'compare_{n}', lambda n=n: individual(n, SETUPS[n])))
    TESTS += [(f'strict_{n}', lambda n=n: t_strict_mala(n)) for n in ('sequential_mala', 'global_tau_mala')]
    TESTS += [('spare', t_spare), ('split_host_langevin', lambda: split('host_langevin', DEVICE_REFUSED['host_langevin'][0]))]
    if not a.mpiexec:
        for n in ('projector', 'global_tau', 'global_moves'):
            TESTS.append((f'refused_resident_{n}', lambda n=n: refused(f'resident_{n}', *DEVICE_REFUSED[n])))
    TESTS.append(('refused_global_only', lambda: refused('global_only',
                  Setup('Sequential = .false., Ltau = 0, Global_moves = .true., N_Global = 2'), NO_SWEEP)))
    if a.mpiexec:
        TESTS += [('redistribute', t_device_redistribute),
                  ('refused_resident_mpi', lambda: refused('resident_mpi', device(2), 'requires a serial build'))]
if not a.device: TESTS += [('old_script', t_old_script), ('before_setup', t_before_setup),
                           ('set_import', t_set_import), ('nwrap_import', t_nwrap_import),
                           ('plain_after_set', t_plain_after_set)]
if not a.device and not a.sets:
    TESTS += [(f'split_{n}', splits(n)) for n in SETUPS]

if not a.backend_refusal and not (a.device and a.mpiexec):
    TESTS.append(('nwrap_sequential', lambda: t_nwrap('sequential')))
    if not a.device and not a.sets:
        TESTS += [('nwrap_' + n, lambda n=n: t_nwrap(n)) for n in
                  ('walkers2', 'projector', 'global_moves', 'global_tau', 'langevin', 'hmc', 'mala', 'hmc_mala')]
        TESTS.append(('nwrap_refused', t_nwrap_refused))

# Individual walkers, one per rank. Only with --only, so that the lists of the registered tests do not change.
if a.only and a.device and a.host_target and not a.sets and not a.backend_refusal:
    TESTS += [('import', lambda: on_device(lambda: t_import(1), 'import_source', 'import_clean', 'import_continue')),
              ('plain_import', t_device_plain_import),
              ('set_import', lambda: on_device(t_set_import, 'in_place', 'via_plain'))]
    if a.mpiexec:
        TESTS.append(('nwrap_sequential', lambda: on_device(lambda: t_nwrap('sequential'),
                      'nwrap_sequential', 'fixed_sequential', 'whole_sequential')))

if a.only is not None:
    missing = set(a.only) - {name for name, _ in TESTS}
    if not a.only or missing: ap.error(f'empty or unknown test selection {sorted(missing)}')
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
