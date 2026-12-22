#!/usr/bin/env python3
"""B11 commits 2 and 3: legacy restart preflight, continuation without seeds, adaptive step history.
usage: restart_preflight.py <ALF.out> [--mpiexec <mpiexec>] [--only NAME ...]   (MPI ALF.out with --mpiexec)
With --tempering <Start_Tempering dir> (TEMPERING build) the tempering cases run instead.
A refused start must: exit non-zero in time, print 'restart inventory:' and the owner or file, add or change
nothing but info files, and leave no RUNNING. Exit code 1 if any case fails."""
import argparse, hashlib, os, re, shutil, signal, subprocess as sp, sys, tempfile, time
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument('exe'); ap.add_argument('--mpiexec'); ap.add_argument('--mpiexec-flags', default='-n'); ap.add_argument('--tempering'); ap.add_argument('--only', nargs='*'); ap.add_argument('--keep')
a = ap.parse_args()
EXE = os.path.abspath(a.exe)
NP = 2 if a.mpiexec else 1
LAUNCH = [a.mpiexec] + a.mpiexec_flags.split() + [str(NP)] if a.mpiexec else []
TMP = Path(a.keep or tempfile.mkdtemp(prefix='restart_preflight_')); TMP.mkdir(exist_ok=True)
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')

def params(kind):
    b = lambda x: '.true.' if x else '.false.'
    walkers = 'N_walkers = 2, ' if kind == 'walkers' else ''
    kind = 'discrete' if kind == 'walkers' else kind
    return f"""&VAR_ham_name
ham_name = 'Hubbard'
/
&VAR_lattice
Lattice_type = 'N_leg_ladder', Model = 'Hubbard', L1 = 4, L2 = 1
/
&VAR_Model_Generic
Checkerboard = .false., Symm = .true., Dtau = 0.1, Beta = 1.0
/
&VAR_Hubbard
ham_T = 1.0, ham_U = 4.0, Mz = .true., Continuous = {b(kind != 'discrete')}
/
&VAR_QMC
{walkers}Nwrap = 5, NSweep = 2, NBin = 1, Ltau = 0, Sequential = {b(kind == 'discrete')}, Langevin = {b(kind == 'langevin')}
Max_Force = 0.25, Delta_t_Langevin_HMC = 0.1
/
"""

def run(d):
    cmd = LAUNCH + [EXE]
    try:
        p = sp.run(cmd, cwd=d, capture_output=True, text=True, timeout=60, errors='replace')
    except sp.TimeoutExpired:
        return None, 'HANG'
    return p.returncode, p.stdout + p.stderr

BASES = {}
def base(kind):
    if kind not in BASES:
        d = TMP / f'base-{kind}'; d.mkdir()
        (d / 'parameters').write_text(params(kind))
        (d / 'seeds').write_text('8752143\n6469788\n7345512\n5521091\n')   # two walkers on two ranks need four lines
        rc, out = run(d)
        if rc != 0:
            sys.exit(f'SETUP FAIL {kind}: rc={rc}\n{out[-1500:]}')
        BASES[kind] = d
    return BASES[kind]

# Tempering (two ranks, two parameter sets): the records live in Temp_0 and Temp_1.
def tempering_base():
    d = TMP / 'base-tempering'; d.mkdir()
    start = Path(a.tempering)
    shutil.copy(start / 'seeds', d)
    for folder in ('', 'Temp_0', 'Temp_1'):
        text = (start / (folder or 'Temp_0') / 'parameters').read_text() if folder else (start / 'parameters').read_text()
        settings = {'L1': '4', 'L2': '4', 'NSweep': '1', 'NBin': '1', 'mpi_per_parameter_set': '1'}
        if not folder: settings.update(N_exchange_steps='0', N_Tempering_frequency='10', Tempering_calc_det='.T.')
        for k, v in settings.items():
            text, n = re.subn(r'(?mi)^(%s\s*=\s*)[^\s!]+' % k, r'\g<1>%s' % v, text)
            assert n, k
        (d / folder).mkdir(exist_ok=True)
        (d / folder / 'parameters').write_text(text)
    rc, out = run(d)
    if rc != 0: sys.exit(f'SETUP FAIL tempering: rc={rc}\n{out[-1500:]}')
    for g in (0, 1):
        take(d / f'Temp_{g}', 0)
    return d

def set_value(path, name, value):
    text, n = re.subn(r'(?mi)^((?:\s*)%s\s*=\s*)[^\s!]+' % name, r'\g<1>%s' % value, path.read_text())
    assert n, name
    path.write_text(text)

def start_fresh(d):     # keep only the inputs: the copied records and results are of another model
    for f in d.rglob('*'):
        if f.is_file() and f.name not in ('parameters', 'seeds'): f.unlink()

def langevin_sets(d, **values):
    """Both parameter sets (and the root parameters) use Langevin with continuous fields."""
    for folder in ('', 'Temp_0', 'Temp_1'):
        f = d / folder / 'parameters'
        if not re.search(r'(?mi)^\s*Continuous\s*=', f.read_text()):
            f.write_text(re.sub(r'(?mi)^(&VAR_Hubbard\s*\n)', r'\1Continuous = .T.\n', f.read_text(), count=1))
        for name, value in ({'Langevin': '.T.', 'Sequential': '.F.', 'Continuous': '.T.', 'NSweep': '1'} | values).items():
            if re.search(r'(?mi)^\s*%s\s*=' % name, f.read_text()): set_value(f, name, value)
    assert re.search(r'(?mi)^\s*Continuous\s*=\s*\.T', (d / 'Temp_0' / 'parameters').read_text())

def t_steps_cpumax(d):   # CPU_MAX stops all ranks of all parameter sets in the same bin
    start_fresh(d)
    langevin_sets(d, NSweep='50', CPU_MAX='0.0004')
    why = accepted(d)
    if not why and len((d / 'Langevin_time_steps').read_text().split()) != 2: why.append('history incomplete')
    return why
def t_steps_killed(d):   # killed before the first checkpoint: the unchanged confin files stay restartable
    start_fresh(d)
    langevin_sets(d, NBin='1')
    if accepted(d): return ['setup run failed']
    for g in (0, 1): take(d / f'Temp_{g}', 0)
    before = (d / 'Langevin_time_steps').read_bytes()
    langevin_sets(d, NSweep='2000000')
    info = d / 'Temp_0' / 'info'
    size = info.stat().st_size
    p = sp.Popen(LAUNCH + [EXE], cwd=d, stdout=sp.DEVNULL, stderr=sp.DEVNULL, start_new_session=True)
    end = time.time() + 40
    while p.poll() is None and time.time() < end and info.stat().st_size == size:
        time.sleep(0.01)
    time.sleep(2)            # setup is done, the first bin takes far longer
    running = p.poll() is None
    if running: os.killpg(p.pid, signal.SIGTERM)
    p.wait(timeout=30)
    if not running or list(d.rglob('confout_*')): return ['the run was not inside its first bin']
    if not (d / 'Langevin_time_steps').exists() or (d / 'Langevin_time_steps').read_bytes() != before:
        return ['the history of the unchanged checkpoints is gone']
    return []
def t_valid(d):      return accepted(d)
def t_unused(d):     # a record left in a parameter-set folder this run does not use
    (d / 'Temp_7').mkdir(); shutil.copy(d / 'Temp_0' / f'confin_0{SFX}', d / 'Temp_7' / f'confin_0{SFX}')
    return refused(d, 'Temp_7/confin_0')
def t_surplus(d):    # only one rank sees the fault
    shutil.copy(d / 'Temp_1' / f'confin_0{SFX}', d / 'Temp_1' / f'confin_1{SFX}'); return refused(d, 'Temp_1/confin_1')

def take(folder, i):
    """confout_<i> of the fresh run becomes confin_<i>; HDF5 builds write .h5 records."""
    global SFX
    SFX = '.h5' if (folder / f'confout_{i}.h5').exists() else ''
    (folder / f'confout_{i}{SFX}').rename(folder / f'confin_{i}{SFX}')
SFX = ''

def continuation(name, kind):
    d = TMP / name
    shutil.copytree(base(kind), d)
    for i in range(NP * (2 if kind == 'walkers' else 1)):
        take(d, i)
    return d

def files(d):
    return {str(p.relative_to(d)): hashlib.sha256(p.read_bytes()).hexdigest() for p in d.rglob('*') if p.is_file()}

def refused(d, word):
    before = files(d)
    rc, out = run(d)
    after = files(d)
    why = []
    if rc is None: return ['hang']
    if rc == 0: why.append('run succeeded')
    touched = sorted(k for k in set(before) | set(after)
                     if before.get(k) != after.get(k) and not Path(k).name.startswith('info'))
    if touched: why.append(f'files changed {touched}')
    if rc != 0:
        if 'restart inventory:' not in out: why.append('no preflight message')
        if word not in out: why.append(f'message does not name {word!r}')
    return why

def accepted(d):
    rc, out = run(d)
    return [] if rc == 0 else [f'rc={rc}: ' + ' | '.join(out.strip().splitlines()[-6:])]

def rec(i): return f'confin_{i}{SFX}'
def c_valid(d):     return accepted(d)                                   # control
def c_noseeds(d):   (d / 'seeds').unlink(); return accepted(d)
def c_badseeds(d):  (d / 'seeds').write_text('junk\n'); return accepted(d)    # a continuation does not read it
def c_orphan(d):    (d / rec(0)).rename(d / rec(NP)); return refused(d, f'confin_{NP}')
def c_alias(d):     shutil.copy(d / rec(0), d / f'confin_00{SFX}'); return refused(d, 'confin_00')
def c_surplus(d):   shutil.copy(d / rec(0), d / rec(7)); return refused(d, 'confin_7')
def c_mixed(d):                                        # a record of the other format beside it
    (d / f'confin_{NP-1}{"" if SFX else ".h5"}').write_bytes(b'not read')
    return refused(d, 'confin_')
def c_late(d):  return damaged(d, NP-1)                        # damaged record of the last rank
def w_valid(d): return accepted(d)
def w_late(d):  return damaged(d, 2*NP-1)                       # only a later walker's record is damaged
def w_format(d):                                                # only a later walker fails the input validation
    (d / rec(1)).unlink()
    return refused(d, 'inconsistent formats at confin_1')
def damaged(d, owner):
    p = d / rec(owner)
    if SFX:
        p.write_bytes(p.read_bytes()[:200])
    else:
        lines = p.read_text().splitlines()
        lines[-1] = 'junk'
        p.write_text('\n'.join(lines) + '\n')
    return refused(d, rec(owner))
def steps(d, fn):
    p = d / 'Langevin_time_steps'
    fn(p, p.read_text().splitlines())
    return refused(d, 'Langevin_time_steps')
def s_missing(d):   return steps(d, lambda p, l: p.unlink())
def s_extra(d):     return steps(d, lambda p, l: p.write_text('\n'.join(l + [l[0]]) + '\n'))
def s_token(d):     return steps(d, lambda p, l: p.write_text('\n'.join(l[:-1] + [l[-1] + ' junk']) + '\n'))
def s_zero(d):      return steps(d, lambda p, l: p.write_text('\n'.join(l[:-1] + ['0.0']) + '\n'))
def s_negative(d):  return steps(d, lambda p, l: p.write_text('\n'.join(l[:-1] + ['  -' + l[-1].strip()]) + '\n'))
def s_spellings(d):   # one value per line as other compilers may write it: blanks, exponent letters, padding
    p = d / 'Langevin_time_steps'
    forms = ('%.17E', '      %.16f     ', '  %.15e  ', '\t%.17G')
    values = [float(x) for x in p.read_text().split()]
    p.write_text(''.join(forms[(i + 1) % len(forms)] % v + '\n' for i, v in enumerate(values)) + '\n')
    return accepted(d)
def s_short(d):     return steps(d, lambda p, l: p.write_text(''.join(x + '\n' for x in l[:-1])))
def s_nan(d):       return steps(d, lambda p, l: p.write_text('\n'.join(l[:-1] + ['NaN']) + '\n'))

# The step history is published with every checkpoint (#373).
def long_run(name, bins):
    d = TMP / name; d.mkdir()
    (d / 'parameters').write_text(params('langevin').replace('NSweep = 2, NBin = 1', f'NSweep = 3000, NBin = {bins}'))
    (d / 'seeds').write_text('8752143\n6469788\n')
    return d
def bins_written(d):
    p = d / 'Ener_scal'
    return len(p.read_text().splitlines()) if p.exists() else 0
def s_killed(d):
    """A killed run leaves a history that belongs to its checkpoint, or none (then it is refused)."""
    text_output = (base('langevin') / 'Ener_scal').exists()      # HDF5 builds: no bin count, no byte comparison
    ready = lambda k: (bins_written(k) >= 2 or not text_output) and (k / 'Langevin_time_steps').exists()
    for attempt in range(5):
        k = long_run(f'killed-{attempt}', 100000)
        p = sp.Popen(LAUNCH + [EXE], cwd=k, stdout=sp.DEVNULL, stderr=sp.DEVNULL, start_new_session=True)
        end = time.time() + 40
        while p.poll() is None and time.time() < end and not ready(k):
            time.sleep(0.005)
        seen = ready(k)
        if p.poll() is None: os.killpg(p.pid, signal.SIGTERM)      # mpiexec forwards it to its ranks
        p.wait(timeout=30)
        if not seen: return ['no step history while the run is going']
        if (k / 'Langevin_time_steps').exists(): break
    else:
        return ['every kill fell between removing and publishing the history']
    history = (k / 'Langevin_time_steps').read_bytes()
    if len(history.split()) != NP: return [f'history has {len(history.split())} values']
    if not text_output: return []
    n = bins_written(k)
    for bins in (n, n - 1):             # killed before the old history of bin n-1 was removed
        r = long_run(f'reference-{attempt}-{bins}', bins)
        rc, out = run(r)
        if rc != 0: return [f'reference rc={rc}']
        same = all((r / f.name).read_bytes() == f.read_bytes() for f in k.glob('confout_*') if f.suffix != '.h5')
        if same and (r / 'Langevin_time_steps').read_bytes() == history: return []
    return [f'history does not belong to the checkpoint after {n} bins']
def s_cpumax(d):    # CPU_MAX stops all ranks in the same bin: the per-bin history must not hang
    for f in d.glob('confin_*'): f.unlink()
    (d / 'Langevin_time_steps').unlink()
    (d / 'parameters').write_text(params('langevin').replace('NSweep = 2, NBin = 1',
                                  'NSweep = 500, NBin = 1000000, CPU_MAX = 0.0004'))
    why = accepted(d)
    if why: return why
    if len((d / 'Langevin_time_steps').read_text().split()) != NP: why.append('history incomplete')
    if (d / 'RUNNING').exists(): why.append('RUNNING left')
    if (d / 'Ener_scal').exists() and not 0 < bins_written(d) - 1 < 1000000: why.append('CPU_MAX did not stop it')
    return why
def s_blocked(d):   # the new history cannot be written: stop, keep the old pair, publish no checkpoint
    before = (d / 'Langevin_time_steps').read_bytes()
    (d / 'Langevin_time_steps.tmp').mkdir()
    rc, out = run(d)
    why = []
    if rc in (0, None): why.append(f'rc={rc}')
    if 'Langevin_time_steps' not in out: why.append('message does not name the file')
    if not (d / 'Langevin_time_steps').exists() or (d / 'Langevin_time_steps').read_bytes() != before:
        why.append('old history changed')
    if list(d.glob('confout_*')): why.append('checkpoint written')
    return why

CASES = [('valid', 'discrete', c_valid), ('noseeds', 'discrete', c_noseeds), ('badseeds', 'discrete', c_badseeds), ('orphan', 'discrete', c_orphan),
         ('alias', 'discrete', c_alias), ('surplus', 'discrete', c_surplus), ('mixed', 'discrete', c_mixed),
         ('late', 'discrete', c_late),
         ('walkers-valid', 'walkers', w_valid), ('walkers-late', 'walkers', w_late),
         ('walkers-format', 'walkers', w_format),
         ('steps-zero', 'langevin', s_zero), ('steps-negative', 'langevin', s_negative),
         ('steps-spellings', 'langevin', s_spellings),
         ('steps-valid', 'langevin', c_valid), ('steps-missing', 'langevin', s_missing),
         ('steps-extra', 'langevin', s_extra), ('steps-token', 'langevin', s_token),
         ('steps-short', 'langevin', s_short), ('steps-nan', 'langevin', s_nan),
         ('steps-killed', 'langevin', s_killed), ('steps-blocked', 'langevin', s_blocked),
         ('steps-cpumax', 'langevin', s_cpumax)]
if a.tempering:
    start = tempering_base()
    CASES = [('tempering-valid', start, t_valid), ('tempering-unused', start, t_unused),
             ('tempering-surplus', start, t_surplus), ('tempering-steps-cpumax', start, t_steps_cpumax),
             ('tempering-steps-killed', start, t_steps_killed)]
failed = 0
for name, kind, fn in CASES:
    if a.only and name not in a.only: continue
    if a.tempering: shutil.copytree(kind, TMP / name)
    why = fn(TMP / name if a.tempering else continuation(name, kind))
    failed += bool(why)
    print(f"{'FAIL' if why else 'PASS'} {name}" + (': ' + '; '.join(why) if why else ''), flush=True)
print(f'{failed} failed, work in {TMP}')
if not failed: print('PASS: restart preflight')
if not failed and not a.keep: shutil.rmtree(TMP)
sys.exit(1 if failed else 0)
