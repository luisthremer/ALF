#!/usr/bin/env python3
"""#373: configuration-only import (Restart_import_configuration).
usage: restart_import.py <ALF.out> <fresh_words> [--mpiexec <mpiexec>] [--only NAME ...]
An import must give the bytes of a fresh run from the same configuration and seeds. The reference is built
without the import code: a legacy record with the stored fields and the words of a just started stream, run as a
continuation. A refused start changes no file except info and leaves no RUNNING."""
import argparse, hashlib, os, re, shutil, subprocess as sp, sys, tempfile, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import h5mini
import restart_fixtures as fx

ap = argparse.ArgumentParser()
ap.add_argument('exe'); ap.add_argument('words'); ap.add_argument('--mpiexec'); ap.add_argument('--mpiexec-flags', default='-n')
ap.add_argument('--only', nargs='*'); ap.add_argument('--keep')
a = ap.parse_args()
EXE, WORDS = os.path.abspath(a.exe), os.path.abspath(a.words)
NP = 2 if a.mpiexec else 1
LAUNCH = [a.mpiexec] + a.mpiexec_flags.split() + [str(NP)] if a.mpiexec else []
TMP = Path(a.keep or tempfile.mkdtemp(prefix='restart_import_')); TMP.mkdir(exist_ok=True)
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
SEEDS, SOURCE_SEEDS = [8752143, 6469788], [1234567, 7654321]      # line 1 is rank NP-1, the last line used is rank 0
SFX = ''
STEP = '0.1'

def params(kind, switch=False, L=4):
    b = lambda x: '.true.' if x else '.false.'
    return f"""&VAR_ham_name
ham_name = 'Hubbard'
/
&VAR_lattice
Lattice_type = 'N_leg_ladder', Model = 'Hubbard', L1 = {L}, L2 = 1
/
&VAR_Model_Generic
Checkerboard = .false., Symm = .true., Dtau = 0.1, Beta = 1.0
/
&VAR_Hubbard
ham_T = 1.0, ham_U = 4.0, Mz = .true., Continuous = {b(kind != 'discrete')}
/
&VAR_QMC
Restart_import_configuration = {b(switch)}
Nwrap = 5, NSweep = 2, NBin = 2, Ltau = 1, Sequential = {b(kind != 'langevin')}, Langevin = {b(kind == 'langevin')}
Max_Force = 0.25, Delta_t_Langevin_HMC = {STEP}
/
"""

def run(d):
    try:
        p = sp.run(LAUNCH + [EXE], cwd=d, capture_output=True, text=True, timeout=60, errors='replace')
    except sp.TimeoutExpired:
        return None, 'HANG'
    return p.returncode, p.stdout + p.stderr

def folder(name, kind, seeds=SEEDS, **kw):
    d = TMP / name; d.mkdir()
    (d / 'parameters').write_text(params(kind, **kw))
    (d / 'seeds').write_text(''.join(f'{s}\n' for s in seeds[-NP:]))
    return d

BASES = {}
def source(kind):
    """A finished fresh run with other seeds: the files to import."""
    global SFX
    if kind not in BASES:
        d = folder(f'source-{kind}', kind, seeds=SOURCE_SEEDS)
        rc, out = run(d)
        if rc != 0: sys.exit(f'SETUP FAIL {kind}: rc={rc}\n{out[-1500:]}')
        SFX = '.h5' if (d / 'confout_0.h5').exists() else ''
        BASES[kind] = d
    return BASES[kind]

def record_name(i): return f'confin_{i}{SFX}'

def stored(path):
    """(words, fields[t][op] = (re, im)) of a legacy record."""
    if SFX:
        _, words = h5mini.values(path, 'seed')
        extents, flat = h5mini.values(path, 'configuration')     # [time][operator][re, im]
        pairs = [tuple(flat[i:i + 2]) for i in range(0, len(flat), 2)]
        return words, [pairs[t * extents[1]:(t + 1) * extents[1]] for t in range(extents[0])]
    lines = path.read_text().splitlines()
    words = [int(x) for x in lines[0].replace(',', ' ').split()]
    rows = lines[1:lines.index('#restart_cache')] if '#restart_cache' in lines else lines[1:]
    values = []
    for row in rows:
        row = row.strip()
        values.append(tuple(float(x) for x in row[1:-1].split(',')) if row.startswith('(') else (float(row), 0.))
    n_op = len(values) // 10                                   # Beta/Dtau = 10 time slices
    return words, [values[t * n_op:(t + 1) * n_op] for t in range(10)]

def fresh_reference_record(src, dst, i):
    """The legacy record a run would hold right after starting seed line NP-i: stored fields, fresh stream, no cache."""
    words = sp.run([WORDS, str(SEEDS[-NP:][NP - 1 - i]), '0', str(i)], capture_output=True, text=True, check=True).stdout.split()
    if SFX:
        shutil.copy(src, dst)
        h5mini.tool('set', dst, 'seed', *words)
        if '/restart_cache' in h5mini.dump(dst): h5mini.tool('remove', dst, 'restart_cache')
        return
    lines = src.read_text().splitlines()
    end = lines.index('#restart_cache') if '#restart_cache' in lines else len(lines)
    dst.write_text(' '.join(words) + '\n' + '\n'.join(lines[1:end]) + '\n')

def v2_record(src, dst, i, generator, **change):
    words, fields = stored(src)
    record = {}
    for key, value in fx.example(i).items():
        if key == 'rng/rounds' and generator == 'fortran':
            record.update({'rng/runtime': b'another compiler', 'rng/word_bits': 32,
                           'rng/word_count': len(words), 'rng/words': words})
        if generator == 'fortran' and key in ('rng/rounds', 'rng/key', 'rng/counter', 'rng/p', 'rng/has_spare', 'rng/spare'):
            continue
        record[key] = value
    record['rng/algorithm'] = 1 if generator == 'fortran' else 2
    record.update(n_op=len(fields[0]), n_time=len(fields), configuration=fields)
    record.update(change)
    dst.unlink(missing_ok=True)
    (hdf_record if SFX else fx.text_record)(record, dst)

def hdf_record(record, path):
    """restart_fixtures.hdf_record without h5py."""
    out = []
    for name, value in record.items():
        if name == 'restart_version': out.append(('@' + name, 'int', (), [value])); continue
        if isinstance(value, bytes): out.append((name, 'byte', (len(value),), list(value))); continue
        kind = 'real' if name in ('rng/spare', 'configuration', 'restart_cache') else 'int'
        extents, level = [], value
        while isinstance(level, (list, tuple)):
            extents.append(len(level)); level = level[0] if level else None
        flat = [value]
        for _ in extents: flat = [v for row in flat for v in row]
        out.append((name, kind, tuple(extents), flat))
    h5mini.create(path, out)

def make_input(d, kind, variant):
    src = source(kind)
    for i in range(NP):
        out, dst = src / f'confout_{i}{SFX}', d / record_name(i)
        if variant == 'legacy': shutil.copy(out, dst)
        else: v2_record(out, dst, i, variant)

def import_folder(name, kind, variant='legacy', **kw):
    source(kind)
    d = folder(name, kind, switch=True, **kw)
    make_input(d, kind, variant)
    return d

def results(d):
    """Everything a run wrote, by content."""
    out = {}
    for p in sorted(d.rglob('*')):
        if not p.is_file() or p.name in ('parameters', 'seeds') or p.name.startswith(('confin', 'info')): continue
        if p.suffix == '.h5':
            out[p.name] = h5mini.datasets(p)
        elif p.name.startswith('Langevin_step_'):
            # The steps only: the digests name each run's own files (record_faults). The bytes of an HDF5
            # checkpoint differ between two runs with the same data, because HDF5 stores when it wrote them.
            out[p.name] = [l.split()[0::2] for l in p.read_text().splitlines()]
        else:
            out[p.name] = p.read_bytes()
    return out

def digest(path):
    """FNV-1a, 64 bit, as ALF writes it into a step record."""
    h = 0xcbf29ce484222325
    for byte in path.read_bytes(): h = ((h ^ byte) * 0x100000001b3) % 2**64
    return f'{h:016X}'

def record_faults(d, imported):
    """A record names its run's own input ('none' for an import, which has no step of its input) and checkpoint."""
    why = []
    for i in range(NP):
        words = [l.split() for l in (d / f'Langevin_step_{i}').read_text().splitlines()]
        for line, file in ((1, f'confin_{i}{SFX}'), (2, f'confout_{i}{SFX}')):
            want = 'none' if imported and line == 1 else digest(d / file)
            if words[line][1] != want:
                why.append(f'{d.name}: Langevin_step_{i}: the {words[line][0]} line does not name {file}')
    return why

def equality(name, kind, variant):
    src = source(kind)
    ref = folder(name + '-reference', kind)
    for i in range(NP):
        fresh_reference_record(src / f'confout_{i}{SFX}', ref / record_name(i), i)
    if kind == 'langevin':
        (ref / 'Langevin_time_steps').write_text(f'{STEP}\n' * NP)
    got = import_folder(name, kind, variant)
    if kind != 'discrete':
        (got / 'Langevin_time_steps').write_text('7.7\n' * NP)      # left over: must be neither read nor kept
        for i in range(NP if kind == 'langevin' else 0):              # a record is ignored as well
            (got / f'Langevin_step_{i}').write_text('junk\n')
    for d in (ref, got):
        # HDF5 stamps every dataset with the second it was written: keep the two runs in different seconds.
        if SFX and d == got: time.sleep(1.2)
        rc, out = run(d)
        if rc != 0: return [f'{d.name}: rc={rc} ' + ' | '.join(out.strip().splitlines()[-6:])]
    one, two = results(ref), results(got)
    why = record_faults(ref, False) + record_faults(got, True) if kind == 'langevin' else []
    differ = sorted(k for k in set(one) | set(two) if one.get(k) != two.get(k))
    if differ: why.append(f'differs from the fresh reference in {differ[:6]}')
    if not any(k.startswith('confout') for k in two) or not ('data.h5' in two or any(k.endswith('_scal') for k in two)):
        why.append('nothing to compare')
    info = (got / 'info').read_text()
    for word in ('Configuration import', 'format=' + ('legacy' if variant == 'legacy' else 'v2'),
                 'cannot be verified' if variant == 'legacy' else 'model digest', 'new generator: fortran',
                 'RNG mode=import', 'Seed_in'):
        if word not in info: why.append(f'info lacks {word!r}')
    if re.search(r'(?i)continu(ation|ed|e)\b', '\n'.join(l for l in info.splitlines() if 'mport' in l)):
        why.append('info calls the import a continuation')
    if variant != 'legacy' and 'generator=' + variant not in info: why.append('stored generator not named')
    return why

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
    if word not in out: why.append(f'message does not name {word!r}: ' + ' | '.join(out.strip().splitlines()[-5:])[-300:])
    return why

def accepted(d):
    rc, out = run(d)
    return [] if rc == 0 else [f'rc={rc}: ' + ' | '.join(out.strip().splitlines()[-6:])]

def refusal(name, word, fault, variant='legacy', kind='continuous'):
    d = import_folder(name, kind, variant)
    (d / 'Langevin_time_steps').write_text('7.7\n' * NP)     # a refused import keeps it
    fault(d)
    return refused(d, word)

def last(d): return d / record_name(NP - 1)

def damaged(d):
    p = last(d)
    if SFX:
        p.write_bytes(p.read_bytes()[:300])
    else:
        lines = p.read_text().splitlines()
        lines[5] = 'junk'
        p.write_text('\n'.join(lines) + '\n')

def switch_left_on(name):
    d = import_folder(name, 'continuous')
    why = accepted(d)
    if why: return why
    for i in range(NP):
        (d / f'confout_{i}{SFX}').replace(d / record_name(i))
    why = refused(d, 'Restart_import_configuration')
    (d / 'parameters').write_text(params('continuous'))
    again = accepted(d)
    if again: why.append(f'continuation after the import fails: {again}')
    elif 'Configuration import' in (d / 'info').read_text().split('Configuration import', 1)[1]:
        why.append('imported twice')
    return why

def warmup_to_langevin(name):
    d = import_folder(name, 'continuous')
    (d / 'parameters').write_text(params('langevin'))
    why = refused(d, 'Restart_import_configuration')     # without the switch: refused, and the message names it
    (d / 'parameters').write_text(params('langevin', switch=True))
    return why + accepted(d)

def killed_langevin(name):
    """A first Langevin run of an older ALF that was killed leaves records and no step file."""
    d = import_folder(name, 'langevin')
    (d / 'parameters').write_text(params('langevin'))
    why = refused(d, 'Restart_import_configuration')
    (d / 'parameters').write_text(params('langevin', switch=True))
    return why + accepted(d)

def conflict(name):
    d = import_folder(name, 'discrete')
    (d / 'parameters').write_text(params('discrete'))
    (d / 'acceleration').write_text('&ACCEL\nrng = "philox"\n/\n')
    text = (d / 'parameters').read_text().replace('&VAR_QMC\n', "&VAR_QMC\nAccel_file = 'acceleration'\n")
    (d / 'parameters').write_text(text)
    before = {k: v for k, v in files(d).items() if not k.startswith('info') and k != 'RUNNING'}
    rc, out = run(d)
    after = {k: v for k, v in files(d).items() if not k.startswith('info') and k != 'RUNNING'}
    why = [] if rc not in (0, None) else [f'rc={rc}']
    if 'Restart_import_configuration' not in out: why.append('message does not name the switch: ' + out[-300:])
    if before != after: why.append('files changed')
    return why

CASES = []
for kind in ('discrete', 'continuous', 'langevin'):
    for variant in ('legacy', 'fortran', 'philox'):
        CASES.append((f'equal-{kind}-{variant}', lambda n, k=kind, v=variant: equality(n, k, v)))
def output(file):
    return lambda n: refusal(n, file, lambda d: (d / file).write_text('1\n'))
CASES += [
    ('no-input', lambda n: refusal(n, 'no confin_ file', lambda d: [p.unlink() for p in d.glob('confin_*')])),
    ('output-scal', output('Ener_scal')), ('output-eq', output('Den_eq')), ('output-tau', output('Green_tau')),
    ('output-data', output('data.h5')),
    ('damaged', lambda n: refusal(n, record_name(NP - 1), damaged)),
    ('damaged-v2', lambda n: refusal(n, record_name(NP - 1), damaged, variant='fortran')),
    ('owner', lambda n: refusal(n, record_name(NP - 1), lambda d: v2_record(
        source('continuous') / f'confout_{NP-1}{SFX}', last(d), NP - 1, 'philox', walker_id=NP), variant='philox')),
    ('version', lambda n: refusal(n, record_name(NP - 1), lambda d: v2_record(
        source('continuous') / f'confout_{NP-1}{SFX}', last(d), NP - 1, 'philox', restart_version=3), variant='philox')),
    ('size', lambda n: refusal(n, 'cannot import', lambda d: (d / 'parameters').write_text(params('continuous', True, L=6)))),
    ('orphan', lambda n: refusal(n, f'confin_{NP}', lambda d: (d / record_name(0)).rename(d / record_name(NP)))),
    ('surplus', lambda n: refusal(n, 'confin_7', lambda d: shutil.copy(d / record_name(0), d / f'confin_7{SFX}'))),
    ('noseeds', lambda n: refusal(n, 'seeds', lambda d: (d / 'seeds').unlink())),
    ('switch-left-on', switch_left_on), ('warmup-to-langevin', warmup_to_langevin),
    ('killed-langevin', killed_langevin), ('generator-conflict', conflict)]
if NP > 1:
    CASES.append(('mixed', lambda n: refusal(n, 'mixed formats', lambda d: v2_record(
        source('continuous') / f'confout_1{SFX}', d / record_name(1), 1, 'fortran'))))

failed = 0
for name, fn in CASES:
    if a.only and name not in a.only: continue
    why = fn(name)
    failed += bool(why)
    print(f"{'FAIL' if why else 'PASS'} {name}" + (': ' + '; '.join(why) if why else ''), flush=True)
print(f'{failed} failed, work in {TMP}')
if not failed: print('PASS: restart import')
if not failed and not a.keep: shutil.rmtree(TMP)
sys.exit(1 if failed else 0)
