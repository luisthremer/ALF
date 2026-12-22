#!/usr/bin/env python3
"""#373: ALF.out continues a restart set exactly as it continues the legacy checkpoint of the same state.
usage: restart_sets.py <ALF.out> <restart-seed> <out_to_in.sh> [--mpiexec "<launcher and flags>"] [--h5tool P] [--only NAME ...]
--sets (PARALLEL_PARAMS build, with out_to_in_temper.sh): two parameter sets on two ranks, and only the cases for them.
Reference: legacy chains of ALF.out. restart-seed (test tool) turns the first legacy checkpoint into a set; from
then on ALF.out and out_to_in.sh work alone. Fields, generator words and caches must be equal bit for bit, the
measurement files byte for byte (HDF5: dataset for dataset).
Kills: restart_kill.c, compiled here and preloaded, stops ALF.out at each step of a publication."""
import argparse, os, re, shutil, subprocess as sp, sys, tempfile, time
from pathlib import Path
import h5mini
import proc_run

ap = argparse.ArgumentParser()
ap.add_argument('exe'); ap.add_argument('seed'); ap.add_argument('out_to_in'); ap.add_argument('--mpiexec')
ap.add_argument('--h5tool'); ap.add_argument('--only', nargs='*'); ap.add_argument('--keep'); ap.add_argument('--sets', action='store_true')
a = ap.parse_args()
EXE, SEED, OUT_TO_IN = (os.path.abspath(p) for p in (a.exe, a.seed, a.out_to_in))
NP = 2 if a.mpiexec else 1
TMP = Path(a.keep or tempfile.mkdtemp(prefix='restart_sets_')); TMP.mkdir(exist_ok=True)
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
NSWEEP = 6
if a.h5tool: os.environ['ALF_H5TOOL'] = a.h5tool

KINDS = {   # name -> (Continuous, VAR_QMC update settings)
    'sequential': (False, 'Sequential = .true., Ltau = 1'),
    'walkers2': (False, 'Sequential = .true., Ltau = 1, N_walkers = 2'),
    'langevin': (True, 'Sequential = .false., Langevin = .true., Max_Force = 0.25, Delta_t_Langevin_HMC = 0.1'),
    'hmc': (True, 'Sequential = .false., HMC = .true., Leapfrog_Steps = 2, Delta_t_Langevin_HMC = 0.1'),
    'mala': (True, 'Sequential = .true., Global_MALA_moves = .true., N_Global_MALA_sweeps = 1, '
                   'Delta_t_MALA_global = 0.1, Max_Force_MALA_global = 1.5'),
}

def params(kind, extra=''):
    continuous, qmc = KINDS[kind]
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
ham_T = 1.0, ham_U = 4.0, Mz = .true., Continuous = {'.true.' if continuous else '.false.'}
/
&VAR_QMC
Nwrap = 5, NSweep = {NSWEEP}, NBin = 1, {qmc}{extra}
/
"""

SEEDS = '8752143\n6469788\n7345512\n5521091\n'

def folder(name, kind, extra=''):
    d = TMP / name; d.mkdir()
    (d / 'parameters').write_text(params(kind, extra))
    (d / 'seeds').write_text(SEEDS)
    return d

def run(d, exe=EXE, np=NP, timeout=90, env=None):
    """(return code or None for a timeout, output). No process of the run is left afterwards."""
    launch = a.mpiexec.split() + ['-n', str(np)] if a.mpiexec else []
    return proc_run.run(launch + [exe], d, timeout, dict(os.environ, **env) if env else None)

class Failed(Exception): pass

def ok(d, exe=EXE, np=NP):
    rc, out = run(d, exe, np)
    if rc != 0: raise Failed(f'{d.name}: rc={rc}: ' + ' | '.join(out.strip().splitlines()[-8:])[-700:])
    return out

def shift(d):
    p = sp.run(['bash', OUT_TO_IN], cwd=d, capture_output=True, text=True, timeout=60)
    if p.returncode: raise Failed(f'{d.name}: out_to_in rc={p.returncode}: {p.stdout}{p.stderr}'[-700:])

def manifest(d, name='confout.manifest'):
    lines = (d / name).read_text().splitlines()
    if lines[0] != 'ALF-restart-manifest 1' or lines[-1] != 'end': raise Failed(f'{d.name}: {name} is not complete')
    return [dict(zip('tag group id g folder suffix length digest bins sweeps equal tau'.split(), l.split())) for l in lines[1:-1]]

def named(d, name, what='confout'):
    return [d / o['folder'] / f"{what}_{o['id']}.g{o['g']}{'.h5' if o['suffix'] == 'h5' else ''}" for o in manifest(d, name)]

PROGRESS = ('generation', 'bins', 'sweeps', 'equal_count', 'tau_count', 'rng/position')

def content(path):
    """A set record without what counts progress: a legacy checkpoint does not have it."""
    if path.suffix == '.h5':
        return sorted((n, v) for n, v in h5mini.dump(path).items() if n[1:] not in PROGRESS and n.split('@')[-1] not in PROGRESS)
    return [l for l in path.read_text().splitlines() if l.split(' ')[0] not in PROGRESS]

def measurements(d):
    if (d / 'data.h5').exists(): return h5mini.datasets(d / 'data.h5')
    return sorted((p.name, p.read_bytes()) for p in d.iterdir() if p.name.endswith(('_scal', '_eq', '_tau')))

def as_set(legacy, name, kind):
    """The set of the state in legacy/confout_*, made by the test tool in a copy of the folder."""
    d = TMP / name; shutil.copytree(legacy, d)
    shift(d)
    ok(d, SEED)
    return d

def adopt(d, made):
    """Put the set of a converted copy into d as its output, in place of the legacy checkpoint."""
    for f in made.glob('confout*'):
        if f.name.startswith('confout.manifest') or '.g' in f.name: shutil.copy(f, d / f.name)
    for f in d.glob('confout_*'):
        if '.g' not in f.name: f.unlink()

def differs(set_dir, legacy_dir, kind, name):
    """Problems of the set in set_dir against the legacy checkpoint in legacy_dir and its measurements."""
    bad = []
    if measurements(set_dir) != measurements(legacy_dir): bad.append(f'{name}: measurements differ')
    reference = as_set(legacy_dir, name + '_ref', kind)
    got, want = named(set_dir, 'confout.manifest'), named(reference, 'confout.manifest')
    if len(got) != NP or len(want) != NP: return bad + [f'{name}: {len(got)} and {len(want)} owners']
    for x, y in zip(got, want):
        if content(x) != content(y): bad.append(f'{name}: {x.name} differs from the legacy state')
    return bad

def t_chain(kind):
    """Three continuations of a set against three legacy continuations."""
    legacy = folder(f'{kind}_legacy', kind)
    ok(legacy)
    d = TMP / f'{kind}_set'; shutil.copytree(legacy, d)
    adopt(d, as_set(legacy, f'{kind}_seeded', kind))
    bad = []
    for leg in (1, 2, 3):
        shift(legacy); ok(legacy)
        shift(d); out = ok(d)
        info = (d / 'info').read_text()
        if 'input=v2' not in info: bad.append(f'{kind} leg {leg}: info does not say that a set was read')
        bad += differs(d, legacy, kind, f'{kind}_leg{leg}')
        got = manifest(d)
        if any(o['bins'] != str(leg) or o['sweeps'] != str(leg * NSWEEP) for o in got):
            bad.append(f'{kind} leg {leg}: counters {[(o["bins"], o["sweeps"]) for o in got]}')
        # The sequential sweeps with Ltau = 1 measure the time-displaced functions once each.
        if kind == 'sequential' and any(o['tau'] != str(leg * NSWEEP) for o in got):
            bad.append(f'{kind} leg {leg}: time-displaced count {[o["tau"] for o in got]}')
        # The adaptive step travels in the set; no step record is written beside it.
        if kind == 'langevin' and any(f.stat().st_mtime > (d / 'confin.manifest').stat().st_mtime for f in d.glob('Langevin_step_*')):
            bad.append(f'{kind} leg {leg}: a step record was written')
        left = sorted(f.name for f in d.glob('conf*'))
        if len(left) > 3 * NP + 3: bad.append(f'{kind} leg {leg}: files pile up: {left}')
    return bad

def lines_of(d, change):
    """Rewrite the owner lines of confin.manifest; change gets them as lists of words."""
    lines = (d / 'confin.manifest').read_text().splitlines()
    owners = [l.split() for l in lines[1:-1]]
    change(d, owners)
    (d / 'confin.manifest').write_text('\n'.join(lines[:1] + [' '.join(o) for o in owners] + ['end']) + '\n')

def owners_case(name, change, *words):
    return refused(name, lambda d: lines_of(d, change), *words, kind='walkers2')

def set_word(index, value, which=None):
    def change(d, owners):
        for i, o in enumerate(owners):
            if which is None or i == which: o[index] = str(value)
    return change

def new_generation(d, owners):
    """Name the same files with another generation: record and manifest disagree."""
    for o in owners:
        suffix = '.h5' if o[5] == 'h5' else ''
        (d / o[4] / f'confin_{o[2]}.g{o[3]}{suffix}').rename(d / o[4] / f'confin_{o[2]}.g9{suffix}')
        o[3] = '9'

def t_owners():
    """One set is exactly the walkers of the run, with one bin count and one count per group."""
    BINS, SWEEPS, EQUAL, TAU = 8, 9, 10, 11
    legacy = folder('walkers2_legacy', 'walkers2')
    ok(legacy)
    d = TMP / 'walkers2_set'; shutil.copytree(legacy, d)
    adopt(d, as_set(legacy, 'walkers2_seeded', 'walkers2'))
    # A second bin, so that bins = 2 and lowering one owner to 1 stays a possible count.
    shift(d); ok(d)
    one = 'does not describe one complete set'
    bad = owners_case('owner_bins', set_word(BINS, 0, 0), one)
    bad += owners_case('group_sweeps', set_word(SWEEPS, 3 * NSWEEP, 0), one)
    bad += owners_case('group_equal', set_word(EQUAL, 1, 0), one)
    bad += owners_case('duplicate_owner', lambda d, o: o.__setitem__(1, list(o[0])), one)
    bad += owners_case('surplus_owner', lambda d, o: o.append(o[0][:2] + [str(len(o))] + o[0][3:]), one)
    bad += owners_case('record_bins', set_word(BINS, 0), 'cannot continue from')
    bad += owners_case('record_equal', set_word(EQUAL, 1), 'cannot continue from')
    bad += owners_case('record_generation', new_generation, 'cannot continue from')
    return bad

def set_generation(path, g):
    path.write_text(re.sub(r'(?m)^(owner \d+ \d+) \d+', rf'\1 {g}', path.read_text()))

def all_named(d, name):
    return [f'{name}: {f.name} named by {m} is gone' for m in ('confout.manifest', 'confout.manifest.previous')
            if (d / m).exists() for f in named(d, m) if not f.exists()]

def t_generation():
    """A generation is above both manifests, and nothing either of them names disappears early."""
    bad = []
    for which in ('confout.manifest', 'confout.manifest.previous'):
        d = segment(f'gen_{which}', 'sequential_seeded', 1); ok(d)
        other = d / which
        if not other.exists(): shutil.copy(d / 'confout.manifest', other)
        set_generation(other, 50)
        (d / 'run').mkdir()
        ok(d)
        got = int(manifest(d)[0]['g'])
        if got != 51: bad.append(f'generation beside {which} naming 50: {got}')
    # Both manifests equal, as after a kill between the copy and the rename.
    d = segment('gen_same', 'sequential_seeded', 1); ok(d)
    shutil.copy(d / 'confout.manifest', d / 'confout.manifest.previous')
    ok(d)
    bad += all_named(d, 'gen_same')
    for what, content_ in (('empty', ''), ('cut', 'ALF-restart-manifest 1\n')):
        for which in ('confout.manifest', 'confout.manifest.previous'):
            d = segment(f'damaged_{what}_{which}', 'sequential_seeded', 1); ok(d)
            (d / which).write_text(content_)
            # Refused at the start: no bin reaches the measurement files either.
            before = snapshot(d)
            rc, out = run(d)
            if rc in (0, None) or 'damaged or empty' not in out: bad.append(f'{what} {which}: rc={rc} {out[-300:]}')
            if snapshot(d) != before: bad.append(f'{what} {which}: files changed')
    # A fresh start must refuse even an empty output manifest. A legacy continuation still ignores it.
    for name, generator in (('damaged_philox', True), ('damaged_default', False), ('damaged_legacy', False)):
        d = folder(name, 'sequential')
        if generator: philox(d)
        if name == 'damaged_legacy': ok(d); shift(d)
        (d / 'confout.manifest').write_text('')
        before = snapshot(d)
        rc, out = run(d)
        if name != 'damaged_legacy':
            if rc in (0, None) or 'damaged or empty' not in out: bad.append(f'{name}: rc={rc} {out[-300:]}')
            if snapshot(d) != before: bad.append(f'{name}: files changed')
        elif rc != 0 or (d / 'confout.manifest').read_text() != '': bad.append(f'{name}: rc={rc} {out[-300:]}')
    return bad

def t_full_library():
    """The full disk of restart_kill.c does not depend on how a runtime writes: descriptors and stdio streams."""
    if sys.platform == 'darwin': return []
    probe = TMP / 'restart_full_probe'
    source = str(Path(__file__).resolve().parent / 'restart_full_probe.c')
    cc = sp.run([os.environ.get('CC', 'cc'), source, '-o', str(probe)], capture_output=True, text=True, timeout=120)
    if cc.returncode: return [f'restart_full_probe.c does not compile: {cc.stderr[-500:]}']
    bad = []
    for way in ('write', 'pwrite', 'writev', 'fwrite', 'fputc', 'fflush'):
        target = TMP / f'probe_{way}'
        for full in (False, True):
            env = dict(os.environ, LD_PRELOAD=kill_library(), ALF_FULL=f'probe_{way}') if full else None
            p = sp.run([str(probe), way, str(target)], env=env, capture_output=True, text=True, timeout=60)
            size = target.stat().st_size
            if not full:
                if p.returncode or not size: bad.append(f'probe {way}: rc={p.returncode}, {size} bytes without a fault')
            elif 'ALF_FULL fired' not in p.stderr: bad.append(f'probe {way}: the fault did not fire')
            elif p.returncode != 1 or size: bad.append(f'probe {way}: rc={p.returncode}, {size} bytes on a full disk')
        for fault, want in (('ALF_SHORT', b'01234'), ('ALF_GARBLE', b'0123456780')):
            env = dict(os.environ, LD_PRELOAD=kill_library(), **{fault: f'probe_{way}'})
            p = sp.run([str(probe), way, str(target)], env=env, capture_output=True, text=True, timeout=60)
            if f'{fault} fired' not in p.stderr: bad.append(f'probe {way} {fault}: the fault did not fire')
            elif p.returncode or target.read_bytes() != want:
                bad.append(f'probe {way} {fault}: rc={p.returncode}, {target.read_bytes()!r}')
    return bad

def t_no_fsync():
    """Where fsync fails, a run with plain checkpoints goes on as it did before; a restart set is not published."""
    if sys.platform == 'darwin': return []
    bad = []
    d = folder('nosync_record', 'langevin')
    rc, out = run(d, env={'LD_PRELOAD': kill_library(), 'ALF_NOSYNC': 'Langevin_step_0.tmp'})
    if 'ALF_NOSYNC fired' not in out: bad.append('record: the fault did not fire')
    elif rc != 0 or not (d / 'Langevin_step_0').is_file(): bad.append(f'record: rc={rc}: {out[-400:]}')
    d = segment('nosync_set', 'sequential_seeded', 2)
    one = segment('nosync_set_one', 'sequential_seeded', 1); ok(one)
    for f in one.glob('confout*'): shutil.copy(f, d / f.name)
    published = (d / 'confout.manifest').read_bytes()
    rc, out = run(d, env={'LD_PRELOAD': kill_library(), 'ALF_NOSYNC': 'confout.manifest.tmp'})
    if 'ALF_NOSYNC fired' not in out: bad.append('set: the fault did not fire')
    elif rc in (0, None) or 'ERROR: restart set' not in out: bad.append(f'set: rc={rc}: {out[-400:]}')
    if (d / 'confout.manifest').read_bytes() != published: bad.append('set: confout.manifest changed')
    return bad

def t_damaged_write():
    """A file that is written in part, or wrongly, without any call failing: it is read back, nothing is published."""
    if sys.platform == 'darwin': return []
    bad = []
    for fault in ('ALF_SHORT', 'ALF_GARBLE'):
        for name in ('set', 'manifest', 'previous', 'step'):
            # A changed byte of an HDF5 file need not be one that holds anything.
            if H5 and name == 'set' and fault == 'ALF_GARBLE': continue
            tag = f'{fault[4:].lower()}_{name}'
            if name == 'step':
                d = folder(tag, 'langevin')
                target, published, word = 'Langevin_step_0.tmp', None, 'cannot write'
            else:
                d = segment(tag, 'sequential_seeded', 2)
                one = segment(f'{tag}_one', 'sequential_seeded', 1); ok(one)
                for f in one.glob('confout*'): shutil.copy(f, d / f.name)
                g = int(manifest(d)[0]['g']) + 1
                target = {'set': f'.g{g}{H5}', 'manifest': 'confout.manifest.tmp',
                          'previous': 'confout.manifest.previous.tmp'}[name]
                published, word = (d / 'confout.manifest').read_bytes(), 'ERROR: restart set'
            rc, out = run(d, env={'LD_PRELOAD': kill_library(), fault: target})
            if f'{fault} fired' not in out: bad.append(f'{tag}: the fault did not fire')
            if rc in (0, None) or word not in out: bad.append(f'{tag}: rc={rc}: {out[-400:]}')
            if published is not None:
                if (d / 'confout.manifest').read_bytes() != published: bad.append(f'{tag}: confout.manifest changed')
                bad += all_named(d, tag)
    return bad

def t_full_disk():
    """A disk that is full at any file of a publication stops all ranks; the published set stays."""
    if sys.platform == 'darwin': return []      # the test library replaces write() on Linux only
    bad = []
    for name in ('set', 'set_last_rank', 'manifest', 'previous'):
        d = segment(f'full_{name}', 'sequential_seeded', 2)
        first = segment(f'full_{name}_one', 'sequential_seeded', 1); ok(first)
        for f in first.glob('confout*'): shutil.copy(f, d / f.name)
        g = int(manifest(d)[0]['g']) + 1
        target = {'set': f'.g{g}{H5}', 'set_last_rank': f'confout_{NP - 1}.g{g}{H5}',
                  'manifest': 'confout.manifest.tmp', 'previous': 'confout.manifest.previous.tmp'}[name]
        published = (d / 'confout.manifest').read_bytes()
        rc, out = run(d, env={'LD_PRELOAD': kill_library(), 'ALF_FULL': target})
        if 'ALF_FULL fired' not in out: bad.append(f'full {name}: the fault did not fire')
        if rc in (0, None): bad.append(f'full {name}: rc={rc}: {out[-400:]}')
        if (d / 'confout.manifest').read_bytes() != published: bad.append(f'full {name}: confout.manifest changed')
        bad += all_named(d, f'full {name}')
    # The step record of a legacy Langevin run is checked the same way.
    d = folder('full_step', 'langevin')
    rc, out = run(d, env={'LD_PRELOAD': kill_library(), 'ALF_FULL': 'Langevin_step_0.tmp'})
    if 'ALF_FULL fired' not in out: bad.append('full step record: the fault did not fire')
    if rc in (0, None) or 'cannot write' not in out: bad.append(f'full step record: rc={rc}: {out[-400:]}')
    return bad

def t_order():
    """Each file is synced before the rename that publishes it, the folder after it."""
    if sys.platform == 'darwin': return []
    d = segment('order', 'sequential_seeded', 1)
    log = TMP / 'order.log'
    rc, out = run(d, env={'LD_PRELOAD': kill_library(), 'ALF_TRACE': str(log)})
    if rc != 0: return [f'order: rc={rc} {out[-300:]}']
    events = [l.split(' ', 1) for l in log.read_text().splitlines()]
    def where(kind, end):
        return [i for i, (k, p) in enumerate(events) if k == kind and p.endswith(end)]
    bad = []
    publish = where('rename', 'confout.manifest.tmp')
    if not publish: return [f'order: no publication: {events}']
    files = [where('sync', f.name) for f in named(d, 'confout.manifest')]
    if not all(f and f[0] < publish[0] for f in files): bad.append('order: a set file is not synced before the manifest')
    synced = where('sync', 'confout.manifest.tmp')
    if not synced or synced[0] > publish[0]: bad.append('order: the manifest is renamed before it is synced')
    folder_sync = [i for i, (k, p) in enumerate(events) if k == 'sync' and p.endswith('order')]
    if not any(i > publish[0] for i in folder_sync): bad.append('order: the folder is not synced after the rename')
    if not any(files[-1][0] < i < publish[0] for i in folder_sync):
        bad.append('order: the folder is not synced between the set files and the manifest')
    return bad

def t_script_reads_alf():
    """The manifest out_to_in.sh moves here was written by ALF.out itself."""
    d = TMP / 'script'; shutil.copytree(TMP / 'sequential_set', d)
    written = (d / 'confout.manifest').read_bytes()
    shift(d)
    bad = []
    if (d / 'confin.manifest').read_bytes() != written: bad.append('script: confin.manifest is not the manifest ALF wrote')
    missing = [f.name for f in named(d, 'confin.manifest', 'confin') if not f.exists()]
    if missing: bad.append(f'script: not moved: {missing}')
    ok(d)
    return bad

# info (and info_git in a build from a Git checkout) log every start, also a refused one.
def snapshot(d): return sorted((str(f.relative_to(d)), f.read_bytes()) for f in d.rglob('*') if f.is_file() and f.name not in ('RUNNING', 'info', 'info_git'))

def refused(name, change, *words, kind='sequential'):
    """A broken input stops with one message and changes nothing."""
    d = TMP / name; shutil.copytree(TMP / f'{kind}_set', d)
    shift(d); change(d)
    before = snapshot(d)
    rc, out = run(d)
    bad = []
    if rc in (0, None): bad.append(f'{name}: rc={rc}')
    for w in words:
        if w not in out: bad.append(f'{name}: no "{w}" in: ' + ' | '.join(out.strip().splitlines()[-6:])[-400:])
    after = snapshot(d)
    if after != before: bad.append(f"{name}: files changed: {sorted({n for n, _ in set(after) ^ set(before)})}")
    return bad

def first(d): return named(d, 'confin.manifest', 'confin')[-1]
def flip(path):
    b = bytearray(path.read_bytes()); b[len(b) // 2] ^= 1; path.write_bytes(bytes(b))
def edit(d, old, new): (d / 'parameters').write_text((d / 'parameters').read_text().replace(old, new))

def t_refusals():
    return (refused('missing', lambda d: first(d).unlink(), 'missing or changed')
            + refused('changed', lambda d: flip(first(d)), 'missing or changed')
            + refused('cut', lambda d: (d / 'confin.manifest').write_text((d / 'confin.manifest').read_text()[:-4]), 'damaged or incomplete')
            + refused('unnamed', lambda d: (d / 'confin.manifest').unlink(), 'no confin.manifest')
            + refused('both', lambda d: (d / 'confin_0').write_text('x\n'), 'both confin.manifest')
            + refused('model', lambda d: edit(d, 'ham_U = 4.0', 'ham_U = 5.0'), 'cannot continue from')
            + refused('philox', philox, 'conflicts'))

def philox(d):
    (d / 'acceleration').write_text('&ACCEL\nrng = "philox"\n/\n')
    edit(d, '&VAR_QMC\n', "&VAR_QMC\nAccel_file = 'acceleration'\n")

def count(field, value):
    """Give the last owner line of confin.manifest another counter."""
    def change(d):
        lines = (d / 'confin.manifest').read_text().splitlines()
        words = lines[-2].split(); words[field] = str(value); lines[-2] = ' '.join(words)
        (d / 'confin.manifest').write_text('\n'.join(lines) + '\n')
    return change

def suffix_of(field, extra):
    """Append to a field of the last owner line of confin.manifest."""
    def change(d):
        lines = (d / 'confin.manifest').read_text().splitlines()
        words = lines[-2].split(); words[field] += extra; lines[-2] = ' '.join(words)
        (d / 'confin.manifest').write_text('\n'.join(lines) + '\n')
    return change

def t_counter_checks():
    """Counters no schedule can give are refused before anything is read further."""
    BINS, SWEEPS, EQUAL, TAU = 8, 9, 10, 11
    def both(*changes):
        def change(d):
            for c in changes: c(d)
        return change
    bad = []
    if NP > 1: return bad      # walkers of one group must agree anyway; one line is enough for the values
    bad += refused('bins_over_sweeps', both(count(BINS, 2), count(SWEEPS, 1)), 'impossible counters')
    bad += refused('negative', count(EQUAL, -1), 'impossible counters')
    # bins is lowered too, so that only the rule named here is broken.
    bad += refused('no_sweeps', both(count(BINS, 0), count(SWEEPS, 0), count(EQUAL, 4), count(TAU, 0)), 'impossible counters')
    bad += refused('tau_over', both(count(BINS, 2), count(SWEEPS, 2), count(TAU, 5)), 'impossible counters')
    bad += refused('digest_tail', lambda d: (d / 'confin.manifest').write_text(
        re.sub(r'( [0-9A-F]{16})', r'\1ZZ', (d / 'confin.manifest').read_text())), 'damaged or incomplete')
    bad += refused('folder_form', count(4, './.'), 'does not describe one complete set')
    # A list-directed read takes "6,9" for 6: only digits are accepted.
    bad += refused('not_digits', suffix_of(SWEEPS, ',9'), 'damaged or incomplete')
    return bad

# Every place that measures: (parameters after NSweep, VAR_Model_Generic addition)
WINDOW = ', LOBS_ST = 3, LOBS_EN = 8'
PROJECTOR = 'Projector = .true., Theta = 0.5, '
SCHEDULES = {
    'seq_window': ('sequential', ', Ltau = 1' + WINDOW, ''),
    'seq_ltau0': ('sequential', ', Ltau = 0', ''),
    'seq_projector': ('sequential', '', PROJECTOR),
    'seq_projector_end': ('sequential', ', Nwrap = 8', PROJECTOR),
    'langevin_tau': ('langevin', ', Ltau = 1' + WINDOW, ''),
    # Legal input: Langevin switches the MALA moves off.
    'langevin_mala': ('langevin', ', Global_MALA_moves = .true., N_Global_MALA_sweeps = 1, Ltau = 1, '
                      'Delta_t_MALA_global = 0.1, Max_Force_MALA_global = 1.5', ''),
    'langevin_projector': ('langevin', ', Ltau = 1', PROJECTOR),
    'langevin_projector0': ('langevin', ', Ltau = 0', PROJECTOR),
    'hmc_sweeps': ('hmc', ', N_HMC_sweeps = 3, Ltau = 0' + WINDOW, ''),
    'hmc_tau': ('hmc', ', N_HMC_sweeps = 2, Ltau = 1' + WINDOW, ''),
    'hmc_sequential': ('hmc', ', Sequential = .true., N_HMC_sweeps = 2, Ltau = 1', ''),
    'hmc_mala': ('hmc', ', Global_MALA_moves = .true., N_Global_MALA_sweeps = 2, Ltau = 1, '
                        'Delta_t_MALA_global = 0.1, Max_Force_MALA_global = 1.5', ''),
    'mala_sweeps': ('mala', ', N_Global_MALA_sweeps = 3, Ltau = 1' + WINDOW, ''),
    'mala_alone': ('mala', ', Sequential = .false., Ltau = 1', ''),
    'mala_alone0': ('mala', ', Sequential = .false., Ltau = 0', ''),
}

def t_schedules():
    """ALF.out compares its counters with its schedule before it publishes; every scheme passes that."""
    bad = []
    for name, (kind, qmc, model) in SCHEDULES.items():
        d = TMP / f'sched_{name}'; d.mkdir()
        text = params(kind).replace('NBin = 1', 'NBin = 2')
        # A later entry wins in a namelist.
        head, tail = text.split('&VAR_QMC\n')
        text = head + '&VAR_QMC\n' + tail.replace('\n/\n', qmc + '\n/\n', 1)
        text = text.replace('Checkerboard', model + 'Checkerboard')
        (d / 'parameters').write_text(text)
        (d / 'seeds').write_text(SEEDS)
        try:
            ok(d)
            made = as_set(d, f'sched_{name}_set', kind)
            adopt(d, made); shift(d); ok(d)
            got = manifest(d)
            if any(o['bins'] != '2' or o['sweeps'] != str(2 * NSWEEP) for o in got):
                bad.append(f'{name}: counters {got}')
        except Failed as e:
            bad.append(f'{name}: {e}')
    return bad

def t_miscount():
    """A counter that differs from the schedule stops the publication; no manifest is written."""
    d = TMP / 'miscount'; shutil.copytree(TMP / 'sequential_legacy', d)
    shift(d)
    launch = a.mpiexec.split() + ['-n', str(NP)] if a.mpiexec else []
    p = sp.run(launch + [SEED, 'miscount'], cwd=d, capture_output=True, text=True, timeout=90)
    out = p.stdout + p.stderr
    bad = []
    if p.returncode == 0: bad.append('miscount: rc=0')
    if 'differ from the schedule' not in out: bad.append('miscount: no message: ' + out.strip()[-300:])
    if list(d.glob('confout*')): bad.append(f"miscount: written: {[f.name for f in d.glob('confout*')]}")
    return bad

# PARALLEL_PARAMS: two parameter sets publish one restart set.
def two_sets(name):
    d = TMP / name; d.mkdir()
    temp = '&VAR_TEMP\nN_exchange_steps = 0, N_Tempering_frequency = 10, mpi_per_parameter_set = 1\n/\n'
    (d / 'parameters').write_text(params('sequential', ', Ltau = 1') + temp)
    (d / 'seeds').write_text(SEEDS)
    for g in (0, 1):
        (d / f'Temp_{g}').mkdir()
        (d / f'Temp_{g}' / 'parameters').write_text(params('sequential', ', Ltau = 1'))
    return d

def two_seeded(name):
    """A folder whose input is a set of both parameter sets, and the legacy folder it was made from."""
    legacy = two_sets(f'{name}_legacy'); ok(legacy)
    d = TMP / name; shutil.copytree(legacy, d)
    shift(d); ok(d, SEED); shift(d)
    return d, legacy

def setting(d, g, key, value):
    f = d / f'Temp_{g}' / 'parameters'
    text = f.read_text()
    text, n = re.subn(rf'{key} = [0-9.]+', f'{key} = {value}', text)
    if not n: text = text.replace('&VAR_QMC\n', f'&VAR_QMC\n{key} = {value},\n')
    f.write_text(text)

def t_sets_chain():
    d, legacy = two_seeded('pp_chain')
    shift(legacy); ok(legacy); ok(d)
    bad = [f'set {g}: measurements differ' for g in (0, 1) if measurements(d / f'Temp_{g}') != measurements(legacy / f'Temp_{g}')]
    got = [(o['folder'], o['bins']) for o in manifest(d)]
    if got != [('Temp_0', '1'), ('Temp_1', '1')]: bad.append(f'manifest: {got}')
    return bad

def t_sets_nbin():
    d, _ = two_seeded('pp_nbin')
    setting(d, 1, 'NBin', 2)
    before = snapshot(d)
    rc, out = run(d)
    bad = [] if rc not in (0, None) and 'NBin differs between parameter sets' in out else [f'NBin: rc={rc}: {out[-400:]}']
    if snapshot(d) != before: bad.append('NBin: files changed')
    return bad

def t_sets_cpu_max():
    """The time limit of the faster-to-stop set ends both after the same bin: they publish one set together."""
    d, _ = two_seeded('pp_cpu_max')
    for g, sweeps in ((0, 2), (1, 100)): setting(d, g, 'NSweep', sweeps)
    # ALF stops when less than 1.5 bins fit. The limits follow the time of a run with one bin on this machine.
    one = TMP / 'pp_cpu_max_one'; shutil.copytree(d, one)
    start = time.monotonic(); ok(one)
    seconds = max(time.monotonic() - start, 0.5)
    for g, factor in ((0, 4), (1, 8)): setting(d, g, 'CPU_MAX', f'{factor * seconds / 3600:.7f}')
    rc, out = run(d, timeout=60 + 20 * seconds)
    if rc != 0: return [f'CPU_MAX: rc={rc}: {out[-400:]}']
    bins = [int(o['bins']) for o in manifest(d)]
    return [] if bins[0] == bins[1] > 1 else [f'CPU_MAX: bins {bins}']

def t_sets_bin_fails():
    """A bin that one parameter set cannot append is taken back by all: they publish one set together."""
    if not H5: return []
    d, _ = two_seeded('pp_bin_fails')
    h5mini.tool('freeze', d / 'Temp_1' / 'data.h5', 'Ener_scal/obser')    # this dataset can not grow any more
    before = [h5mini.datasets(d / f'Temp_{g}' / 'data.h5') for g in (0, 1)]
    rc, out = run(d, timeout=60)
    bad = [] if rc not in (0, None) and 'no checkpoint is written' in out else [f'bin fails: rc={rc}: {out[-400:]}']
    if (d / 'confout.manifest').exists(): bad.append('bin fails: a set was published')
    bad += [f'bin fails: Temp_{g}/data.h5 changed' for g in (0, 1) if h5mini.datasets(d / f'Temp_{g}' / 'data.h5') != before[g]]
    return bad

def kill_library():
    lib = TMP / 'restart_kill.so'
    flags = ['-dynamiclib'] if sys.platform == 'darwin' else ['-shared', '-fPIC', '-ldl']
    source = str(Path(__file__).resolve().parent / 'restart_kill.c')
    if not lib.exists():
        cc = sp.run([os.environ.get('CC', 'cc'), source, '-o', str(lib)] + flags, capture_output=True, text=True, timeout=120)
        if cc.returncode: raise Failed(f'restart_kill.c does not compile: {cc.stderr[-500:]}')
    return str(lib)

def killed(d, point):
    """ALF.out in d, killed at point; its user removes RUNNING afterwards."""
    preload = 'DYLD_INSERT_LIBRARIES' if sys.platform == 'darwin' else 'LD_PRELOAD'
    rc, out = run(d, env={preload: kill_library(), 'ALF_KILL': point})
    if 'ALF_KILL fired' not in out: raise Failed(f'{d.name}: the fault did not fire at {point}: rc={rc}: ' + out[-400:])
    if rc in (0, None):
        raise Failed(f'{d.name}: not killed at {point}: rc={rc}: ' + ' | '.join(out.strip().splitlines()[-6:])[-500:])
    (d / 'RUNNING').unlink(missing_ok=True)

def segment(name, source, bins):
    """A folder with the set of source as input and bins bins to run."""
    d = TMP / name
    if source is not None: shutil.copytree(TMP / source, d)
    shift(d)
    nbin(d, bins)
    return d

def nbin(d, bins):
    text = (d / 'parameters').read_text()
    (d / 'parameters').write_text(re.sub(r'NBin = \d+', f'NBin = {bins}', text))

def reference(kind, bins):
    """The set after bins uninterrupted bins from the seeded set."""
    d = TMP / f'ref_{kind}_{bins}'
    if not d.exists():
        d = segment(d.name, f'{kind}_seeded', bins); ok(d)
    return d

def same_state(d, want, name):
    bad = []
    for x, y, u, v in zip(named(d, 'confout.manifest'), named(want, 'confout.manifest'), manifest(d), manifest(want)):
        if content(x) != content(y): bad.append(f'{name}: {x.name} differs from the uninterrupted run')
        counts = lambda o: [o[k] for k in ('bins', 'sweeps', 'equal', 'tau')]
        if counts(u) != counts(v): bad.append(f'{name}: counts {counts(u)}, uninterrupted {counts(v)}')
    return bad

# The rows of the publication table: (kill point in a run of three bins, bins of the set that survives)
H5 = '.h5' if a.h5tool else ''
KILLS = {
    'writing': (f'sync:.g4{H5}:1', 2),           # in 1: a file of the new set is not yet synced
    'written': ('rename:confout.manifest.previous.tmp:2', 2),   # between 1 and 3
    'unrenamed': ('rename:confout.manifest.tmp:3', 2),          # in 3 before the rename
    'unsynced': ('renamed:confout.manifest.tmp:3', 3),          # renamed, folder not synced
    # the root removes .g2 once before writing and later the NP files only the older manifest names
    'deleting': (f'remove:.g2{H5}:{NP + 1}', 2),
    'first': ('rename:confout.manifest.tmp:1', 0),              # first publication: no manifest yet
}

def t_kill_first_set():
    """The first manifest was renamed just before the kill. The user has cleared the stale lock."""
    d = folder('first_set', 'sequential'); philox(d)
    killed(d, 'renamed:confout.manifest.tmp:1')
    if not (d / 'confout.manifest').exists(): return ['first set was not published']
    before = snapshot(d)
    rc, out = run(d)
    if rc in (0, None) or 'confout.manifest' not in out or 'out_to_in.sh' not in out:
        return [f'after first publication: rc={rc}: {out[-500:]}']
    if (d / 'RUNNING').exists() or snapshot(d) != before: return ['first publication: files changed']
    shift(d); ok(d)
    return [] if all(o['bins'] == '2' for o in manifest(d)) else ['did not continue the first set']

def t_kills():
    """Every row of the table: the next run takes a complete set and continues it as the uninterrupted run does."""
    bad = []
    for name, (point, bins) in KILLS.items():
        d = segment(f'kill_{name}', 'sequential_seeded', 3)
        try:
            killed(d, point)
            published = (d / 'confout.manifest').exists()
            if published != (bins > 0): bad.append(f'{name}: confout.manifest exists: {published}')
            if name == 'writing':
                for f in d.glob(f'confout_*.g4{H5}'): f.write_bytes(f.read_bytes()[:f.stat().st_size // 2])
            shift(d); nbin(d, 1); ok(d)
            bad += same_state(d, reference('sequential', bins + 1), name)
        except Failed as e:
            bad.append(f'{name}: {e}')
    return bad

def t_kill_chain(kind):
    """Four segments with the real script, one killed before its first checkpoint, one while publishing."""
    d = segment(f'long_{kind}', f'{kind}_seeded', 3)
    ok(d)
    files = lambda: sorted(f.name for f in d.glob('conf*'))
    shift(d); ok(d); shift(d)
    settled = len(files())
    killed(d, 'sync::1')          # before the first checkpoint is complete
    shift(d)
    killed(d, 'rename:confout.manifest.tmp:3')
    bad = []
    shift(d); ok(d)
    shift(d); ok(d)
    got = manifest(d)
    # 3 + 3, none, 2 of the third publication that did not happen, 3 + 3 bins
    if any(o['bins'] != '14' for o in got): bad.append(f'long {kind}: bins {[o["bins"] for o in got]}')
    bad += same_state(d, reference(kind, 14), f'long_{kind}')
    shift(d)
    if len(files()) > settled: bad.append(f'long {kind}: files pile up: {settled} -> {files()}')
    return bad

def t_way_out():
    """A file that no longer matches its manifest but still holds a record (a rewritten HDF5 file): the
    refusal names the import, and that works."""
    d = TMP / 'way_out'; shutil.copytree(TMP / 'sequential_set', d)
    shift(d)
    files = named(d, 'confin.manifest', 'confin')
    count(7, '0' * 16)(d)      # the manifest's digest of the last file no longer fits its bytes
    rc, out = run(d)
    bad = [] if rc not in (0, None) and 'Restart_import_configuration=.true.' in out else [f'way out: rc={rc}, not named']
    (d / 'confin.manifest').unlink()
    for f in files: f.rename(f.with_name(re.sub(r'\.g\d+', '', f.name)))
    for f in d.iterdir():
        if f.name.endswith(('_scal', '_eq', '_tau')) or f.name in ('data.h5', 'info', 'confout.manifest.previous'): f.unlink()
    nbin(d, 1)
    edit(d, 'NBin = 1', 'NBin = 1, Restart_import_configuration = .true.')
    ok(d)
    return bad

def commands(out, after):
    """The indented commands a script printed below the line holding `after`."""
    lines = out.splitlines()
    at = next((i for i, x in enumerate(lines) if after in x), len(lines))
    got = []
    for x in lines[at + 1:]:
        if not x.startswith('  '): break
        got.append(x.strip())
    return got

def t_ways_out():
    """What out_to_in.sh prints works as it stands: the two ways out of its refusal, and the way back to a set
    it has set aside."""
    if not (TMP / 'walkers2_set').exists(): t_owners()
    base = TMP / 'ways'; shutil.copytree(TMP / 'walkers2_set', base)
    # The script prints its own invocation ($0). Copy it into the run folder and use its absolute path.
    script = Path(OUT_TO_IN).name
    shutil.copy(OUT_TO_IN, base / script)
    shift(base)
    for f in base.iterdir():
        if f.name.endswith(('_scal', '_eq', '_tau')) or f.name in ('data.h5', 'info'): f.unlink()
    plain = sorted((TMP / 'walkers2_legacy').glob(f'confout_[0-9]{H5}')) or sorted((TMP / 'walkers2_seeded').glob(f'confin_[0-9]{H5}'))
    bad = []
    def follow(d, name, out, word):
        cmds = commands(out, word)
        if not cmds: bad.append(f'{name}: no commands below "{word}": {out[-600:]}'); return False
        p = sp.run(['bash', '-e', '-c', '\n'.join(cmds)], cwd=d, capture_output=True, text=True, timeout=60)
        if p.returncode: bad.append(f'{name}: {cmds} rc={p.returncode} {p.stderr[-300:]}'); return False
        if name == 'plain':
            for f in plain:
                if (d / f.name.replace('confout', 'confin')).read_bytes() != f.read_bytes():
                    bad.append(f'{name}: the plain checkpoint {f.name} did not become the input')
        elif (d / 'confin.manifest').read_bytes() != (base / 'confin.manifest').read_bytes():
            bad.append(f'{name}: the restart set did not stay the input')
        rc, said = run(d)
        if rc != 0: bad.append(f'{name}: ALF.out after {cmds}: rc={rc} {said[-400:]}'); return False
        return True

    for way, word in (('set', 'continue from the set'), ('plain', 'continue from them')):
        d = TMP / f'way out {way}'; shutil.copytree(base, d)
        for f in plain: shutil.copy(f, d / f.name.replace('confin', 'confout'))
        # A file a user moved away before must survive.
        for f in plain: (d / ('unused.' + f.name.replace('confin', 'confout'))).write_text('kept')
        (d / 'unused.confin.manifest').write_text('kept')
        rc, out = try_shift(d, (d / script).resolve())
        if rc == 0: bad.append(f'{way}: the script did not refuse'); continue
        if follow(d, way, out, word):
            kept = [f.read_bytes() for f in d.glob('unused.*') if f.read_bytes() == b'kept']
            if len(kept) != len(plain) + 1: bad.append(f'{way}: an earlier unused.* file was overwritten')

    # Back to a set that was set aside: after plain output replaced it, and after a newer set did.
    for way in ('after_plain', 'after_set'):
        d = TMP / f'back to {way}'; shutil.copytree(base, d)
        old = (d / 'confin.manifest').read_bytes()
        if way == 'after_plain':
            switch_import(d, True); ok(d); switch_import(d, False)
        else:
            ok(d)
        rc, out = try_shift(d, (d / script).resolve())
        if rc: bad.append(f'{way}: out_to_in rc={rc} {out[-300:]}'); continue
        if 'next replacement removes it' not in out: bad.append(f'{way}: not told that the next replacement removes it')
        cmds = commands(out, 'go back')
        if not cmds: bad.append(f'{way}: no commands to go back: {out[-600:]}'); continue
        p = sp.run(['bash', '-e', '-c', '\n'.join(cmds)], cwd=d, capture_output=True, text=True, timeout=60)
        if p.returncode or (d / 'confin.manifest').read_bytes() != old:
            bad.append(f'{way}: {cmds} rc={p.returncode}: the old set is not the input {p.stderr[-300:]}'); continue
        rc, said = run(d)
        if rc != 0: bad.append(f'{way}: ALF.out after going back: rc={rc} {said[-400:]}')
    return bad

def t_import():
    """A configuration import takes its fields from a set and writes legacy checkpoints."""
    d = TMP / 'import'; shutil.copytree(TMP / 'sequential_set', d)
    shift(d)
    for f in d.iterdir():
        if f.name.endswith(('_scal', '_eq', '_tau')) or f.name in ('data.h5', 'info'): f.unlink()
    edit(d, 'NBin = 1', 'NBin = 1, Restart_import_configuration = .true.')
    ok(d)
    bad = []
    if 'format=v2' not in (d / 'info').read_text(): bad.append('import: info does not name a v2 source')
    if not list(d.glob('confout_0')) + list(d.glob('confout_0.h5')): bad.append('import: no legacy checkpoint')
    if list(d.glob('confout.manifest')) and manifest(d)[0]['bins'] != '1': bad.append('import: published a set')
    return bad

def try_shift(d, script=OUT_TO_IN):
    p = sp.run(['bash', script], cwd=d, capture_output=True, text=True, timeout=60)
    return p.returncode, p.stdout + p.stderr

def switch_import(d, on):
    text = ', Restart_import_configuration = .true.'
    edit(d, *(('NBin = 1', 'NBin = 1' + text) if on else (text, '')))

def t_script_and_alf():
    """out_to_in.sh replaces a set only by output that is known to be newer and complete; ALF goes on from
    what it leaves."""
    if not (TMP / 'walkers2_set').exists(): t_owners()
    base = TMP / 'safety'; shutil.copytree(TMP / 'walkers2_set', base)
    shift(base)
    for f in base.iterdir():
        if f.name.endswith(('_scal', '_eq', '_tau')) or f.name in ('data.h5', 'info'): f.unlink()
    plain = sorted((TMP / 'walkers2_legacy').glob(f'confout_[0-9]{H5}')) or sorted((TMP / 'walkers2_seeded').glob(f'confin_[0-9]{H5}'))
    bad = []
    def stopped(d, name, word):
        before = snapshot(d)
        rc, out = try_shift(d)
        if rc == 0 or word not in out: bad.append(f'{name}: out_to_in rc={rc} {out[-300:]}')
        if snapshot(d) != before: bad.append(f'{name}: out_to_in changed files')

    # Old plain output beside the set.
    d = TMP / 'stale'; shutil.copytree(base, d)
    for f in plain: shutil.copy(f, d / f.name.replace('confin', 'confout'))
    stopped(d, 'stale', 'may be older')
    # An import beside it would make it look new: ALF refuses.
    switch_import(d, True)
    before = snapshot(d)
    rc, out = run(d)
    if rc in (0, None) or 'plain confout' not in out or snapshot(d) != before:
        bad.append(f'import beside plain output: rc={rc} {out[-300:]}')
    switch_import(d, False)
    for f in d.glob('confout_*'): f.unlink()
    ok(d)

    # An import whose output lost one walker, as after a kill between two ranks.
    d = TMP / 'half'; shutil.copytree(base, d)
    switch_import(d, True); ok(d); switch_import(d, False)
    if not (d / 'confin.manifest.imported').exists(): return bad + ['import: no confin.manifest.imported']
    last = sorted(d.glob(f'confout_[0-9]{H5}'))[-1]
    half = TMP / 'half_import'; shutil.copytree(d, half)
    last.unlink()
    stopped(d, 'half', 'missing')
    for f in d.glob('confout_*'): f.unlink()
    ok(d)

    # The complete import replaces the set, which stays beside it.
    set_files = sorted(f.name for f in half.glob('confin_*.g*'))
    rc, out = try_shift(half)
    if rc: return bad + [f'import then out_to_in: rc={rc} {out[-300:]}']
    kept = sorted(f.name for f in half.glob('replaced.confin_*.g*'))
    if kept != ['replaced.' + n for n in set_files] or not (half / 'replaced.confin.manifest').exists():
        bad.append(f'the replaced set is not set aside: {kept}')
    ok(half)
    if 'input=legacy' not in (half / 'info').read_text(): bad.append('import then continue: not from the plain files')

    # An empty marker and nothing to move.
    d = TMP / 'marker'; shutil.copytree(base, d)
    (d / 'out_to_in.pending').write_text('')
    rc, out = try_shift(d)
    if rc or (d / 'out_to_in.pending').exists() or not (d / 'confin.manifest').exists():
        bad.append(f'empty marker: rc={rc} {out[-300:]}')
    ok(d)
    return bad

TESTS = [(f'chain_{k}', lambda k=k: t_chain(k)) for k in KINDS if k != 'walkers2']
TESTS += [('script_reads_alf', t_script_reads_alf), ('refusals', t_refusals), ('counter_checks', t_counter_checks),
          ('way_out', t_way_out), ('owners', t_owners), ('generation', t_generation), ('full_library', t_full_library), ('full_disk', t_full_disk),
          ('damaged_write', t_damaged_write), ('no_fsync', t_no_fsync),
          ('order', t_order), ('script_and_alf', t_script_and_alf), ('ways_out', t_ways_out), ('miscount', t_miscount), ('kills', t_kills), ('kill_first_set', t_kill_first_set),
          ('kill_chain', lambda: t_kill_chain('sequential') + t_kill_chain('langevin')), ('schedules', t_schedules), ('import', t_import)]

if a.sets: TESTS = [('sets_chain', t_sets_chain), ('sets_nbin', t_sets_nbin), ('sets_cpu_max', t_sets_cpu_max), ('sets_bin_fails', t_sets_bin_fails)]

failures = []
for name, test in TESTS:
    if a.only and name not in a.only: continue
    try: bad = test()
    except (Failed, OSError, KeyError, IndexError, sp.TimeoutExpired) as e: bad = [f'{name}: {type(e).__name__}: {e}']
    print(('ok   ' if not bad else 'FAIL ') + name, flush=True)
    failures += bad
for f in failures: print('  ' + f)
if failures: sys.exit(f'FAIL: restart sets ({len(failures)} problems), kept in {TMP}')
if not a.keep: shutil.rmtree(TMP)
print('PASS: restart sets')
