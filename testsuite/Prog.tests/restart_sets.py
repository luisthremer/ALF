#!/usr/bin/env python3
"""#373: ALF.out continues a restart set exactly as it continues the legacy checkpoint of the same state.
usage: restart_sets.py <ALF.out> <restart-seed> <out_to_in.sh> [--mpiexec "<launcher and flags>"] [--h5tool P] [--only NAME ...]
--sets (PARALLEL_PARAMS or TEMPERING, with out_to_in_temper.sh): only cases for two parameter sets.
Reference: legacy chains of ALF.out. restart-seed (test tool) turns the first legacy checkpoint into a set; from
then on ALF.out reads that set directly. Fields, generator words and caches must be equal bit for bit, the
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
    return proc_run.run([exe], d, timeout, dict(os.environ, **env) if env else None, launcher=launch)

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

def named(d, name):
    return [d / o['folder'] / f"confout_{o['id']}.g{o['g']}{'.h5' if o['suffix'] == 'h5' else ''}" for o in manifest(d, name)]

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
        old_steps = {f.name: (f.stat().st_mtime_ns, f.read_bytes()) for f in d.glob('Langevin_step_*')}
        ok(d)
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
        if kind == 'langevin' and old_steps != {f.name: (f.stat().st_mtime_ns, f.read_bytes()) for f in d.glob('Langevin_step_*')}:
            bad.append(f'{kind} leg {leg}: a step record was written')
        left = sorted(f.name for f in d.glob('conf*'))
        if len(left) > 3 * NP + 3: bad.append(f'{kind} leg {leg}: files pile up: {left}')
    return bad

def lines_of(d, change):
    """Rewrite the owner lines of confout.manifest; change gets them as lists of words."""
    lines = (d / 'confout.manifest').read_text().splitlines()
    owners = [l.split() for l in lines[1:-1]]
    change(d, owners)
    (d / 'confout.manifest').write_text('\n'.join(lines[:1] + [' '.join(o) for o in owners] + ['end']) + '\n')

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
        (d / o[4] / f'confout_{o[2]}.g{o[3]}{suffix}').rename(d / o[4] / f'confout_{o[2]}.g9{suffix}')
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

MANIFESTS = ('confout.manifest', 'confout.manifest.previous', 'confout.manifest.start')

def all_named(d, name):
    return [f'{name}: {f.name} named by {m} is gone' for m in MANIFESTS
            if (d / m).exists() for f in named(d, m) if not f.exists()]

def t_generation():
    """A generation is above all three manifests, and nothing any of them names disappears early."""
    bad = []
    for which in MANIFESTS:
        d = segment(f'gen_{which}', 'sequential_seeded', 49 if which == MANIFESTS[0] else 1); ok(d)
        nbin(d, 1)
        other = d / which
        if not other.exists(): shutil.copy(d / 'confout.manifest', other)
        if which != MANIFESTS[0]: set_generation(other, 50)
        (d / 'run').mkdir()
        ok(d)
        got = int(manifest(d)[0]['g'])
        if got != 51: bad.append(f'generation beside {which} naming 50: {got}')
    # A leftover temporary name must never be written through to a named file.
    for which in MANIFESTS:
        d = segment(f'alias_{which}', 'sequential_seeded', 1)
        victim = first(d)
        saved = victim.read_bytes()
        os.link(victim, d / (which + '.tmp'))
        ok(d)
        if victim.read_bytes() != saved: bad.append(f'{which}: aliased temporary changed the start')
    # Both manifests equal, as after a kill between the copy and the rename.
    d = segment('gen_same', 'sequential_seeded', 1); ok(d)
    shutil.copy(d / 'confout.manifest', d / 'confout.manifest.previous')
    ok(d)
    bad += all_named(d, 'gen_same')
    for what, content_ in (('empty', ''), ('cut', 'ALF-restart-manifest 1\n')):
        for which in MANIFESTS:
            d = segment(f'damaged_{what}_{which}', 'sequential_seeded', 1); ok(d)
            (d / which).write_text(content_)
            # Refused at the start: no bin reaches the measurement files either.
            before = snapshot(d)
            rc, out = run(d)
            reason = 'damaged or incomplete' if which == MANIFESTS[0] else 'damaged or empty'
            if rc in (0, None) or reason not in out: bad.append(f'{what} {which}: rc={rc} {out[-300:]}')
            if snapshot(d) != before: bad.append(f'{what} {which}: files changed')
    # Even complete plain inputs cannot hide a damaged current manifest.
    for name, generator in (('damaged_philox', True), ('damaged_default', False), ('damaged_legacy', False)):
        d = folder(name, 'sequential')
        if generator: philox(d)
        if name == 'damaged_legacy': ok(d); shift(d)
        (d / 'confout.manifest').write_text('')
        before = snapshot(d)
        rc, out = run(d)
        if rc in (0, None) or 'damaged or incomplete' not in out: bad.append(f'{name}: rc={rc} {out[-300:]}')
        if snapshot(d) != before: bad.append(f'{name}: files changed')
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
        for name in ('set', 'manifest', 'previous', 'start', 'step'):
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
                          'previous': 'confout.manifest.previous.tmp', 'start': 'confout.manifest.start.tmp'}[name]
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
    for name in ('set', 'set_last_rank', 'manifest', 'previous', 'start'):
        d = segment(f'full_{name}', 'sequential_seeded', 2)
        first = segment(f'full_{name}_one', 'sequential_seeded', 1); ok(first)
        for f in first.glob('confout*'): shutil.copy(f, d / f.name)
        g = int(manifest(d)[0]['g']) + 1
        target = {'set': f'.g{g}{H5}', 'set_last_rank': f'confout_{NP - 1}.g{g}{H5}',
                  'manifest': 'confout.manifest.tmp', 'previous': 'confout.manifest.previous.tmp', 'start': 'confout.manifest.start.tmp'}[name]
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
    """The script must leave a real, complete set and both backups untouched."""
    d = TMP / 'script'; shutil.copytree(TMP / 'sequential_set', d)
    before = snapshot(d)
    shift(d)
    if snapshot(d) != before: return ['script changed the published set']
    ok(d)
    return same_state(d, reference('sequential', 4), 'script')

# info (and info_git in a build from a Git checkout) log every start, also a refused one.
def snapshot(d): return sorted((str(f.relative_to(d)), f.read_bytes()) for f in d.rglob('*') if f.is_file() and f.name not in ('RUNNING', 'info', 'info_git'))

def refused(name, change, *words, kind='sequential'):
    """A broken input stops with one message and changes nothing."""
    d = TMP / name; shutil.copytree(TMP / f'{kind}_set', d)
    change(d)
    before = snapshot(d)
    rc, out = run(d)
    bad = []
    if rc in (0, None): bad.append(f'{name}: rc={rc}')
    for w in words:
        if w not in out: bad.append(f'{name}: no "{w}" in: ' + ' | '.join(out.strip().splitlines()[-6:])[-400:])
    after = snapshot(d)
    if (d / 'RUNNING').exists(): bad.append(f'{name}: left RUNNING')
    if after != before: bad.append(f"{name}: files changed: {sorted({n for n, _ in set(after) ^ set(before)})}")
    return bad

def first(d): return named(d, 'confout.manifest')[-1]
def flip(path):
    b = bytearray(path.read_bytes()); b[len(b) // 2] ^= 1; path.write_bytes(bytes(b))
def edit(d, old, new): (d / 'parameters').write_text((d / 'parameters').read_text().replace(old, new))

def t_refusals():
    return (refused('missing', lambda d: first(d).unlink(), 'missing or changed')
            + refused('changed', lambda d: flip(first(d)), 'missing or changed')
            + refused('cut', lambda d: (d / 'confout.manifest').write_text((d / 'confout.manifest').read_text()[:-4]), 'damaged or incomplete')
            + refused('no_lf', lambda d: (d / MANIFESTS[0]).write_bytes((d / MANIFESTS[0]).read_bytes()[:-1]),
                      'damaged or incomplete')
            + refused('long_line', lambda d: (d / MANIFESTS[0]).write_text(
                (d / MANIFESTS[0]).read_text()[:-1] + ' ' * 512 + 'x\n'), 'damaged or incomplete')
            + refused('dangling', lambda d: ((d / 'confout.manifest').unlink(), (d / 'confout.manifest').symlink_to('absent')),
                      'damaged or incomplete')
            + refused('lost', lambda d: (d / MANIFESTS[0]).rename(d / MANIFESTS[1]), 'is missing beside', 'new folder')
            + refused('lost_plain', lambda d: ((d / MANIFESTS[0]).rename(d / MANIFESTS[2]), (d / MANIFESTS[1]).unlink(missing_ok=True),
                                               (d / 'confin_0').write_text('x\n')), 'is missing beside', 'new folder')
            + refused('both', lambda d: ((d / 'confin_0').write_text('x\n'), switch_import(d, True)),
                      'Restart_import_configuration=.false.', 'new folder')
            + refused('model', lambda d: edit(d, 'ham_U = 4.0', 'ham_U = 5.0'), 'cannot continue from')
            + refused('philox', philox, 'conflicts'))

def t_nwrap_cache(kind, ltau):
    """Independent reference at the new Nwrap: plain fields and stream, no saved forces or determinant."""
    name = f'nwrap_{kind}_{ltau}'
    legacy = folder(name + '_legacy', kind, f', Ltau = {ltau}')
    edit(legacy, 'Nwrap = 5', 'Nwrap = 10')
    ok(legacy)
    source = as_set(legacy, name + '_source', kind)
    d = folder(name, kind, f', Ltau = {ltau}')
    ref = TMP / (name + '_reference')
    shutil.copytree(d, ref)
    for f in source.glob('confout*'): shutil.copy(f, d)
    for i in range(NP):
        f = ref / f'confin_{i}{H5}'
        shutil.copy(legacy / f'confout_{i}{H5}', f)
        if H5: h5mini.tool('remove', f, 'restart_cache')
        else: f.write_bytes(f.read_bytes().split(b'#restart_cache')[0])
    if kind == 'langevin':
        # The preceding move's step weights the first Ltau=0 measurement. Ignore stray history beside a set.
        # Use each record's checkpoint line (ES25.17E3). List-directed history can lose digits.
        steps = [(legacy / f'Langevin_step_{i}').read_text().splitlines()[2].split()[-1] for i in range(NP)]
        (ref / 'Langevin_time_steps').write_text('\n'.join(steps) + '\n')
        (d / 'Langevin_time_steps').write_text('0.875\n' * NP)
    ok(ref)
    ok(d)
    bad = differs(d, ref, kind, name)
    if (d / 'info').read_text().count('WARNING: restart Nwrap old=10 new=5') != 1:
        bad.append(f'{name}: missing or repeated Nwrap warning')
    return bad

def philox(d):
    (d / 'acceleration').write_text('&ACCEL\nrng = "philox"\n/\n')
    edit(d, '&VAR_QMC\n', "&VAR_QMC\nAccel_file = 'acceleration'\n")

def count(field, value):
    """Give the last owner line of confout.manifest another counter."""
    def change(d):
        lines = (d / 'confout.manifest').read_text().splitlines()
        words = lines[-2].split(); words[field] = str(value); lines[-2] = ' '.join(words)
        (d / 'confout.manifest').write_text('\n'.join(lines) + '\n')
    return change

def suffix_of(field, extra):
    """Append to a field of the last owner line of confout.manifest."""
    def change(d):
        lines = (d / 'confout.manifest').read_text().splitlines()
        words = lines[-2].split(); words[field] += extra; lines[-2] = ' '.join(words)
        (d / 'confout.manifest').write_text('\n'.join(lines) + '\n')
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
    bad += refused('digest_tail', lambda d: (d / 'confout.manifest').write_text(
        re.sub(r'( [0-9A-F]{16})', r'\1ZZ', (d / 'confout.manifest').read_text())), 'damaged or incomplete')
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
    def checkpoints():
        return {f.relative_to(d): f.read_bytes() for f in d.rglob('confout*')}
    published = checkpoints()
    h5mini.tool('freeze', d / 'Temp_1' / 'data.h5', 'Ener_scal/obser')    # this dataset can not grow any more
    before = [h5mini.datasets(d / f'Temp_{g}' / 'data.h5') for g in (0, 1)]
    rc, out = run(d, timeout=60)
    bad = [] if rc not in (0, None) and 'no checkpoint is written' in out else [f'bin fails: rc={rc}: {out[-400:]}']
    if checkpoints() != published: bad.append('bin fails: the published set changed')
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

def killed(d, point, np=NP):
    """ALF.out in d, killed at point; its user removes RUNNING afterwards."""
    preload = 'DYLD_INSERT_LIBRARIES' if sys.platform == 'darwin' else 'LD_PRELOAD'
    rc, out = run(d, np=np, env={preload: kill_library(), 'ALF_KILL': point})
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
    'written': ('rename:confout.manifest.previous.tmp:3', 2),   # between 1 and 3
    'unrenamed': ('rename:confout.manifest.tmp:3', 2),          # in 3 before the rename
    'unsynced': ('renamed:confout.manifest.tmp:3', 3),          # renamed, folder not synced
    # the root removes .g2 once before writing and later the NP files only the older manifest names
    'deleting': (f'remove:.g2{H5}:{NP + 1}', 2),
    'first': ('rename:confout.manifest.tmp:1', 0),              # first publication: the input is still current
}

def t_kill_first_set():
    """The first manifest was renamed just before the kill. The user has cleared the stale lock."""
    d = folder('first_set', 'sequential'); philox(d)
    killed(d, 'renamed:confout.manifest.tmp:1')
    if not (d / 'confout.manifest').exists(): return ['first set was not published']
    ok(d)
    return [] if all(o['bins'] == '2' for o in manifest(d)) else ['did not continue the first set']

def t_kills():
    """Every row of the table: the next run takes a complete set and continues it as the uninterrupted run does."""
    bad = []
    for name, (point, bins) in KILLS.items():
        d = segment(f'kill_{name}', 'sequential_seeded', 3)
        try:
            killed(d, point)
            published = (d / 'confout.manifest').exists()
            if not published or any(int(o['bins']) != bins for o in manifest(d)): bad.append(f'{name}: wrong surviving set')
            if name == 'writing':
                for f in d.glob(f'confout_*.g4{H5}'): f.write_bytes(f.read_bytes()[:f.stat().st_size // 2])
            shift(d); nbin(d, 1); ok(d)
            bad += same_state(d, reference('sequential', bins + 1), name)
        except Failed as e:
            bad.append(f'{name}: {e}')
    return bad

def t_first_publication():
    """The previous segment's start survives until the first publication of the next segment.
    This segment's input survives even a kill between the commit and the rotation of .start."""
    bad = []
    d = folder('no_publish', 'sequential'); philox(d)
    killed(d, 'rename:confout.manifest.tmp:1')
    if (d / MANIFESTS[0]).exists(): bad.append('published before the rename')
    shift(d); ok(d)
    if any(o['bins'] != '1' for o in manifest(d)): bad.append('partial first set was read')
    source = reference('sequential', 4)
    start_bytes = (source / MANIFESTS[0]).read_bytes()
    for point, count_done in ((f'sync:.g6{H5}:1', 4), ('sync:confout.manifest.start.tmp:1', 4),
                              ('rename:confout.manifest.previous.tmp:1', 4), ('renamed:confout.manifest.previous.tmp:1', 4),
                              ('rename:confout.manifest.tmp:1', 4), ('renamed:confout.manifest.tmp:1', 5),
                              (f'remove:.g1{H5}:1', 5), ('rename:confout.manifest.start.tmp:1', 5),
                              ('renamed:confout.manifest.start.tmp:1', 5),
                              ('rename:confout.manifest.tmp:2', 5), ('renamed:confout.manifest.tmp:2', 6)):
        d = segment('first_' + point, source.name, 3)
        protected = {f.name: f.read_bytes() for f in named(d, MANIFESTS[0])}
        if count_done == 4:
            protected.update({f.name: f.read_bytes() for f in named(d, MANIFESTS[2]) + [d / MANIFESTS[2]]})
        killed(d, point)
        if any(not (d / k).is_file() or (d / k).read_bytes() != v for k, v in protected.items()):
            bad.append(f'{point}: lost protected files')
        copies = [(d / m).read_bytes() for m in MANIFESTS]
        if start_bytes not in copies: bad.append(f'{point}: lost start')
        if (point.startswith('renamed:confout.manifest.start') or point.endswith(':2')) and copies[2] != start_bytes:
            bad.append(f'{point}: did not rotate start')
        bad += same_state(d, reference('sequential', count_done), point)
        shift(d); nbin(d, 1); ok(d)
        bad += same_state(d, reference('sequential', count_done + 1), point)
        remaining = {f for m in MANIFESTS for f in named(d, m)}
        if set(d.glob('confout_*.g*')) != remaining: bad.append(f'{point}: files accumulated after restart')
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

def switch_import(d, on):
    text = ', Restart_import_configuration = .true.'
    edit(d, *(('NBin = 1', 'NBin = 1' + text) if on else (text, '')))

def copy_fields(source, name, kind='sequential'):
    """The separate import folder receives only the named owner files, under plain input names."""
    d = folder(name, kind)
    for f, o in zip(named(source, MANIFESTS[0]), manifest(source)):
        shutil.copy(f, d / f"confin_{o['id']}{H5}")
    switch_import(d, True)
    return d

def t_way_out():
    """A digest mismatch blocks continuation. Intact records can still supply fields in a new folder."""
    d = TMP / 'way_out'; shutil.copytree(TMP / 'sequential_set', d)
    count(7, '0' * 16)(d)
    before = snapshot(d)
    rc, out = run(d)
    bad = [] if rc not in (0, None) and 'Restart_import_configuration=.true.' in out else [f'way out: rc={rc}, not named']
    ok(copy_fields(d, 'fields only'))
    if snapshot(d) != before: bad.append('import changed the source')
    return bad

def t_ways_out():
    """Follow the literal recovery commands. A rollback leaves later measurement bins on disk."""
    bad = []
    for copy, bins in (('start', 4), ('previous', 2)):
        d = TMP / f'go back {copy}'
        if copy == 'start':
            d = segment(d.name, reference('sequential', bins).name, 4)
        else:
            d = folder(d.name, 'sequential'); philox(d); nbin(d, bins + 1)
        ok(d)
        old = d / ('confout.manifest.' + copy)
        saved = old.read_bytes()
        checkpoint = {f.name: f.read_bytes() for f in named(d, old.name)}
        if any(int(o['bins']) != bins for o in manifest(d, old.name)): bad.append(f'{copy}: wrong saved generation')
        for f in checkpoint:
            if copy == 'start' and (reference('sequential', bins) / f).read_bytes() != checkpoint[f]:
                bad.append(f'{copy}: changed {f}')
        (d / MANIFESTS[0]).write_text('')
        before = snapshot(d)
        rc, out = run(d)
        command = f'mv {old.name} confout.manifest'
        if rc in (0, None) or snapshot(d) != before or command not in out.splitlines() or 'measurement bins' not in out:
            bad.append(f'{copy}: no safe recovery advice: {out[-500:]}'); continue
        later = measurements(d)
        sp.run(['bash', '-ec', command], cwd=d, check=True, timeout=30)
        if (d / MANIFESTS[0]).read_bytes() != saved or measurements(d) != later: bad.append(f'{copy}: wrong rollback')
        nbin(d, 1); ok(d)
        if any(int(o['bins']) != bins + 1 for o in manifest(d)): bad.append(f'{copy}: did not resume')
        if copy == 'start': bad += same_state(d, reference('sequential', bins + 1), copy)
    return bad

def t_import():
    """Import in place and in a new folder. Continue both as plain."""
    source = segment('import source', 'walkers2_set', 1)
    for f in source.iterdir():
        if f.name.endswith(('_scal', '_eq', '_tau')) or f.name in ('data.h5', 'info'): f.unlink()
    switch_import(source, True)
    before = snapshot(source)
    bad = []
    d = copy_fields(source, 'import', 'walkers2')
    ok(d)
    if 'format=v2' not in (d / 'info').read_text(): bad.append('import: info does not name a v2 source')
    if not (d / ('confout_0' + H5)).exists(): bad.append('import: no legacy checkpoint')
    if (d / MANIFESTS[0]).exists(): bad.append('import: published a set')
    # A kill before or halfway through the first plain move leaves at least one
    # v2 input. Neither starting over nor continuing a mixture is allowed.
    for moved in (0, 1):
        half = TMP / f'interrupted_import_{moved}'
        shutil.copytree(d, half)
        if moved: (half / ('confout_0' + H5)).replace(half / ('confin_0' + H5))
        for importing in (True, False):
            if not importing: switch_import(half, False)
            saved = snapshot(half)
            rc, out = run(half)
            if rc in (0, None) or snapshot(half) != saved or (half / 'RUNNING').exists():
                bad.append(f'interrupted import {moved}, switch={importing}: rc={rc} {out[-300:]}')
    switch_import(d, False); shift(d); ok(d)
    if 'input=legacy' not in (d / 'info').read_text(): bad.append('did not continue plain output')
    if snapshot(source) != before: bad.append('source changed')
    saved = (source / MANIFESTS[0]).read_bytes()
    ok(source)
    if (source / MANIFESTS[0]).exists() or (source / MARKER).read_bytes() != saved:
        bad.append('plain import lost the way back')
    switch_import(source, False)
    half = TMP / 'half moved'
    shutil.copytree(source, half)
    (half / ('confout_0' + H5)).rename(half / ('confin_0' + H5))
    bad += blocked(half, 'confout')
    shift(source); ok(source)
    if measurements(d) != measurements(source): bad.append('plain import measurements differ')
    for f in d.glob('confout_*'):
        if '.g' in f.name: continue
        read = h5mini.dump if H5 else Path.read_bytes
        if read(f) != read(source / f.name): bad.append(f'plain import differs: {f}')
    return bad

MARKER = 'confout.manifest.import'

def blocked(d, word, *more, forbidden=(), np=NP):
    before = snapshot(d)
    rc, out = run(d, np=np)
    if (rc in (0, None) or any(w not in out for w in (word, *more)) or any(w in out for w in forbidden)
            or snapshot(d) != before or (d / 'RUNNING').exists()):
        return [f'{d.name}: expected refusal with {(word, *more)}: rc={rc} {out[:500]}']
    return []

def t_import_messages():
    """A retry must identify its actual source, including failures before reading any walker."""
    base = folder('messages', 'walkers2')
    philox(base); ok(base)
    for f in base.iterdir():
        if f.name.endswith(('_scal', '_eq', '_tau')) or f.name == 'data.h5': f.unlink()
    switch_import(base, True)
    incomplete = MARKER + ' does not describe one complete set'
    cases = [('count', lambda d: edit(d, 'N_walkers = 2', 'N_walkers = 1'), incomplete),
             ('duplicate', count(2, 0), incomplete),
             ('counters', count(8, 99), MARKER + ' has impossible counters'),
             ('damage', lambda d: flip(first(d)), MARKER + ' is missing or changed')]
    if not H5:
        cases.append(('encoding', lambda d: lines_of(d, set_word(5, 'h5')), MARKER + ' names HDF5 files'))
    bad = []
    for case, change, message in cases:
        d = TMP / ('retry_' + case)
        shutil.copytree(base, d)
        change(d)
        (d / MANIFESTS[0]).rename(d / MARKER)
        bad += blocked(d, message, forbidden=('new folder',))
    return bad

def t_continue_dangling():
    """An ordinary publication replaces a dangling recovery link as it did before in-place imports."""
    d = folder('continue_dangling', 'sequential')
    philox(d); ok(d)
    saved = (d / MANIFESTS[0]).read_bytes()
    for backup in MANIFESTS[1:]: (d / backup).symlink_to('absent')
    ok(d)
    if any(o['bins'] != '2' for o in manifest(d)): return ['dangling backup: did not continue']
    return [f'{backup}: did not save the input' for backup in MANIFESTS[1:]
            if (d / backup).is_symlink() or (d / backup).read_bytes() != saved]

def t_import_backups():
    """Only the old current can remain active as the import source. Both backups may be newer after rollback."""
    d = folder('import_backups', 'walkers2')
    philox(d)
    ok(d); ok(d); ok(d)
    current, previous, start = MANIFESTS
    # A valid rollback with a higher-numbered backup and a second copy of the input.
    (d / start).write_bytes((d / current).read_bytes())
    (d / current).write_bytes((d / previous).read_bytes())
    saved = {f.name: f.read_bytes() for f in named(d, current)}
    for f in d.iterdir():
        if f.name.endswith(('_scal', '_eq', '_tau')) or f.name == 'data.h5': f.unlink()
    switch_import(d, True)
    (d / 'seeds').write_text('111\n222\n333\n444\n')
    bad = []
    for case in ('dangling_backup', 'backup_collision'):
        conflict = TMP / case
        shutil.copytree(d, conflict)
        if case == 'dangling_backup':
            (conflict / previous).unlink()
            (conflict / previous).symlink_to('absent')
        else:
            shutil.copy(conflict / start, conflict / (MARKER + '.start'))
        bad += blocked(conflict, 'recovery copy')
        if case == 'dangling_backup' and not (conflict / previous).is_symlink():
            bad.append('dangling recovery copy moved')
    killed(d, 'renamed:confout.manifest:1')
    for suffix in ('.previous', '.start'):
        if (d / (current + suffix)).exists() or not (d / (MARKER + suffix)).exists():
            bad.append(f'old recovery copy still active: {suffix}')
        else:
            lost = TMP / ('lost_import' + suffix)
            shutil.copytree(d, lost)
            shutil.copy(lost / (MARKER + suffix), lost / (current + suffix))
            bad += blocked(lost, 'is missing beside')
    rc, out = run(d)
    if rc or any(o['g'] != '4' for o in manifest(d)):
        return bad + [f'retry beside parked backups: {rc}, {out[-500:]}']
    if any((d / f).read_bytes() != b for f, b in saved.items()) or list(d.glob(MARKER + '*')):
        bad.append('pruned the source or failed to retire its old backups')
    return bad

def t_import_kills():
    """Crash before and after each rename, including the first publication and rotation."""
    base = folder('import_kills', 'walkers2')
    philox(base)
    ok(base); ok(base); ok(base)
    def clear(d):
        for f in d.iterdir():
            if f.name.endswith(('_scal', '_eq', '_tau')) or f.name == 'data.h5': f.unlink()
    clear(base)
    switch_import(base, True)
    (base / 'seeds').write_text('111\n222\n333\n444\n')
    current, previous, start = MANIFESTS
    saved = (base / current).read_bytes()
    files = {f.name: f.read_bytes() for f in named(base, current)}
    bad = []
    if sys.platform != 'darwin':
        d = TMP / 'import_no_sync'
        shutil.copytree(base, d)
        rc, out = run(d, env={'LD_PRELOAD': kill_library(), 'ALF_NOSYNC': d.name})
        if rc in (0, None) or 'cannot rename or sync' not in out or (d / MARKER).read_bytes() != saved or measurements(d):
            bad.append(f'failed import sync: rc={rc}: {out[-300:]}')
    for case, (point, state) in enumerate((
            ('rename:confout.manifest.previous:1', 'old'),
            ('renamed:confout.manifest.previous:1', 'old'),
            ('rename:confout.manifest.start:1', 'old'),
            ('renamed:confout.manifest.start:1', 'old'),
            ('rename:confout.manifest:1', 'old'),
            ('renamed:confout.manifest:1', 'retry'),
            ('sync:{folder}:1', 'retry'),
            (f'sync:.g4{H5}:1', 'measured'),
            ('sync:confout.manifest.tmp:1', 'measured'),
            ('rename:confout.manifest.tmp:1', 'measured'),
            ('renamed:confout.manifest.tmp:1', 'both'),
            ('sync:{folder}:4', 'both'),
            (f'remove:.g2{H5}:1', 'both'),
            ('remove:confout.manifest.import.previous:1', 'both'),
            ('remove:confout.manifest.import.start:1', 'both'),
            ('rename:confout.manifest.import:1', 'both'),
            ('renamed:confout.manifest.import:1', 'new'),
            ('sync:{folder}:5', 'new'))):
        d = TMP / f'importkill{case}'
        point = point.format(folder=d.name)
        shutil.copytree(base, d)
        killed(d, point)
        shift(d)
        source = {'old': current, 'new': start}.get(state, MARKER)
        if (d / source).read_bytes() != saved or any((d / f).read_bytes() != b for f, b in files.items()):
            bad.append(f'{point}: source lost')
        if (d / current).exists() != (state in ('old', 'both', 'new')): bad.append(f'{point}: wrong manifest')
        if state == 'old':
            resume = TMP / f'resume_old{case}'
            shutil.copytree(d, resume)
            switch_import(resume, False)
            ok(resume)
            if list(resume.glob(MARKER + '*')) or any(o['bins'] != '4' for o in manifest(resume)):
                bad.append(f'{point}: could not continue the original set')
        if state in ('both', 'new', 'measured'):
            bad += blocked(d, 'Restart_import_configuration=.false.')
        if state in ('retry', 'measured'):
            switch_import(d, False)
            bad += blocked(d, 'mv confout.manifest.import confout.manifest')
            if point == 'renamed:confout.manifest:1':
                back = TMP / 'back_before_publication'
                shutil.copytree(d, back)
                sp.run(['mv', MARKER, current], cwd=back, check=True, timeout=30)
                ok(back)
                if any(o['bins'] != '4' for o in manifest(back)): bad.append('did not restore the old run')
            switch_import(d, True)
            if state == 'measured': clear(d)
        if state in ('both', 'new'): switch_import(d, False)
        ok(d)
        bins = '2' if state in ('both', 'new') else '1'
        if (d / MARKER).exists() or any(o['bins'] != bins for o in manifest(d)):
            bad.append(f'{point}: did not recover the right run')
        if bins == '1' and (d / start).read_bytes() != saved: bad.append(f'{point}: lost start')
    return bad

def check_partial_advice(d, np=NP):
    return blocked(d, 'newer plain', 'confout.import.partial', 'move', 'measurements', 'retry',
                   forbidden=('out_to_in', 'Restart_import_configuration=.false.'), np=np)

def t_plain_kill():
    """A later partial plain write over a complete input must not look complete after the move."""
    d = folder('plain_kill', 'walkers2')
    philox(d); ok(d)
    for f in d.iterdir():
        if f.name.endswith(('_scal', '_eq', '_tau')) or f.name == 'data.h5': f.unlink()
    switch_import(d, True)
    (d / 'acceleration').write_text('&ACCEL\nrng = "fortran"\n/\n')
    ok(d); shift(d); switch_import(d, False)
    bad = []
    guard = d / 'confout.import.partial'
    if guard.exists(): bad.append('marker left after a successful plain checkpoint')
    for i, point in enumerate((f'rename:confout_0{H5}.tmp:1', 'remove:confout.import.partial:1')):
        interrupted = TMP / f'plain_interrupted{i}'
        shutil.copytree(d, interrupted)
        killed(interrupted, point)
        shift(interrupted)
        bad += blocked(interrupted, 'interrupted')
    killed(d, f'renamed:confout_0{H5}.tmp:1')
    shift(d)
    bad += blocked(d, 'interrupted')
    if not (d / MARKER).exists(): bad.append('plain kill: source lost')
    if not guard.exists(): bad.append('script removed the partial marker')
    switch_import(d, True)
    bad += check_partial_advice(d)
    for f in d.iterdir():
        if f.name.startswith(('confin_', 'confout_')) and '.g' not in f.name: f.unlink()
    bad += blocked(d, guard.name, 'measurements', 'retry', forbidden=('Restart_import_configuration=.false.',))
    for f in d.iterdir():
        if f.name.endswith(('_scal', '_eq', '_tau')) or f.name == 'data.h5': f.unlink()
    for rng in ('philox', 'fortran'):
        retry = TMP / f'plain_retry_{rng}'
        shutil.copytree(d, retry)
        (retry / 'acceleration').write_text(f'&ACCEL\nrng = "{rng}"\n/\n')
        (retry / 'seeds').write_text('111\n222\n333\n444\n')
        ok(retry)
        if (retry / guard.name).exists(): bad.append(f'{rng}: stale marker after retry')
    # Ordinary Fortran runs neither create nor consume the marker.
    ordinary = folder('ordinary_plain', 'walkers2')
    sentinel = ordinary / guard.name
    sentinel.write_text('unrelated')
    ok(ordinary); shift(ordinary); ok(ordinary)
    if sentinel.read_text() != 'unrelated': bad.append('ordinary run touched the marker')
    return bad

def t_sets_plain_kill():
    """Stop all plain writers before publication, then interrupt Temp_1 during publication and at cleanup."""
    base = two_sets('sets_plain')
    edit(base, 'mpi_per_parameter_set = 1', 'mpi_per_parameter_set = 2')
    folders = [base, base / 'Temp_0', base / 'Temp_1']
    for folder in folders: philox(folder)
    ok(base, np=4)
    saved = (base / MANIFESTS[0]).read_bytes()
    for folder in folders:
        for f in folder.iterdir():
            if f.name.endswith(('_scal', '_eq', '_tau')) or f.name == 'data.h5': f.unlink()
        switch_import(folder, True)
        (folder / 'acceleration').write_text('&ACCEL\nrng = "fortran"\n/\n')
    ok(base, np=4)
    guard = 'confout.import.partial'
    if list(base.rglob(guard)): return ['marker left after a complete grouped checkpoint']
    shift(base)
    for folder in folders: switch_import(folder, False)
    bad = []
    # Match every rank first so none can publish. PP groups need not reach the write together.
    before = f'rename:{H5}.tmp:1'
    for i, point in enumerate((before, f'rename:Temp_1/confout_0{H5}.tmp:1',
                               f'renamed:Temp_1/confout_0{H5}.tmp:1', f'remove:Temp_1/{guard}:1')):
        d = TMP / f'sets_interrupted{i}'
        shutil.copytree(base, d)
        killed(d, point, np=4)
        if point == before and list(d.glob(f'Temp_*/confout_[01]{H5}')):
            bad.append('a walker published before the first rename')
        shift(d)
        marked = {p.parent.name for p in d.glob(f'Temp_*/{guard}') if p.is_file()}
        if not marked or (point != before and 'Temp_1' not in marked) or (d / guard).exists():
            bad.append(f'{point}: missing or misplaced group marker')
        if (d / MARKER).read_bytes() != saved: bad.append(f'{point}: changed import source')
        bad += blocked(d, 'Plain checkpoint interrupted', np=4)
        # Temp_0 can finish first. Its plain inputs must not lead to advice that ignores Temp_1.
        for folder in (d, d / 'Temp_0', d / 'Temp_1'): switch_import(folder, True)
        bad += check_partial_advice(d, np=4)
    return bad

def t_script_and_alf():
    """Stale, partial and complete plain checkpoints cannot take precedence, in either format."""
    bad = []
    base = TMP / 'walkers2_set'
    for suffix in ('', '.h5'):
        for count_files in (1, 2 * NP):
            d = TMP / f'stale {count_files}{suffix}'; shutil.copytree(base, d)
            saved = (d / MANIFESTS[0]).read_bytes()
            for i in range(count_files): (d / f'confout_{i}{suffix}').write_text('stale')
            (d / 'unused.confout_0').write_text('kept')
            switch_import(d, True)
            before = snapshot(d)
            rc, out = run(d)
            if rc in (0, None) or 'new folder' not in out or snapshot(d) != before: bad.append(f'{d.name}: import')
            shift(d)
            if (d / MANIFESTS[0]).read_bytes() != saved: bad.append(f'{d.name}: script changed set')
            switch_import(d, False); ok(d)
            if (d / 'unused.confout_0').read_text() != 'kept': bad.append('changed unrelated file')
            if any(o['bins'] != '2' for o in manifest(d)): bad.append(f'{d.name}: did not continue from set')
    return bad

TESTS = [(f'chain_{k}', lambda k=k: t_chain(k)) for k in KINDS if k != 'walkers2']
TESTS += [(f'nwrap_{k}_{t}', lambda k=k, t=t: t_nwrap_cache(k, t)) for k, t in
          [('langevin', 0), ('langevin', 1), ('hmc', 1)]]
TESTS += [('script_reads_alf', t_script_reads_alf), ('refusals', t_refusals), ('counter_checks', t_counter_checks),
          ('way_out', t_way_out), ('owners', t_owners), ('generation', t_generation), ('full_library', t_full_library), ('full_disk', t_full_disk),
          ('damaged_write', t_damaged_write), ('no_fsync', t_no_fsync),
          ('order', t_order), ('script_and_alf', t_script_and_alf), ('ways_out', t_ways_out), ('miscount', t_miscount), ('kills', t_kills), ('first_publication', t_first_publication), ('kill_first_set', t_kill_first_set),
          ('kill_chain', lambda: t_kill_chain('sequential') + t_kill_chain('langevin')), ('schedules', t_schedules), ('import', t_import),
          ('import_messages', t_import_messages), ('continue_dangling', t_continue_dangling),
          ('import_backups', t_import_backups), ('import_kills', t_import_kills), ('plain_kill', t_plain_kill)]

if a.sets:
    TESTS = [('sets_chain', t_sets_chain), ('sets_nbin', t_sets_nbin), ('sets_cpu_max', t_sets_cpu_max),
             ('sets_bin_fails', t_sets_bin_fails), ('sets_plain_kill', t_sets_plain_kill)]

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
