#!/usr/bin/env python3
"""#373: the Langevin step record Langevin_step_<walker> and every state an interrupted run can leave.
usage: restart_steps.py <ALF.out> <out_to_in.sh> [--mpiexec <mpiexec>] [--sets] [--only NAME ...]
--sets (PARALLEL_PARAMS build): two parameter sets with Langevin in set 0 only, set 1 only and both, 2 and 4 ranks."""
import argparse, os, shutil, subprocess as sp, sys, tempfile, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import h5mini
import proc_run

ap = argparse.ArgumentParser()
ap.add_argument('exe'); ap.add_argument('out_to_in'); ap.add_argument('--mpiexec'); ap.add_argument('--mpiexec-flags', default='-n')
ap.add_argument('--sets', action='store_true'); ap.add_argument('--only', nargs='*'); ap.add_argument('--keep')
ap.add_argument('--hdf5', action='store_true', help='run the HDF5 append failure cases')
ap.add_argument('--probe', action='store_true', help='require the MPI_Finalize probe in the test executable')
a = ap.parse_args()
EXE, OUT_TO_IN = os.path.abspath(a.exe), os.path.abspath(a.out_to_in)
NP = 2 if a.mpiexec else 1
TMP = Path(a.keep or tempfile.mkdtemp(prefix='restart_steps_')); TMP.mkdir(exist_ok=True)
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')

def launch(np): return [a.mpiexec] + a.mpiexec_flags.split() + [str(np)] if a.mpiexec else []

def params(langevin=True, bins=1, sweeps=20):
    b = lambda x: '.true.' if x else '.false.'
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
ham_T = 1.0, ham_U = 4.0, Mz = .true., Continuous = {b(langevin)}
/
&VAR_QMC
Nwrap = 5, NSweep = {sweeps}, NBin = {bins}, Ltau = 0, Sequential = {b(not langevin)}, Langevin = {b(langevin)}
Max_Force = 0.25, Delta_t_Langevin_HMC = 0.1
/
"""

def folder(name, seeds=(8752143, 6469788, 7345512, 5521091), **kw):
    d = TMP / name; d.mkdir()
    (d / 'parameters').write_text(params(**kw))
    (d / 'seeds').write_text(''.join(f'{s}\n' for s in seeds))
    return d

def run(d, np=NP, timeout=60):
    """(return code or None for a timeout, output). No process of the run is left afterwards."""
    return proc_run.run([EXE], d, timeout, launcher=launch(np))

def ok(d, np=NP):
    rc, out = run(d, np)
    return [] if rc == 0 else [f'{d.name}: rc={rc}: ' + ' | '.join(out.strip().splitlines()[-6:])[-500:]]

def suffix(d): return '.h5' if list(d.glob('conf*_0.h5')) else ''
def conf(d, what, i=0): return d / f'{what}_{i}{suffix(d)}'
def shift(d, np=NP):     # confout -> confin with the script users run
    for i in range(np): conf(d, 'confin', i).unlink(missing_ok=True)
    sp.run(['bash', OUT_TO_IN], cwd=d, check=True, stdout=sp.DEVNULL, timeout=60)
def clean(d, keep_confout=False):
    """What a user does with a killed run before starting it again from its confin files."""
    # On CephFS the last rename of a killed rank can finish after the rank exits.
    # Require two empty scans, allowing for the observed 0.3 s delay.
    deadline = time.monotonic() + 10
    empty = False
    while time.monotonic() < deadline:
        found = False
        for p in d.rglob('*'):
            if p.is_file() and (p.name in ('RUNNING', 'data.h5') or p.name.endswith(('_scal', '_eq', '_tau', '_info'))
                                or (p.name.startswith('confout') and not keep_confout)):
                p.unlink(missing_ok=True)
                found = True
        if not found and empty: return
        empty = not found
        if empty: time.sleep(0.4)
    raise RuntimeError(f'{d}: cleanup did not settle')

def observables(d):
    """The weighted equal-time results: the step of the first forces pass enters their weight."""
    if (d / 'data.h5').exists():
        return h5mini.datasets(d / 'data.h5', 'Ener')
    return (d / 'Ener_scal').read_bytes()

def bins_written(d):
    try:
        if (d / 'data.h5').exists(): return 2                  # no cheap bin count while the file is open
        return len((d / 'Ener_scal').read_text().splitlines())
    except OSError: return 0

def kill(d, np=NP, after=2):
    """Start and SIGKILL after some bins. A record is there by then."""
    p = proc_run.start(launch(np) + [EXE], cwd=d, stdout=sp.DEVNULL, stderr=sp.DEVNULL)
    end = time.time() + 40
    ready = lambda: all(conf(d, 'confout', i).exists() for i in range(np)) and bins_written(d) >= after
    while p.poll() is None and time.time() < end and not ready(): time.sleep(0.005)
    seen = ready()
    if suffix(d): time.sleep(0.5)
    running = p.poll() is None    # a run that ended by itself was not killed: the fault did not fire
    proc_run.end(p)
    return seen and running

def steps_file(d, value): (d / 'Langevin_time_steps').write_text(f'{value}\n' * NP)
def records(d): return [(d / f'Langevin_step_{i}') for i in range(NP)]

# A first segment, and the second one run for one and two bins from its result: the states a kill can leave.
SNAP = {}
def snapshots():
    if not SNAP:
        first = folder('first'); SNAP['first'] = first
        if ok(first): sys.exit(f'SETUP FAIL: {ok(first)}')
        for bins in (1, 2):
            d = TMP / f'second-{bins}'; shutil.copytree(first, d); clean(d, True); shift(d)
            (d / 'parameters').write_text(params(bins=bins))
            shutil.copytree(d, TMP / f'input-{bins}')
            why = ok(d)
            if why: sys.exit(f'SETUP FAIL: {why}')
            SNAP[bins] = d
        SNAP['input'] = TMP / 'input-1'
    return SNAP

def state(name, confin_from, confin='confin', record_from=None):
    """A folder with the confin files, records and step file taken from the given snapshots."""
    s = snapshots()
    d = TMP / name; shutil.copytree(s['input'], d)
    for i in range(NP):
        shutil.copy(conf(confin_from, confin, i), conf(d, 'confin', i))
        if record_from: shutil.copy(records(record_from)[i], records(d)[i])
    return d

def same(d, reference):
    why = ok(d)
    if why: return why
    return [] if observables(d) == observables(reference) else [f'{d.name} differs from {reference.name}: wrong step']

def files(d):
    # info and, in a build from a git checkout, info_git are written by every start before any restart check.
    return {str(p.relative_to(d)): p.read_bytes() for p in d.rglob('*') if p.is_file() and p.name not in ('info', 'info_git')}

def changes(before, after):
    """One line per file that was created, removed or rewritten."""
    out = [f'removed {n}' for n in before if n not in after] + [f'created {n} ({len(after[n])} bytes: {after[n][:120]!r})'
                                                             for n in after if n not in before]
    for n in before:
        if n in after and before[n] != after[n]:
            old, new = before[n], after[n]
            at = next((i for i, (x, y) in enumerate(zip(old, new)) if x != y), min(len(old), len(new)))
            out.append(f'changed {n}: {len(old)} -> {len(new)} bytes, first at {at}: {old[at:at+60]!r} -> {new[at:at+60]!r}')
    return out

def excerpt(out):
    """The first lines that name an error, and the end of the output."""
    lines = out.strip().splitlines()
    first = [l for l in lines if any(w in l for w in ('ERROR', 'Error', 'error', 'severe', 'At line'))][:8]
    return ' | '.join(first)[:900] + ' ... ' + ' | '.join(lines[-6:])[-500:]

def refused(d, *words):
    before = files(d)
    rc, out = run(d)
    why = [] if rc not in (0, None) else [f'rc={rc}']
    why += changes(before, files(d))
    why += [f'message lacks {w!r}: ' + excerpt(out) for w in words if w not in out]
    return why

def t_control():          # the test can see a wrong step
    s = snapshots(); d = state('control', s['input'])
    for r in records(d): r.unlink()
    steps_file(d, 0.05)
    why = ok(d)
    return why or ([] if observables(d) != observables(s[1]) else ['a different step gives the same result'])

def t_before_start():     # W0: killed before the new record: the record of the previous run names confin
    s = snapshots(); d = state('before-start', s['input'])
    steps_file(d, 0.5)    # whatever the step file says, the record wins
    return same(d, s[1])

def t_after_start():      # W1, W2: new record written, no checkpoint yet
    s = snapshots(); d = state('after-start', s['input'], record_from=s[1])
    for i in range(NP):
        new = records(d)[i].read_text().splitlines()
        old = records(s['first'])[i].read_text().splitlines()
        records(d)[i].write_text('\n'.join(new[:2] + [old[2]] + new[3:]) + '\n')
        (d / f'Langevin_step_{i}.tmp').write_text('half a rec')
    steps_file(d, 0.5)
    return same(d, s[1])

def t_after_checkpoint():  # W4, rerun from the old confin while the step file is the one of a later state
    s = snapshots(); d = state('after-checkpoint', s['input'], record_from=s[1])
    steps_file(d, 0.5)
    return same(d, s[1])

def t_new_confin():       # W4: the checkpoint became confin: its own step, as a normal end leaves it
    s = snapshots()
    d = state('new-confin', s[1], 'confout', record_from=s[1])
    r = state('new-confin-reference', s[1], 'confout')
    for x in records(r): x.unlink()
    shutil.copy(s[1] / 'Langevin_time_steps', r)
    steps_file(d, 0.5)
    why = ok(r)
    return why or same(d, r)

def t_between():          # W3: confout in place, record not yet: the new file is named by neither digest
    s = snapshots(); d = state('between', s['input'], record_from=s[1])
    for i in range(NP): shutil.copy(conf(s[2], 'confout', i), conf(d, 'confout', i))
    old = TMP / 'before-move'; shutil.copytree(d, old)
    why = same(old, s[1])
    sp.run(['bash', OUT_TO_IN], cwd=d, check=True, capture_output=True, timeout=60)
    why += refused(d, 'Langevin_step_', 'Before out_to_in.sh', 'After replacement', 'only import',
                   'Restart_import_configuration=.true.')
    rc, out = run(d)
    if 'remove the record' in out: why.append('the message offers to remove the record')
    return why

def t_way_confin():       # the first way out of that refusal, taken literally
    s = snapshots(); d = state('way-confin', s[2], 'confout', record_from=s[1])
    for i in range(NP): shutil.copy(conf(s['input'], 'confin', i), conf(d, 'confin', i))
    steps_file(d, 0.5)
    return same(d, s[1])

def t_way_import():       # the second one: the step of the parameters, whatever the old files say
    s = snapshots(); d = state('way-import', s[2], 'confout', record_from=s[1])
    steps_file(d, 0.5)
    (d / 'parameters').write_text(params().replace('&VAR_QMC\n', '&VAR_QMC\nRestart_import_configuration = .true.,\n'))
    why = ok(d)
    if why: return why
    used = [float(r.read_text().splitlines()[1].split()[2]) for r in records(d)]
    return [] if used == [0.1] * NP else [f'steps used: {used}']

def t_damaged_bytes():    # every truncation of a good record, and edits of the step, are refused
    s = snapshots(); d = state('damaged-bytes', s['input'], record_from=s[1])
    good = records(d)[0].read_bytes()
    lines = good.split(b'\n')
    cases = {f'cut to {n}': good[:n] for n in range(len(good))}
    cases['comma'] = good.replace(b'.', b',', 1)
    cases['comma in the checkpoint'] = b','.join(good.rsplit(b'.', 1))
    cases['a second value'] = good.replace(lines[1], lines[1] + b' 2.0')
    cases['a line after end'] = good + b'x\n'
    cases['an empty line after end'] = good + b'\n'
    why = []
    for name, text in cases.items():
        records(d)[0].write_bytes(text)
        bad = refused(d, 'Langevin_step_0')
        if bad: why.append(f'{name}: {bad[0][:80]}')
        if len(why) > 5: break
    records(d)[0].write_bytes(good)
    return why or same(d, s[1])

def t_digest_tail():      # the digest covers the whole file, not only its beginning
    s = snapshots(); d = state('digest-tail', s['input'], record_from=s[1])
    f = conf(d, 'confin', 0)
    data = bytearray(f.read_bytes())
    if suffix(d): data += b' '                    # any change behind the first kilobytes
    else:                                         # one decimal of a cached force behind the first kilobytes
        at = data.index(b'.0', 1500) + 1
        data[at:at+1] = b'1'
    f.write_bytes(bytes(data))
    return refused(d, 'does not belong to')

def early_kill(d, ready):
    """Start a run with a very long first bin and SIGKILL it once ready() holds."""
    (d / 'parameters').write_text((d / 'parameters').read_text().replace('NSweep = 20', 'NSweep = 200000000'))
    p = proc_run.start(launch(NP) + [EXE], cwd=d, stdout=sp.DEVNULL, stderr=sp.DEVNULL)
    end = time.time() + 30
    while p.poll() is None and time.time() < end and not ready(): time.sleep(0.02)
    time.sleep(0.3)
    running = p.poll() is None
    proc_run.end(p)
    clean(d, True)
    return [] if running else ['the fault did not fire: the run was not inside its first bin']

def t_previous():         # a rerun from the old confin, killed early, keeps the record of the last checkpoint
    s = snapshots(); d = state('previous', s['input'], record_from=s[1])
    before = records(d)[0].read_bytes()
    why = early_kill(d, lambda: records(d)[0].read_bytes() != before)
    if why: return why
    r = state('previous-confin', s[1], 'confout')
    for i in range(NP): shutil.copy(records(d)[i], records(r)[i])
    reference = state('previous-reference', s[1], 'confout', record_from=s[1])
    steps_file(r, 0.5)
    why = ok(reference)
    return why or same(r, reference)

def t_import_killed():    # an import replaces the record with its first checkpoint, not before
    s = snapshots(); d = state('import-killed', s['input'], record_from=s[1])
    (d / 'parameters').write_text(params().replace('&VAR_QMC\n', '&VAR_QMC\nRestart_import_configuration = .true.,\n'))
    before = [r.read_bytes() for r in records(d)]
    why = early_kill(d, lambda: (d / 'RUNNING').exists() and 'RNG mode=import' in (d / 'info').read_text())
    if why: return why
    return [] if [r.read_bytes() for r in records(d)] == before else ['the record changed before the first checkpoint']

def t_damaged():
    s = snapshots(); d = state('damaged', s['input'])
    records(d)[NP - 1].write_text('ALF-Langevin-step 1\nstart 0123\n')
    return refused(d, f'Langevin_step_{NP - 1}')

def t_blocked():          # the record cannot be written: no checkpoint either
    s = snapshots(); d = state('blocked', s['input'])
    (d / 'Langevin_step_0.tmp').mkdir()
    rc, out = run(d)
    why = [] if rc not in (0, None) else [f'rc={rc}']
    if 'Langevin_step_0' not in out: why.append('message does not name the record')
    if list(d.glob('confout_*')): why.append('checkpoint written')
    return why

def killed(name, first_run=False):
    s = snapshots()
    d = folder(name, bins=100000) if first_run else state(name, s['input'])
    (d / 'parameters').write_text(params(bins=100000))
    for attempt in range(3):
        if kill(d): return d, []
        clean(d)
    return d, ['the fault did not fire: no run was killed after a checkpoint']

def t_kill_old_confin():  # twice in a row, then run again from the unchanged confin
    s = snapshots()
    d, why = killed('kill-old-confin')
    if why: return why
    clean(d)
    if not kill(d): return ['second kill: the fault did not fire']
    clean(d)
    (d / 'parameters').write_text(params())
    return same(d, s[1])

def t_kill_leftover():    # the leftover confout of the first kill is still usable after a second, early kill
    d, why = killed('kill-leftover')
    if why: return why
    keep = TMP / 'kill-leftover-state'; shutil.copytree(d, keep)
    clean(keep); (keep / 'parameters').write_text(params())
    return ok(keep)

def continue_from_output(name, first_run):
    d, why = killed(name, first_run)
    if why: return why
    clean(d, True); shift(d)
    (d / 'parameters').write_text(params())
    rc, out = run(d)
    if rc == 0: return []
    # A kill between the checkpoint and its record is refused, never taken with another step.
    return [] if 'Restart_import_configuration' in out else [f'rc={rc}: ' + out[-400:]]

def t_kill_out_to_in(): return continue_from_output('kill-out-to-in', False)
def t_kill_first_run(): return continue_from_output('kill-first-run', True)

def t_not_langevin():
    d = folder('discrete', langevin=False)
    return ok(d) or (['a record was written'] if list(d.glob('Langevin*')) else [])

CASES = {'control': t_control, 'before-start': t_before_start, 'after-start': t_after_start,
         'after-checkpoint': t_after_checkpoint, 'new-confin': t_new_confin, 'between': t_between,
         'damaged': t_damaged, 'blocked': t_blocked, 'way-confin': t_way_confin, 'way-import': t_way_import,
         'damaged-bytes': t_damaged_bytes, 'digest-tail': t_digest_tail, 'previous': t_previous,
         'import-killed': t_import_killed, 'kill-old-confin': t_kill_old_confin,
         'kill-leftover': t_kill_leftover, 'kill-out-to-in': t_kill_out_to_in, 'kill-first-run': t_kill_first_run,
         'not-langevin': t_not_langevin}

# PARALLEL_PARAMS: two parameter sets.
def sets(name, langevin, np, bins=2, sweeps=2):
    d = TMP / name; d.mkdir()
    temp = f'&VAR_TEMP\nN_exchange_steps = 0, N_Tempering_frequency = 10, mpi_per_parameter_set = {np // 2}\n/\n'
    (d / 'parameters').write_text(params(bins=bins, sweeps=sweeps) + temp)
    (d / 'seeds').write_text(''.join(f'{8752143 + 17 * i}\n' for i in range(np)))
    for g in (0, 1):
        (d / f'Temp_{g}').mkdir()
        (d / f'Temp_{g}' / 'parameters').write_text(params(g in langevin, bins, sweeps))
    return d

def sets_case(np, langevin, partial=False):
    name = f'sets-{np}-' + ('partial' if partial else ''.join(map(str, langevin)))
    d = sets(name, langevin, np)
    expected = {}
    def complete(what):
        rc, out = run(d, np)
        if rc != 0: return [f'{what}: rc={rc}: ' + excerpt(out)]
        if a.probe and 'PP1 probe clean' not in out: return [f'{what}: missing MPI_Finalize probe']
        history = d / 'Langevin_time_steps'
        why = []
        if len(langevin) == 2:
            if not history.exists() or len(history.read_text().splitlines()) != np:
                why.append(f'{what}: expected one step per rank')
        elif history.exists():
            why.append(f'{what}: unexpected Langevin_time_steps')
        for g in (0, 1):
            t = d / f'Temp_{g}'
            if not (t / 'data.h5').exists() and len((t / 'Ener_scal').read_text().splitlines()) != 2: why.append(f'{what}: bins of set {g}')
            have = sorted(p.name for p in t.glob('Langevin_step_*'))
            if have != ([f'Langevin_step_{i}' for i in range(np // 2)] if g in langevin else []): why.append(f'{what}: records {have} in set {g}')
            for record in have:
                lines = (t / record).read_text().splitlines()
                if float(lines[1].split()[2]) != expected.get((g, record), 0.1):
                    why.append(f'{what}: wrong starting step in set {g}, {record}')
                expected[g, record] = float(lines[2].split()[2])
        return why
    why = complete('fresh')
    if why: return why
    clean(d, True)
    for g in (0, 1):
        t = d / f'Temp_{g}'
        shift(t, np // 2)
    if partial:
        # Rank zero has a record but must still send the history to the missing non-root.
        # All other walkers must prefer their records to the deliberately different history.
        missing = f'Langevin_step_{np // 2 - 1}'
        (d / 'Temp_1' / missing).unlink()
        steps = [(i + 1) / 128 for i in range(np)]
        (d / 'Langevin_time_steps').write_text(''.join(f'{v}\n' for v in steps))
        expected[1, missing] = steps[-1]
    return complete('continuation')

def sets_half(np):
    """confin in one parameter set only: refused on every rank, no hang."""
    d = sets(f'sets-{np}-half', (0, 1), np)
    why = ok(d, np)
    if why: return why
    clean(d, True)
    shift(d / 'Temp_1', np // 2)
    for f in (d / 'Temp_0').glob('confout_*'): f.unlink()
    rc, out = run(d, np)
    return [] if rc not in (0, None) and 'but not in others' in out else [f'rc={rc}: ' + out[-400:]]

def sets_switch(np):
    """The import switch set in one parameter set only: refused on every rank, no hang."""
    d = sets(f'sets-{np}-switch', (0, 1), np)
    f = d / 'Temp_1' / 'parameters'
    f.write_text(f.read_text().replace('&VAR_QMC', '&VAR_QMC\nRestart_import_configuration = .true.,'))
    rc, out = run(d, np)
    good = rc not in (0, None) and 'Restart_import_configuration' in out and not list(d.glob('Temp_*/confout_*'))
    return [] if good else [f'rc={rc}: ' + out[-400:]]

def sets_stale(np, group):
    """A rank-complete file from a different run must not supply a step for a mixed run."""
    d = sets(f'stale-{np}-{group}', (group,), np)
    history = d / 'Langevin_time_steps'
    history.write_text('0.5\n' * np)
    why = ok(d, np)
    if why: return why
    if history.exists(): return ['stale step file left behind']
    record = d / f'Temp_{group}/Langevin_step_0'
    if float(record.read_text().splitlines()[1].split()[2]) != 0.1: return ['used stale step']
    clean(d, True)
    for g in (0, 1): shift(d / f'Temp_{g}', np // 2)
    record.unlink()
    history.write_text('0.5\n' * np)
    before = files(d)
    rc, out = run(d, np)
    if rc in (0, None) or 'Langevin_step_' not in out: return [f'missing record: rc={rc}: ' + excerpt(out)]
    return changes(before, files(d))

def sets_change(np):
    """Import continuous fields with a different update scheme, then resume the new statistics."""
    d = sets(f'change-{np}', (0, 1), np)
    history = d / 'Langevin_time_steps'
    why = ok(d, np)
    if why: return why
    for groups in ((1,), (0,), (0, 1)):
        (d / 'seeds').write_text(''.join(f'{int(x)+101}\n' for x in (d / 'seeds').read_text().split()))
        for importing in (True, False):
            clean(d, True)
            for g in (0, 1):
                t = d / f'Temp_{g}'
                shift(t, np // 2)
                text = params(bins=1, sweeps=2)
                if g not in groups:
                    text = text.replace('Langevin = .true.', 'HMC = .true., Leapfrog_steps = 2')
                if importing:
                    text = text.replace('&VAR_QMC', '&VAR_QMC\nRestart_import_configuration = .true.,')
                (t / 'parameters').write_text(text)
            why = ok(d, np)
            if why: return why
            if history.exists() != (len(groups) == 2): return [f'wrong history after switch to {groups}']
    return []

def sets_walkers(np):
    """One parameter set with two walkers per rank: stops without a seed for every walker, runs with them."""
    d = sets(f'walkers-{np}', (1,), np)
    f = d / 'Temp_1/parameters'
    f.write_text(f.read_text().replace('&VAR_QMC', '&VAR_QMC\nN_walkers = 2,'))
    seeds = (d / 'seeds').read_text().split()
    rc, out = run(d, np)
    if rc in (0, None) or 'one per chain' not in out: return [f'too few seeds: rc={rc}: ' + excerpt(out)]
    clean(d, True)
    (d / 'seeds').write_text(''.join(f'{int(x)+1000*k}\n' for k in (0, 1) for x in seeds))
    return ok(d, np)

def sets_early():
    """Set zero can write its summary while set one still owns the run directory."""
    d = sets('early', (1,), 2, bins=1)
    (d / 'Temp_1/parameters').write_text(params(bins=1, sweeps=2000000))
    info = d / 'Temp_0/info'
    p = proc_run.start(launch(2) + [EXE], cwd=d, stdout=sp.DEVNULL, stderr=sp.DEVNULL)
    try:
        end = time.monotonic() + 30
        while p.poll() is None and time.monotonic() < end:
            if info.exists() and 'FIN TIME:' in info.read_text(): break
            time.sleep(0.02)
        else:
            return ['set zero did not finish its summary independently']
        time.sleep(0.3)
        if p.poll() is not None or list((d / 'Temp_1').glob('confout_*')):
            return ['set one was not still in its first bin']
        return [] if (d / 'RUNNING').exists() else ['RUNNING removed while set one was still active']
    finally:
        proc_run.end(p)

def sets_lost_bin(langevin):
    """The healthy set finishes its summary, but a failed append prevents a world step exchange."""
    d = sets('lost-bin-' + ''.join(map(str, langevin)), langevin, 2)
    why = ok(d, 2)
    if why: return why
    for g in (0, 1):
        t = d / f'Temp_{g}'
        shift(t, 1)
        (t / 'info').unlink()  # do not count the first run's summary
    h5mini.tool('freeze', d / 'Temp_1/data.h5', 'Ener_scal/obser')
    rc, out = run(d, 2)
    if rc in (0, None) or 'no checkpoint is written' not in out: return [f'rc={rc}: ' + excerpt(out)]
    info = (d / 'Temp_0/info').read_text()
    for marker in ('Acceptance precision and timing', 'CPU Time', 'FIN TIME:'):
        if info.count(marker) != 1: why.append(f'healthy set lacks a single {marker} in {len(info.splitlines())} lines')
    if not (d / 'RUNNING').exists(): why.append('RUNNING removed after a lost bin')
    if (d / 'Langevin_time_steps').exists(): why.append('stale step history after a lost bin')
    return why

def sets_killed(np, langevin):
    name = f'sets-{np}-killed-' + ''.join(map(str, langevin))
    d = sets(name, langevin, np, bins=1, sweeps=20)
    why = ok(d, np)
    if why: return why
    clean(d, True)
    for g in (0, 1): shift(d / f'Temp_{g}', np // 2)
    reference = TMP / (name + '-reference'); shutil.copytree(d, reference)
    why = ok(reference, np)
    if why: return why
    early = TMP / (name + '-early'); shutil.copytree(d, early)
    for g in (0, 1):
        f = early / f'Temp_{g}' / 'parameters'; f.write_text(params(g in langevin, bins=1, sweeps=2000000))
    before = {str(p): p.read_bytes() for p in early.rglob('Langevin_time_steps')}
    if len(langevin) == 1: (early / 'Langevin_time_steps').write_text('0.5\n' * np)
    prior = {r: r.read_bytes() for r in early.glob('Temp_*/Langevin_step_*')}
    p = proc_run.start(launch(np) + [EXE], cwd=early, stdout=sp.DEVNULL, stderr=sp.DEVNULL)
    end = time.monotonic() + 30
    while p.poll() is None and time.monotonic() < end and any(r.read_bytes() == v for r, v in prior.items()):
        time.sleep(0.02)
    time.sleep(0.3)
    running = p.poll() is None and all(r.read_bytes() != v for r, v in prior.items())
    proc_run.end(p)
    why = [] if running else ['the fault did not fire: the run was not inside its first bin']
    if {str(q): q.read_bytes() for q in early.rglob('Langevin_time_steps')} != before: why.append('the step file changed')
    clean(early)
    for g in (0, 1): (early / f'Temp_{g}' / 'parameters').write_text(params(g in langevin, bins=1, sweeps=20))
    why += ok(early, np)
    if not why:
        why = [f'set {g}: wrong step' for g in (0, 1) if observables(early / f'Temp_{g}') != observables(reference / f'Temp_{g}')]
    return why

if a.sets:
    CASES = {}
    for np in (2, 4):
        for langevin in ((0,), (1,), (0, 1)):
            CASES[f'sets-{np}-' + ''.join(map(str, langevin))] = lambda np=np, l=langevin: sets_case(np, l)
        CASES[f'sets-{np}-partial'] = lambda np=np: sets_case(np, (0, 1), partial=True)
        CASES[f'sets-{np}-half'] = lambda np=np: sets_half(np)
        CASES[f'sets-{np}-switch'] = lambda np=np: sets_switch(np)
        CASES[f'sets-{np}-killed'] = lambda np=np: sets_killed(np, (0, 1))
        CASES[f'sets-{np}-change'] = lambda np=np: sets_change(np)
        CASES[f'sets-{np}-walkers'] = lambda np=np: sets_walkers(np)
        for group in (0, 1):
            CASES[f'sets-{np}-stale-{group}'] = lambda np=np, g=group: sets_stale(np, g)
            CASES[f'sets-{np}-killed-{group}'] = lambda np=np, g=group: sets_killed(np, (g,))
    CASES['sets-early'] = sets_early
    if a.hdf5:
        CASES['sets-lost-bin'] = lambda: sets_lost_bin((0, 1))
        CASES['sets-lost-bin-mixed'] = lambda: sets_lost_bin((0,))
        CASES['sets-lost-bin-discrete'] = lambda: sets_lost_bin(())

failed = 0
for name, fn in CASES.items():
    if a.only and name not in a.only: continue
    why = fn()
    failed += bool(why)
    print(f"{'FAIL' if why else 'PASS'} {name}" + (': ' + '; '.join(why) if why else ''), flush=True)
print(f'{failed} failed, work in {TMP}')
if not failed: print('PASS: restart steps')
if not failed and not a.keep: shutil.rmtree(TMP)
sys.exit(1 if failed else 0)
