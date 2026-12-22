#!/usr/bin/env python3
"""#373: the three out_to_in scripts with version 2 sets, killed after every step.
usage: restart_scripts.py <Scripts_and_Parameters_files>"""
import shutil, subprocess as sp, sys, tempfile, os
from pathlib import Path

top = Path(sys.argv[1]).resolve()
PLAIN = top / 'Start' / 'out_to_in.sh'
TEMPER = [top / 'Start_Tempering' / 'out_to_in_temper.sh', top / 'Start_PP' / 'out_to_in_temper.sh']
TMP = Path(tempfile.mkdtemp(prefix='restart_scripts_'))
SHIMS = TMP / 'shims'; SHIMS.mkdir()
for tool in ('mv', 'cp', 'rm'):
    f = SHIMS / tool       # kills the script instead of running its KILL_AT-th file operation
    f.write_text(f'#!/bin/sh\nn=$(($(cat "$COUNT")+1)); echo $n > "$COUNT"\n'
                 f'[ "$n" = "$KILL_AT" ] && {{ kill -9 $PPID; exit 1; }}\ncommand -p {tool} "$@"\n')
    f.chmod(0o755)

bad = []
def check(label, ok, detail=''):
    if not ok: bad.append(f'{label}: {detail}'[:600])

def files(d):
    return {str(p.relative_to(d)): p.read_text() for p in sorted(d.rglob('*')) if p.is_file()}

def build(name, content):
    d = TMP / name; d.mkdir()
    for k, v in content.items():
        p = d / k; p.parent.mkdir(exist_ok=True); p.write_text(v)
    return d

def run(script, d, kill_at=0):
    count = TMP / 'count'; count.write_text('0')
    env = dict(os.environ, COUNT=str(count), KILL_AT=str(kill_at))
    if kill_at: env['PATH'] = f'{SHIMS}:{env["PATH"]}'
    p = sp.run(['bash', str(script)], cwd=d, env=env, capture_output=True, text=True, timeout=30)
    return p.returncode, p.stdout + p.stderr

def manifest(owners, gen, suffix):
    lines = ['ALF-restart-manifest 1']
    for i, (folder, ident) in enumerate(owners):
        lines.append(f'owner {i if folder != "." else 0} {ident} {gen} {folder} {suffix} 10 0123456789ABCDEF 1 2 3 4')
    return '\n'.join(lines + ['end']) + '\n'

def name(kind, folder, ident, gen=None, suffix='-'):
    s = f'{kind}_{ident}' + (f'.g{gen}' if gen else '') + ('.h5' if suffix == 'h5' else '')
    return s if folder == '.' else f'{folder}/{s}'

def v2(kind, owners, gen, suffix, tag):
    out = {name(kind, f, i, gen, suffix): f'{tag} {f} {i}' for f, i in owners}
    out[f'{kind}.manifest'] = manifest(owners, gen, suffix)
    return out

def plain(kind, owners, suffix, tag):
    return {name(kind, f, i, suffix=suffix): f'{tag} {f} {i}' for f, i in owners}

def scenario(label, script, start, expected):
    """One uninterrupted run, then a kill before every file operation followed by a rerun."""
    d = build(label, start)
    rc, out = run(script, d)
    check(label, rc == 0, out)
    check(label, files(d) == expected, f'got {sorted(files(d))} want {sorted(expected)}')
    for n in range(1, 60):
        k = build(f'{label}-kill{n}', start)
        rc, out = run(script, k, kill_at=n)
        if rc == 0:
            check(f'{label} kill{n}', files(k) == expected, 'end state')
            break
        now = files(k)
        # ALF must refuse (out_to_in.pending) unless nothing changed yet or the new set is complete.
        rest = {x: y for x, y in now.items() if not x.startswith('out_to_in.pending') and not x.endswith('.tmp')}
        check(f'{label} kill{n}', 'out_to_in.pending' in now or rest == start or rest == expected, f'no marker: {sorted(now)}')
        rc, out = run(script, k)
        check(f'{label} kill{n} rerun', rc == 0, out)
        check(f'{label} kill{n} rerun', files(k) == expected, f'got {sorted(files(k))}')
    else:
        bad.append(f'{label}: more than 59 file operations')
    return n

def aside(content):
    """The names of a restart set once a script has set it aside."""
    return {(k.rsplit('/', 1)[0] + '/' if '/' in k else '') + 'replaced.' + k.rsplit('/', 1)[-1]: x
            for k, x in content.items()}

def imported(owners, gen, suffix):
    """What ALF leaves when it imports from the input set."""
    return {'confin.manifest.imported': manifest(owners, gen, suffix)}

def layout(owners, label, script):
    keep = {name('confout', owners[0][0], 9, 7): 'unnamed output', name('confin', owners[0][0], 9, 1): 'unnamed input',
            'parameters': 'p'}
    for suffix in ('-', 'h5'):
        t = f'{label}{suffix}'.replace('-', 'text')
        # A leftover of an unfinished set stays untouched in every case but the refusal below.
        scenario(t + '-v2-v2', script, v2('confin', owners, 1, suffix, 'old') | v2('confout', owners, 3, suffix, 'new') | keep,
                 {k.replace('confout', 'confin'): x for k, x in v2('confout', owners, 3, suffix, 'new').items()}
                 | aside(v2('confin', owners, 1, suffix, 'old')) | keep)
        scenario(t + '-legacy-v2', script, plain('confin', owners, suffix, 'old') | v2('confout', owners, 3, suffix, 'new') | keep,
                 {k.replace('confout', 'confin'): x for k, x in v2('confout', owners, 3, suffix, 'new').items()}
                 | {k.replace('confin', 'replaced.confin'): x for k, x in plain('confin', owners, suffix, 'old').items()} | keep)
        keep2 = {k: x for k, x in keep.items() if not k.split('/')[-1].startswith('confout')}
        scenario(t + '-v2-legacy', script, v2('confin', owners, 2, suffix, 'old') | imported(owners, 2, suffix)
                 | plain('confout', owners, suffix, 'new') | keep2,
                 plain('confin', owners, suffix, 'new') | aside(v2('confin', owners, 2, suffix, 'old')) | keep2)
        # A second replacement removes the set aside before; only then.
        scenario(t + '-second', script, aside(v2('confin', owners, 1, suffix, 'older')) | v2('confin', owners, 2, suffix, 'old')
                 | v2('confout', owners, 3, suffix, 'new'),
                 {k.replace('confout', 'confin'): x for k, x in v2('confout', owners, 3, suffix, 'new').items()}
                 | aside(v2('confin', owners, 2, suffix, 'old')))
        scenario(t + '-first-v2', script, v2('confout', owners, 1, suffix, 'new'),
                 {k.replace('confout', 'confin'): x for k, x in v2('confout', owners, 1, suffix, 'new').items()})

def previous(owners, label, script):
    """confout.manifest.previous: what only it names goes with it; what the current one names stays."""
    out = v2('confout', owners, 3, '-', 'new')
    prev = {name('confout', f, i, 2): f'prev {f} {i}' for f, i in owners}
    prev['confout.manifest.previous'] = manifest(owners, 2, '-')
    moved = {k.replace('confout', 'confin'): x for k, x in out.items()}
    old = v2('confin', owners, 1, '-', 'old')
    scenario(label + '-previous', script, old | out | prev, moved | aside(old))
    scenario(label + '-previous-same', script, old | out | {'confout.manifest.previous': out['confout.manifest']},
             moved | aside(old))

def notice(label, script, start):
    d = build(label, start)
    rc, out = run(script, d)
    check(label, rc == 0 and files(d) == start and 'unfinished' in out, f'rc={rc} {out} {sorted(files(d))}')

def refused(label, script, start, *words):
    d = build(label, start)
    rc, out = run(script, d)
    check(label, rc != 0 and files(d) == start and all(w in out for w in words), f'rc={rc} {out} {sorted(files(d))}')

ONE = [('.', 0), ('.', 1)]
SETS = [('Temp_0', 0), ('Temp_1', 0)]
layout(ONE, 'plain', PLAIN)
for i, script in enumerate(TEMPER):
    layout(SETS, f'temper{i}', script)

previous(ONE, 'plain', PLAIN)
previous(SETS, 'temper', TEMPER[0])

for i, script in enumerate([PLAIN] + TEMPER):
    owners = ONE if script == PLAIN else SETS
    partial = {name('confout', owners[0][0], owners[0][1], 1): 'partial'}
    refused(f'unfinished{i}', script, partial, 'unfinished set')
    part = plain('confin', owners, '-', 'old') | partial
    notice(f'unfinished-plain-input{i}', script, part)
    notice(f'unfinished-v2-input{i}', script, v2('confin', owners, 1, '-', 'old') | partial)
    refused(f'unfinished-both{i}', script, part | plain('confout', owners, '-', 'x'), 'unfinished set')
    two = plain('confin', owners, '-', 'old') | plain('confout', owners, '-', 'x') | plain('confout', owners, 'h5', 'y')
    refused(f'two-formats{i}', script, v2('confin', owners, 1, '-', 'old') | plain('confout', owners, '-', 'x')
            | plain('confout', owners, 'h5', 'y'), 'Both')
    refused(f'two-formats-plain{i}', script, two, 'Both')
    refused(f'both{i}', script, plain('confout', owners, '-', 'x') | v2('confout', owners, 2, '-', 'y'), 'remove one')
    d = build(f'incomplete{i}', {'confout.manifest': 'ALF-restart-manifest 1\n'})
    rc, out = run(script, d)
    check(f'incomplete{i}', rc != 0 and 'incomplete' in out and (d / 'confout.manifest').exists(), out)
    d = build(f'missing{i}', {k: x for k, x in v2('confout', owners, 2, '-', 'y').items() if k.endswith('manifest')})
    rc, out = run(script, d)
    check(f'missing{i}', rc != 0 and 'missing' in out and not (d / 'out_to_in.pending').exists(), out)
    # Nothing replaces a set unless every owner of it has new output that is known to be new.
    for suffix in ('-', 'h5'):
        t = f'{i}{suffix}'
        old = v2('confin', owners, 1, suffix, 'old')
        got = imported(owners, 1, suffix)
        lost = name('confout', owners[1][0], owners[1][1])
        some = plain('confout', owners[:1], suffix, 'new')
        refused(f'partial{t}', script, old | got | some, 'missing', lost)
        refused(f'partial-output-set{t}', script, old | {k: x for k, x in v2('confout', owners, 2, suffix, 'new').items()
                if k != name('confout', owners[1][0], owners[1][1], 2, suffix)}, 'missing',
                name('confout', owners[1][0], owners[1][1], 2, suffix))
        refused(f'stale{t}', script, old | plain('confout', owners, suffix, 'stale'), 'may be older')
        refused(f'stale-receipt{t}', script, old | imported(owners, 7, suffix) | plain('confout', owners, suffix, 'stale'),
                'may be older')
        refused(f'empty-marker-partial{t}', script, old | some | {'out_to_in.pending': ''}, 'pending is empty')
        d = build(f'empty-marker{t}', old | {'out_to_in.pending': ''})
        rc, out = run(script, d)
        check(f'empty-marker{t}', rc == 0 and files(d) == old, f'rc={rc} {out} {sorted(files(d))}')

# sh is bash on macOS and dash on many Linux systems: the script works or names bash.
for i, script in enumerate([PLAIN] + TEMPER):
    owners = ONE if script == PLAIN else SETS
    start = v2('confout', owners, 1, '-', 'new')
    d = build(f'sh{i}', start)
    p = sp.run(['sh', str(script)], cwd=d, capture_output=True, text=True, timeout=30)
    moved = {k.replace('confout', 'confin'): x for k, x in start.items()}
    check(f'sh{i}', (p.returncode == 0 and files(d) == moved)
          or (p.returncode != 0 and 'bash' in p.stderr and 'syntax' not in p.stderr.lower() and files(d) == start),
          f'rc={p.returncode} {p.stderr}')

# Without any set the renaming is the plain one.
for i, script in enumerate([PLAIN] + TEMPER):
    owners = ONE if script == PLAIN else SETS
    for suffix in ('-', 'h5'):
        d = build(f'legacy{i}{suffix}', plain('confin', owners, suffix, 'old') | plain('confout', owners, suffix, 'new'))
        rc, out = run(script, d)
        check(f'legacy{i}{suffix}', rc == 0 and files(d) == plain('confin', owners, suffix, 'new'), out)

blocks = [s.read_text().split('# >>> restart sets')[1].split('# <<< restart sets')[0] for s in [PLAIN] + TEMPER]
check('copies', len(set(blocks)) == 1, 'the restart-set block differs between the scripts')

if bad:
    print('\n'.join(bad[:25])); print(len(bad), 'failures, work in', TMP); sys.exit(1)
shutil.rmtree(TMP)
print('PASS: restart scripts')
