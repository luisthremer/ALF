#!/usr/bin/env python3
"""#373: the three plain checkpoint scripts must do no file operations on restart sets.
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

ONE = [('.', 0), ('.', 1)]
SETS = [('Temp_0', 0), ('Temp_1', 0)]

for i, script in enumerate([PLAIN] + TEMPER):
    owners = ONE if script == PLAIN else SETS
    for suffix in ('-', 'h5'):
        tag = f'{i}{suffix}'
        current = v2('confout', owners, 3, suffix, 'new')
        history = {}
        for gen, label in ((1, 'start'), (2, 'previous')):
            older = v2('confout', owners, gen, suffix, label)
            older['confout.manifest.' + label] = older.pop('confout.manifest')
            history.update(older)
        partial = v2('confout', owners[:1], 4, suffix, 'partial')
        partial['confout.manifest.tmp'] = partial.pop('confout.manifest')
        plain_in = plain('confin', owners, suffix, 'old')
        plain_out = plain('confout', owners, suffix, 'new')
        missing = dict(current)
        del missing[name('confout', *owners[-1], 3, suffix)]
        for label, content in (
            ('first', partial), ('published', current), ('later', current | history | partial),
            ('same', current | {'confout.manifest.previous': current['confout.manifest']}),
            ('unfinished-plain-input', partial | plain_in), ('import', current | plain_in), ('missing', missing | history),
            ('damaged', current | {'confout.manifest': 'ALF-restart-manifest 1\n'}),
            ('empty', current | {'confout.manifest': ''}),
            ('extra', current | {name('confout', owners[0][0], 9, 7): 'unlisted', 'parameters': 'p'}),
        ):
            # Trap even the first attempted move, copy or removal. Repeating the script is harmless.
            d = build(f'{label} {tag}', content)
            for stop in (1, 0):
                rc, out = run(script, d, stop)
                check(d.name, rc == 0 and files(d) == content and (TMP / 'count').read_text() == '0', out)
        for label, keep in [('legacy', {}), ('stale', current | history), ('unfinished-both', partial)]:
            d = build(f'{label} {tag}', plain_in | plain_out | keep)
            rc, out = run(script, d)
            check(d.name, rc == 0 and files(d) == plain('confin', owners, suffix, 'new') | keep, out)
    both = plain('confout', owners, '-', 'x') | plain('confout', owners, 'h5', 'y')
    for label, inputs in [('plain', plain_in), ('set', current)]:
        d = build(f'both {label} {i}', both | inputs)
        rc, out = run(script, d)
        check(d.name, rc != 0 and 'Both' in out and files(d) == both | inputs, out)
    # Under a non-Bash sh the historical scripts may fail to parse. They still must not move any set.
    d = build(f'sh {i}', current)
    sp.run(['sh', str(script)], cwd=d, capture_output=True, timeout=30)
    check(d.name, files(d) == current)

check('copies', TEMPER[0].read_bytes() == TEMPER[1].read_bytes())
if bad:
    print('\n'.join(bad[:25])); print(len(bad), 'failures, work in', TMP); sys.exit(1)
shutil.rmtree(TMP)
print('PASS: restart scripts')
