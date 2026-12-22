#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Independent B8 text fixtures, B1 draw oracle and destructive-I/O controls for #371."""
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
import philox_reference as ref
from restart_fixtures import bits, example, text_record


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def stage_difference(path, data):
    """Keep the first mismatch against the input fixture after temporary cleanup."""
    try:
        with path.open('rb') as stage:
            actual = stage.read(len(data) + 32)
    except FileNotFoundError:
        return 'no stage'
    except OSError as error:
        return f'cannot inspect stage (errno {error.errno})'
    if actual == data:
        return f'stage identical to input ({len(data)} bytes)'
    offset = next((i for i, (a, b) in enumerate(zip(data, actual)) if a != b), min(len(data), len(actual)))
    row = data.count(b'\n', 0, offset) + 1
    column = offset - data.rfind(b'\n', 0, offset)
    window = slice(max(0, offset - 16), offset + 32)
    return f'row {row}, column {column}, input {data[window]!r}, stage {actual[window]!r}'


class Probe:
    def __init__(self, path, driver):
        self.path = path
        self.driver = driver
        self.count = 0

    def run(self, mode, data, expected, *, collision=False, plus=False, alternate=None):
        self.count += 1
        base = self.path / str(self.count)
        base.mkdir()
        (base / 'input').write_bytes(data)
        if alternate is not None:
            (base / 'alternate').write_bytes(alternate)
            (base / 'damaged').write_bytes(alternate[:-1])
        protected = base / ('stage' if collision else 'previous')
        protected.write_bytes(data)
        env = dict(os.environ, GFORTRAN_OPTIONAL_PLUS='1') if plus else None
        result = subprocess.run([self.driver, mode], cwd=base, timeout=30, stdout=subprocess.PIPE, env=env,
                                stderr=subprocess.STDOUT)
        out = result.stdout.decode(errors='replace').strip()
        stage = base / 'stage'
        passed = result.returncode == 0 and out.endswith(expected)
        require(passed, (self.count, mode, data[:1400], expected, result.returncode, out[-1200:],
                         '' if passed else stage_difference(stage, data)))
        require((base / 'input').read_bytes() == data and protected.read_bytes() == data, 'overwrote a checkpoint')
        if mode.startswith('reject') or mode == 'bad-write':
            require(not stage.exists(), 'attempted to stage invalid record')
        if expected != 'REFUSED' and mode != 'import':
            require(stage.is_file(), (self.count, mode, 'no stage'))
            saved = stage.read_bytes()
            if data.startswith(b'#ALF_RESTART 2\n') and saved != data:
                raise AssertionError((self.count, mode, stage_difference(stage, data)))
            return saved

    def fixture(self, values):
        path = self.path / 'fixture'
        text_record(values, path)
        data = path.read_bytes()
        path.unlink()
        return data


def import_cases(probe):
    """Import accepts another model, cache and runtime; continuation keeps rejecting each of them (#373)."""
    n, width, runtime = subprocess.check_output([probe.driver, 'layout'], text=True, cwd=probe.path).split()
    same = probe.fixture(example(0))

    def both(record, imported):
        data = probe.fixture(record)
        probe.run('reject', data, 'REFUSED')
        probe.run('import', data, imported)

    def neither(data):
        probe.run('reject', data, 'REFUSED')
        probe.run('rejectimport', data, 'REFUSED')

    probe.run('import', same, 'IMPORTED 2 9')
    both(dict(example(0), model_id=b'another model, longer than the target'), 'IMPORTED 2 37')
    both(dict(example(0), cache_id=b'other'), 'IMPORTED 2 9')
    both(dict(example(0), cache_length=3, restart_cache=[1.0, 2.0, 3.0]), 'IMPORTED 2 9')
    record = dict(example(0), cache_length=0)
    del record['cache_id'], record['restart_cache']
    both(record, 'IMPORTED 2 9')
    native = {}
    for key, value in example(0).items():
        if key == 'rng/rounds':
            native.update({'rng/runtime': b'a foreign compiler', 'rng/word_bits': 32,
                           'rng/word_count': 3, 'rng/words': [1, -2, 3]})
        if key not in ('rng/rounds', 'rng/key', 'rng/counter', 'rng/p', 'rng/has_spare', 'rng/spare'):
            native[key] = value
    native['rng/algorithm'] = 1
    both(native, 'IMPORTED 2 9')
    # Refused by both: version numbers, algorithm, owner, extents, field and cache values, state shape.
    for key, value in (('walker_id', 1), ('parameter_group', 1), ('n_time', 3), ('generation', 0),
                       ('rng/algorithm', 3), ('rng/state_version', 2), ('rng/stream_version', 2),
                       ('rng/position', -1), ('rng/p', 5)):
        neither(probe.fixture(dict(example(0), **{key: value})))
    neither(probe.fixture(dict(example(0), restart_cache=[float('nan'), 1.0])))
    # A Fortran state carries no owner key: the record's owner is the only check.
    for key in ('walker_id', 'parameter_group'):
        neither(probe.fixture(dict(native, **{key: 1})))
    for bad in ({'rng/word_bits': 64}, {'rng/word_count': 1025, 'rng/words': [0] * 1025},
                {'rng/word_count': 0, 'rng/words': []}):
        neither(probe.fixture(dict(native, **bad)))
    broken = dict(example(0), configuration=[[[7.0, 0.0] for _ in column] for column in example(0)['configuration']])
    neither(probe.fixture(broken))
    neither(same[:-1])
    neither(same + b'x\n')
    neither(same.replace(b'#ALF_RESTART 2', b'#ALF_RESTART 3', 1))
    neither(same.replace(b'model_id ', b'model_id g', 1))


def philox_cases(probe):
    for pos in range(5):
        for last in (False, True):
            if pos == 4 and not last:
                continue
            record = example(0)
            counter = [ref.U32_MAX if last else (0 if pos != 3 else ref.U32_MAX),
                       ref.U32_MAX if last else 0, 0, 0]
            key = [0x80000000 if last else 0, 0]
            spare = -0.75 if pos != 1 else -0.0
            record.update({'rng/counter': counter, 'rng/key': key, 'rng/p': pos,
                           'rng/has_spare': 1, 'rng/spare': spare, 'rng/position': 11,
                           'generation': 2**63 - 1})
            try:
                raw, _, _ = ref.take_words(key, counter, pos, 2)
                result = 'UNIFORM ' + bits(ref.uniform(*raw))
            except OverflowError:
                result = 'EXHAUSTED'
            data = probe.fixture(record)
            require(probe.run('copy', data, 'SPARE ' + bits(spare) + '\n' + result) == data, 'cursor round trip')
    # Force the processor's optional sign on GNU. The canonical format must
    # explicitly suppress it on all compilers, including within integer arrays.
    data = probe.fixture(example(0))
    require(probe.run('copy', data, 'UNIFORM 3FE78AF58993601B', plus=True) == data, 'optional plus')
    for mode in ('copy', 'empty', 'continuous'):
        record = example(0)
        if mode == 'empty':
            record.update(n_op=0, cache_length=0, configuration=[[] for _ in range(4)])
            del record['cache_id'], record['restart_cache']
        elif mode == 'continuous':
            record.update(n_op=1, configuration=[[[v, 0.]] for v in (-0., 0.1, 1.e-200, -1.e100)])
        data = probe.fixture(record)
        require(probe.run(mode, data, 'UNIFORM 3FE78AF58993601B') == data, mode)


def native_cases(probe):
    n, width, runtime = subprocess.check_output([probe.driver, 'layout'], text=True, cwd=probe.path).split()
    n, width = int(n), int(width)
    words = list(range(n))
    if n > 1:
        words[1] = -17
    values = {}
    for key, value in example(0).items():
        if key == 'rng/rounds':
            values.update({'rng/runtime': bytes.fromhex(runtime), 'rng/word_bits': width,
                           'rng/word_count': n, 'rng/words': words})
        if key not in ('rng/rounds', 'rng/key', 'rng/counter', 'rng/p', 'rng/has_spare', 'rng/spare'):
            values[key] = value
    values['rng/algorithm'] = 1
    data = probe.fixture(values)
    require(probe.run('copy', data, 'NATIVE 2 1') == data, 'native v2 round trip')
    require(probe.run('copy', data, 'NATIVE 2 1', plus=True) == data, 'native optional plus')
    alternating = example(0)
    alternating.update({'rng/has_spare': 1, 'rng/spare': -0.75, 'generation': 2**63 - 1})
    probe.run('replace', data, 'REPLACED', alternate=probe.fixture(alternating))
    for name, value in [('rng/runtime', b'other'), ('rng/word_count', n + 1), ('rng/word_count', 2**63 - 1),
                        ('rng/words', words[1:]), ('rng/words', words + [1]), ('rng/word_bits', 7),
                        ('rng/words', [2**(width - 1)] + words[1:]),
                        ('rng/words', [-2**(width - 1) - 1] + words[1:])]:
        probe.run('reject', probe.fixture({**values, name: value}), 'REFUSED')
    fields = b'1\n( +2.E0, -.5-000 )\n-1\n-1\n(-2,.25)\n1\n1\n(-1,-.75)\n1\n-1\n(1,.375)\n-1\n'
    seed = b'1*0' + b''.join(b',\n\t%d' % w for w in words[1:]) + b'\n'
    cache = b'#restart_cache\n2\n1.25D+00\n-.5\n'
    legacy = b'\n' + seed + fields
    flipped = probe.run('flip', legacy + cache, 'NATIVE 1 0')
    require(int(flipped.splitlines()[-16]) == -1, 'real flip with negative imaginary zero')
    probe.run('limit-write', legacy + cache, 'REFUSED')
    # Import (#373): a cache of another length is dropped there and refused on continuation.
    probe.run('import', legacy + cache, 'IMPORTED 1 0')
    probe.run('reject', legacy + b'#restart_cache\n3\n1\n2\n3\n', 'REFUSED')
    probe.run('import', legacy + b'#restart_cache\n3\n1\n2\n3\n', 'IMPORTED 1 0')
    probe.run('rejectimport', legacy + b'#restart_cache\n2\nNaN\n1\n', 'REFUSED')
    probe.run('rejectimport', legacy + b'extra\n', 'REFUSED')
    # Compatibility readers can still consume an old final line without LF.
    probe.run('copy', (legacy + cache).rstrip(b'\n'), 'NATIVE 1 0')
    for trailer in (cache, b'', b'#restart_cache\n0\n'):
        saved = probe.run('copy', legacy + trailer, 'NATIVE 1 0')
        require(probe.run('copy', saved, 'NATIVE 1 0') == saved, 'legacy round trip')
        rows = saved.splitlines()
        if trailer:
            start = rows.index(b'#restart_cache')
            require(list(map(float, rows[start+1:])) == ([2., 1.25, -.5] if trailer == cache else [0.]), 'cache')
            rows = rows[:start]
        require([int(v) for v in re.split(rb'[\s,]+', b' '.join(rows[:-12]).strip())] == words, 'legacy words')
        pairs = [re.findall(rb'[^\s,()]+', row) for row in rows[-12:]]
        require([[float(v) for v in row] for row in pairs] ==
                [[1], [2, -.5], [-1], [-1], [-2, .25], [1], [1], [-1, -.75], [1], [-1], [1, .375], [-1]],
                'legacy field order or value')
    for bad in (b'/', b',', b'1*', b'*0', b'0*1', b'+1*0', b'0,,', b'0;', b'2147483648', b'0 #ALF_RESTART'):
        probe.run('reject', seed.replace(b'1*0', bad) + fields, 'REFUSED')
    for bad in (b'/', b',', b';', b'1*', b'1 2', b'1,,', b'0'):
        probe.run('reject', seed + bad + fields[1:], 'REFUSED')
    for bad in (b'(1,,.2)', b'(1,.25 3)', b'(1 2,1)', b'(1,;)', b'(-1,NaN)', b'(1,1e9999)'):
        probe.run('reject', legacy.replace(b'(-2,.25)', bad), 'REFUSED')
    for trailer in (b'#ALF_RESTART 2\n', b' ' * 256 + b'3\n', cache[:-4], cache + cache,
                    cache.replace(b'-.5', b'/'), cache.replace(b'-.5', b'-.5 #ALF_RESTART 2'),
                    b'#restart_cache\n2147483646\n', b'#restart_cache\n1\n1\n'):
        probe.run('reject', legacy + trailer, 'REFUSED')
    decimal_cases(probe, seed)


def decimal_cases(probe, seed):
    def payload(items):
        body = ''.join(f'{items[i]}\n(1,{items[i+1]})\n-1\n' for i in range(0, 8, 2))
        return seed + (body + '#restart_cache\n2\n' + items[8] + '\n' + items[9] + '\n').encode()

    def round_trip(mode, values):
        expected = [bits(float(v)) for v in values]
        saved = probe.run(mode, payload(values), 'BITS ' + ' '.join(expected) + '\nNATIVE 1 0')
        # Check physical output independently, including legacy signed exponents without E.
        rows = saved.splitlines()[-16:]
        emitted = []
        for i in range(0, 12, 3):
            emitted.extend((rows[i], rows[i+1].split(b',')[1].split(b')')[0]))
        emitted.extend(rows[-2:])
        actual = [bits(float(re.sub(rb'(?<=\d)([+-]\d+)$', rb'e\1', v.strip().upper().replace(b'D', b'E'))))
                  for v in emitted]
        require(actual == expected, ('legacy output bits', actual, expected))

    # The binary64 upper rounding boundary lies between these consecutive
    # decimal values, even at 230 significant digits. Compute it independently.
    largest = int(sys.float_info.max)
    below = str(largest + (largest - int(float.fromhex('0x1.ffffffffffffep1023'))) // 2)[:230]
    above = str(int(below) + 1)
    items = ['1.7976931348623158e308', '-000.17976931348623158e309', '5e-324', '-2e-324',
             '-1e-' + '9' * 200, '0e+' + '9' * 200, '-0.', '.1', below + 'e79', '-5e-324']
    round_trip('decimals', items)
    round_trip('decimals-abrupt', items)
    # 2**-1075 = 5**1075 * 10**-1075 is halfway from zero to the first
    # subnormal. Straddle it with adjacent 220-digit decimal mantissas.
    half = str(5**1075)[:220]
    padded = '0' * 209
    edges = ['1e+' + padded + '2', '-1e-' + padded + '1', '2.2250738585072014e-308',
             '-2.2250738585072011e-308', '1.7976931348623157e308', '-0.1e-9999',
             '-0e+' + '9' * 220, '0.5e-' + padded + '4', half + 'e-543', str(int(half) + 1) + 'e-543']
    round_trip('decimals', edges)
    round_trip('decimals-abrupt', edges)
    zeros = ['-0.', '-0.', '0.', '0.', '-0e-002', '-0e-9999', '-0.', '-0.', '-0.', '0.']
    round_trip('decimals', zeros)
    for bad in ['1e9999', '-1.7976931348623159D308', '+.17976931348623159+309', above + 'e79', '9e' + '9' * 200]:
        for offset in (0, 1, 9):
            probe.run('reject-cache' if offset == 9 else 'reject-field',
                      payload(items[:offset] + [bad] + items[offset + 1:]), 'REFUSED')
    probe.run('reject-field', payload(items).replace(b'(1,', b'(1e9999,', 1), 'REFUSED')


def faults(probe):
    data = probe.fixture(example(0))
    probe.run('bad-write', data, 'REFUSED')
    probe.run('fail-write', data, 'REFUSED', collision=True)
    probe.run('limit-write', data, 'REFUSED')
    for i, b in enumerate(data):
        if b == 10:
            probe.run('reject', data[:i], 'REFUSED')
    for suffix in (b'junk', b'\n', b' ', b'#ALF_RESTART 2\n', b'\x00'):
        probe.run('reject', data + suffix, 'REFUSED')
    for key, values in [
            (b'#ALF_RESTART 2', [b'#ALF_RESTART 3', b' #ALF_RESTART 2', b'#ALF_RESTART 2 ', b'1', b'', b'X']),
            (b'walker_id 0', [b'walker_id 1', b'walker_id 00', b'walker_id ', b'walker_id +0', b'walker_id 0 /',
                              b'walker_id 4294967296', b'walker_id 0\nwalker_id 0', b'walker_id 0' + b' '*8192]),
            (b'generation 7', [b'generation 9223372036854775808', b'generation 0', b'generation -1']),
            (b'cache_length 2', [b'cache_length -1', b'cache_length 9223372036854775807']),
            (b'n_op 3', [b'n_op 0', b'n_op 4294967299', b'n_op 9223372036854775807']),
            (b'model_id 6669', [b'model_id 67', b'model_id 6769', b'model_id 6669AA']),
            (b'cache_id 4C', [b'cache_id 4c', b'cache_id 4Z']),
            (b'rng/algorithm 2', [b'rng/algorithm 0', b'rng/algorithm 1']),
            (b'rng/state_version 1', [b'rng/state_version 2']),
            (b'rng/stream_version 1', [b'rng/stream_version 0']),
            (b'rng/p 2', [b'rng/p 4', b'rng/p -1']),
            (b'rng/counter 0 0 0 0', [b'rng/counter 0 0 1 0', b'rng/counter 4294967296 0 0 0',
                                       b'rng/counter 0  0 0', b'rng/counter 0 0 0 0 0', b'rng/counter 4*0']),
            (b'rng/has_spare 0', [b'rng/has_spare 2', b'rng/has_spare -1']),
            (b'rng/spare 0000', [b'rng/spare 8000', b'rng/spare 7FF8']),
            (b'3FF0000000000000 0000000000000000', [b'3FF0000000000001 0000000000000000', b'1 0',
                                                   b'3FF0000000000000 7FF8000000000000']),
            (b'restart_cache\n3FF4', [b'restart_cache\n7FF8', b'restart_cache\n/\n3FF4'])]:
        require(key in data, 'broken mutation')
        for change in values:
            probe.run('reject', data.replace(key, change, 1), 'REFUSED')


def publication(probe):
    def write(mode, limit=0, prior=None):
        probe.count += 1
        folder = probe.path / str(probe.count)
        folder.mkdir()
        output = folder / 'confout_0'
        if prior is not None:
            output.write_bytes(prior)
        result = subprocess.run([probe.driver, mode, str(limit)], cwd=folder, timeout=30,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if prior is not None:
            require(result.returncode != 0 and b'failed to stage or verify' in result.stdout,
                    ('missed short write', mode, limit, result.returncode, result.stdout[-500:]))
            require(output.read_bytes() == prior, 'lost the previous checkpoint')
        else:
            require(result.returncode == 0, (mode, result.stdout[-500:]))
        return output.read_bytes()

    cache = write('cache')
    field = write('field')
    require(cache != field, 'indistinguishable test inputs')
    for mode, good, prior in [('cache', cache, field), ('field', field, cache)]:
        for limit in (64, len(good) // 2, len(good) - 5, len(good) - 2, len(good) - 1):
            write(mode, limit, prior)


def old_reader(probe, root):
    template = root / 'Scripts_and_Parameters_files/Start'
    parameters = re.sub(r'(?im)^(NSweep|NBin)\s*=.*$', r'\1 = 1', (template / 'parameters').read_text())

    def run(label, previous=None):
        folder = probe.path / label
        folder.mkdir()
        (folder / 'parameters').write_text(parameters)
        shutil.copyfile(template / 'seeds', folder / 'seeds')
        if previous is not None:
            (folder / 'confin_0').write_bytes(previous)
        if label == 'new':
            # A stale temporary can be an alias of another checkpoint.
            # Truncating it in place damages the other file before rename.
            (folder / 'preserved').write_bytes(previous)
            os.link(folder / 'preserved', folder / 'confout_0.tmp')
        subprocess.run([root / 'Prog/ALF.out'], cwd=folder, check=True, stdout=subprocess.PIPE, timeout=120)
        if label == 'new':
            require((folder / 'preserved').read_bytes() == previous, 'clobbered stale temporary alias')
        return (folder / 'confout_0').read_bytes()

    original = run('initial')
    staged = probe.run('start', original, 'COPIED')
    require(staged == original, 'legacy writer bytes changed')
    require(run('old', original) == run('new', staged), 'legacy reader continuation')


if __name__ == '__main__':
    with tempfile.TemporaryDirectory(dir='.') as tmp:
        probe = Probe(Path(tmp).resolve(), Path(sys.argv[1]).resolve())
        if sys.argv[2:] == ['--publication']:
            publication(probe)
        elif len(sys.argv) > 2:
            old_reader(probe, Path(sys.argv[2]).resolve())
        else:
            import_cases(probe)
            philox_cases(probe)
            native_cases(probe)
            faults(probe)
        print(f'{probe.count} restart text cases passed')
