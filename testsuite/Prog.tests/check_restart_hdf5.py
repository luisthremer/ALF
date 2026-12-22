#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""HDF5 restart codec and publication (#372, #265). Expected values: restart_fixtures (B8), philox_reference (B1), DESIGN.md. Never the codec.
Usage: check_restart_hdf5.py DRIVER self|fixtures|disabled [ALF-root]   (fixtures needs h5py, else exit 77)"""
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
import philox_reference as ref
from restart_fixtures import bits, example, hdf_record


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def locate(driver, text):
    """Source lines of the driver addresses in a traceback, where addr2line exists."""
    addresses = re.findall(re.escape(Path(driver).name) + r'\(\) \[(0x[0-9a-f]+)\]', text)
    tool = shutil.which('addr2line')
    if addresses and tool:
        p = subprocess.run([tool, '-f', '-e', str(driver), *addresses], stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=60)
        print('--- addr2line', ' '.join(addresses))
        print(p.stdout.decode(errors='replace'), flush=True)


def guarded(failures, label, check, *args):
    """Run one independent check; report it and go on, so no failure hides another."""
    try:
        check(*args)
        print(f'CHECK {label} passed', flush=True)
    except (AssertionError, OSError, subprocess.TimeoutExpired) as e:
        print(f'CHECK {label} FAILED: {e!r}'[:6000], flush=True)
        failures.append(label)


def run(driver, folder, *args, fails=False):
    p = subprocess.run([driver, *map(str, args)], cwd=folder, timeout=120, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT)
    for line in p.stdout.decode(errors='replace').splitlines():
        if line.startswith('DIAG '):
            print(line, flush=True)  # hosted CI shows the output of passing tests (ctest -VV)
    if (p.returncode != 0) != fails:
        locate(driver, p.stdout.decode(errors='replace'))
    require((p.returncode != 0) == fails, (args, p.returncode, p.stdout[-4000:]))
    return p.stdout.decode(errors='replace')


def rows(out, key):
    return [line.split()[1:] for line in out.splitlines() if line.split()[:1] == [key]]


def check_types(path, record):
    """Read the codec's output with h5py and compare types, shapes and bits with the fixture."""
    import h5py
    import numpy as np
    with h5py.File(path) as h:
        require(set(h.attrs) == {'restart_version'} and h.attrs.get_id('restart_version').dtype.str == '<i8'
                and h.attrs['restart_version'].shape == (), 'version attribute')
        names = {k for k in record if k != 'restart_version'}
        found = {k for k in h if k != 'rng'} | {'rng/' + k for k in h['rng']}
        require(found == names, (found ^ names))
        for name in names:
            value = record[name]
            dtype = '|u1' if isinstance(value, bytes) else \
                '<f8' if name in ('configuration', 'restart_cache', 'rng/spare') else '<i8'
            expected = np.frombuffer(value, dtype='u1') if isinstance(value, bytes) else np.array(value, dtype=dtype)
            d = h[name]
            require(d.dtype.str == dtype and d.shape == expected.shape and d[()].tobytes() == expected.tobytes(), name)


def positive(driver, tmp):
    for pos in range(5):
        r = example(0)
        counter = [ref.U32_MAX, ref.U32_MAX if pos == 4 else 0, 0, 0]
        r.update({'rng/counter': counter, 'rng/p': pos, 'rng/has_spare': 1, 'rng/spare': -0.0 if pos == 1 else -0.75,
                  'rng/position': 11})
        folder = tmp / f'p{pos}'
        folder.mkdir()
        hdf_record(r, folder / 'input')
        out = run(driver, folder, 'copy')
        require(rows(out, 'META') == [[str(v) for v in (2, 0, 0, 7, 3, 9, 18, 9, 11, 2)]], out)
        flat = [bits(float(x)) for row in r['configuration'] for pair in row for x in pair]
        require(rows(out, 'FIELD') == [flat] and rows(out, 'CACHE') == [[bits(1.25), bits(-0.5)]], out)
        require(rows(out, 'SPARE') == [[bits(r['rng/spare'])]], out)
        expected, ctr, p = [], counter, pos
        for _ in range(4):
            try:
                raw, ctr, p = ref.take_words([0, 0], ctr, p, 2)
            except OverflowError:
                break
            expected.append([bits(ref.uniform(*raw))])
        require(rows(out, 'UNIFORM') == expected, (pos, expected, out))
        check_types(folder / 'stage', r)
    # Frozen value from DESIGN.md, independent of philox_reference.
    folder = tmp / 'design'
    folder.mkdir()
    hdf_record(example(0), folder / 'input')
    require(rows(run(driver, folder, 'copy'), 'UNIFORM')[0] == ['3FE78AF58993601B'], 'DESIGN draw')
    empty = example(0)
    empty.update(n_op=0, cache_length=0)
    del empty['cache_id'], empty['restart_cache']
    import numpy as np
    empty['configuration'] = np.empty((4, 0, 2))
    folder = tmp / 'empty'
    folder.mkdir()
    hdf_record(empty, folder / 'input')
    run(driver, folder, 'empty')


def negative(driver, tmp):
    import h5py
    import numpy as np

    def replace(name, **kw):
        def change(h):
            del h[name]
            h.create_dataset(name, **kw)
        return change

    def version(value, dtype):
        def change(h):
            del h.attrs['restart_version']
            h.attrs.create('restart_version', value, dtype=dtype)
        return change

    cases = {
        # invalid shape
        'field-2d': replace('configuration', data=np.zeros((4, 3))),
        'field-transposed': replace('configuration', data=np.ones((3, 4, 2))),
        'key-short': replace('rng/key', data=[0], dtype='<i8'),
        'scalar-as-vector': replace('walker_id', data=[0], dtype='<i8'),
        'null-space': replace('walker_id', shape=None, dtype='<i8'),
        # invalid type
        'i32': replace('walker_id', data=0, dtype='<i4'),
        'big-endian': replace('rng/key', data=[0, 0], dtype='>i8'),
        'float32-field': replace('configuration', data=np.array(example(0)['configuration'], dtype='<f4')),
        'signed-bytes': replace('model_id', data=list(b'fixture-A'), dtype='i1'),
        'high-byte': replace('model_id', data=list(b'fixture-\xc1'), dtype='u1'),
        # version and marker
        'version-3': version(3, '<i8'),
        'version-wraps': version(2**32 + 2, '<i8'),
        'version-i32': version(2, '<i4'),
        'marker-gone': lambda h: h.attrs.__delitem__('restart_version'),
        # missing group and members
        'no-rng': lambda h: h.__delitem__('rng'),
        'no-field': lambda h: h.__delitem__('configuration'),
        'soft-link': lambda h: (h.__delitem__('walker_id'),
                                h.__setitem__('walker_id', h5py.SoftLink('/parameter_group'))),
        'alias': lambda h: (h.__delitem__('walker_id'), h.__setitem__('walker_id', h['parameter_group'])),
        'unwritten': replace('walker_id', shape=(), dtype='<i8'),
        'extra': lambda h: h.create_dataset('unknown', data=1),
        'extra-attr': lambda h: h['configuration'].attrs.create('x', 1),
        # stale cache
        'stale-cache-id': replace('cache_id', data=list(b'L4-B'), dtype='u1'),
        'stale-model': replace('model_id', data=list(b'fixture-B'), dtype='u1'),
        'cache-nan': lambda h: h['restart_cache'].__setitem__(1, np.nan),
        # out-of-range extent: must be refused before narrowing or allocation
        'huge-n_op': lambda h: h['n_op'].__setitem__((), 2**32 + 3),
        'huge-field': replace('configuration', shape=(4, 3 + 2**32, 2), dtype='<f8'),
        'huge-model': replace('model_id', shape=(2**32 + 9,), dtype='u1'),
        'huge-cache': replace('restart_cache', shape=(2**32 + 2,), dtype='<f8'),
    }
    control = tmp / 'control'
    control.mkdir()
    hdf_record(example(0), control / 'input')
    require(rows(run(driver, control, 'copy'), 'META'), 'the unchanged record must be accepted')
    for name, change in cases.items():
        folder = tmp / name
        folder.mkdir()
        hdf_record(example(0), folder / 'input')
        with h5py.File(folder / 'input', 'r+') as h:
            change(h)
        before = (folder / 'input').read_bytes()
        require(run(driver, folder, 'reject').strip().endswith('REFUSED'), name)
        require((folder / 'input').read_bytes() == before and not (folder / 'stage').exists(), name)
        # A configuration-only import (#373) accepts another model or cache identity and nothing else.
        foreign = name in ('stale-model', 'stale-cache-id', 'high-byte')
        out = run(driver, folder, 'import' if foreign else 'rejectimport').strip()
        require(out.endswith('IMPORTED' if foreign else 'REFUSED'), 'import ' + name)
    for name, record in (('longer-model', dict(example(0), model_id=b'a model with a longer name')),
                         ('other-cache', dict(example(0), cache_length=3, restart_cache=[1.0, 2.0, 3.0]))):
        folder = tmp / name
        folder.mkdir()
        hdf_record(record, folder / 'input')
        require(run(driver, folder, 'reject').strip().endswith('REFUSED'), name)
        require(run(driver, folder, 'import').strip().endswith('IMPORTED'), 'import ' + name)


def legacy(driver, tmp):
    """Legacy inputs for the staged and production readers, and the old-reader layout of the writer."""
    import h5py
    import numpy as np
    field = np.array(example(0)['configuration'], dtype='<f8')
    words = [0, -1, 2, -3, 4, -5, 6, -7]

    def make(folder, seed='<i4', conf=field, cache=(1.25, -0.5), change=None):
        folder.mkdir()
        with h5py.File(folder / 'input', 'x') as h:
            h.create_dataset('seed', data=np.array(words, dtype=seed))
            h.create_dataset('configuration', data=conf)
            if cache is not None:
                h.create_dataset('restart_cache', data=np.array(cache, dtype='<f8'))
            if change:
                change(h)

    for tag, kw in [('le4', {}), ('be4', {'seed': '>i4', 'conf': field.astype('>f8')}), ('le8', {'seed': '<i8'}),
                    ('rank2', {'conf': field[:, :, 0]})]:
        make(tmp / tag, **kw)
        out = run(driver, tmp / tag, 'prod-read')
        require(rows(out, 'SEED') == [[str(w) for w in words]], out)
    # The staged reader needs the seed length of this compiler: the committed 8-word inputs are GNU only.
    make(tmp / 'staged', seed='>i8')
    out = run(driver, tmp / 'staged', 'words')
    if out.split() == [str(len(words))]:
        out = run(driver, tmp / 'staged', 'legacy')
        require(rows(out, 'WORDS') == [[str(w) for w in words]] and rows(out, 'UNIFORM') == rows(out, 'INTRINSIC'), out)
    # Today's reader accepts all four of these (hdf-prep/exercise.py): red before the change (open question Q1).
    for tag, change in [
            ('extra-group', lambda h: h.create_group('unknown')),
            ('extra-attr', lambda h: h['seed'].attrs.create('restart_version', 2)),
            ('unwritten', lambda h: (h.__delitem__('configuration'),
                                     h.create_dataset('configuration', shape=field.shape, dtype='<f8'))),
            ('int-cache', lambda h: (h.__delitem__('restart_cache'),
                                     h.create_dataset('restart_cache', data=[1, 0], dtype='<i8')))]:
        make(tmp / tag, change=change)
        run(driver, tmp / tag, 'prod-read', fails=True)


def publication(driver, tmp):
    """#265: any failed create, write or close keeps the last good confout_0."""
    folder = tmp / 'pub'
    folder.mkdir()
    target = folder / 'confout_0'
    out = run(driver, folder, 'prod-write', 0)
    require('WRITTEN F' in out, out)
    good = b'previous checkpoint\n'
    bad = []
    for n in range(1, 500):
        for name in os.listdir(folder):
            os.unlink(folder / name)
        target.write_bytes(good)
        p = subprocess.run([driver, 'prod-write', str(n)], cwd=folder, timeout=60, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT)
        if b'WRITTEN F' in p.stdout:
            require(p.returncode == 0 and n > 20, (n, p.stdout[-500:]))
            break
        kept = target.is_file() and target.read_bytes() == good
        stopped = p.returncode != 0 and b'io_conf_write_h5: cannot' in p.stdout  # a crash prints no such line
        alone = sorted(os.listdir(folder)) == ['confout_0']
        if not (kept and stopped and alone):
            bad.append((n, p.returncode, 'checkpoint kept' if kept else 'LOST CHECKPOINT',
                        'stopped by ALF' if stopped else 'NO ALF STOP',
                        'no stage' if alone else 'stage left behind ' + str(os.listdir(folder))))
            if len(bad) == 1:
                print(p.stdout[-3000:].decode(errors='replace'))
                locate(driver, p.stdout.decode(errors='replace'))
    else:
        raise AssertionError(('sweep did not end', bad[:20]))
    require(not bad, ('bad statuses', len(bad), 'of', n - 1, bad[:20]))
    for name in os.listdir(folder):
        os.unlink(folder / name)
    # Real write failures: the file size limit stops HDF5 itself.
    for limit in (64, 1000, 3000):
        target.write_bytes(good)
        out = run(driver, folder, 'prod-limit', limit, fails=True)
        require('WRITTEN' not in out and target.read_bytes() == good, ('lost checkpoint at limit', limit))
        require('io_conf_write_h5: cannot' in out, ('no ALF stop at limit', limit, out[-1500:]))
        require(sorted(os.listdir(folder)) == ['confout_0'], ('stage left behind', limit, os.listdir(folder)))
    # A stale temporary that aliases another checkpoint is replaced, never opened.
    target.write_bytes(good)
    (folder / 'preserved').write_bytes(good)
    os.link(folder / 'preserved', folder / 'confout_0.tmp')
    run(driver, folder, 'prod-write', 0)
    require((folder / 'preserved').read_bytes() == good and not (folder / 'confout_0.tmp').exists(), 'alias')


# Cases the driver writes with raw HDF5 calls; each must be refused. Runs without h5py.
MALFORMED = ('field-2d', 'field-f32', 'key-short', 'scalar-as-vector', 'owner-i32', 'key-bigendian',
             'version-3', 'version-i32', 'marker-gone', 'no-rng', 'no-field', 'stale-model', 'stale-cache-id',
             'cache-nan', 'huge-n_op', 'huge-field', 'huge-cache', 'unwritten', 'soft-link', 'alias',
             'external-link', 'extra-member', 'extra-attr', 'external-store', 'virtual-data')


LEGACY_GOOD = ('legacy-le', 'legacy-be', 'legacy-chunks')
LEGACY_BAD = ('legacy-extra-group', 'legacy-soft', 'legacy-half', 'legacy-never', 'legacy-external-link',
              'legacy-external-store', 'legacy-u64be')


def raw_cases(driver, tmp):
    words = ['0', '-1', '2', '-3', '4', '-5', '6', '-7']
    flat = [bits(float(x)) for row in example(0)['configuration'] for pair in row for x in pair]
    # The accepted controls come first: a codec that refuses everything fails before any reject case.
    require('SPACE' in run(driver, tmp, 'space-status'), 'space status')
    for name in ('base', 'distinct', 'native', 'legacy-staged', 'empty-record', 'empty-length', *MALFORMED,
                 *LEGACY_GOOD, *LEGACY_BAD):
        folder = tmp / name
        folder.mkdir()
        run(driver, folder, 'make', name)
        if name == 'base':
            out = run(driver, folder, 'copy')
            require(rows(out, 'FIELD') == [flat] and rows(out, 'UNIFORM')[0] == ['3FE78AF58993601B'], out)
        elif name == 'native':
            out = run(driver, folder, 'copy')
            require(rows(out, 'FIELD') == [flat] and rows(out, 'UNIFORM') == rows(out, 'INTRINSIC')
                    and len(rows(out, 'UNIFORM')) == 4, out)
        elif name == 'legacy-staged':
            out = run(driver, folder, 'legacy')
            require(rows(out, 'FIELD') == [flat] and rows(out, 'UNIFORM') == rows(out, 'INTRINSIC'), out)
        elif name in MALFORMED:
            require(run(driver, folder, 'reject').strip().endswith('REFUSED'), name)
        elif name == 'distinct':
            out = run(driver, folder, 'distinct')
            counter = (1000000007, 42, 5, 3)
            raw, _, _ = ref.take_words((11256099, 0), counter, 0, 2)
            require(rows(out, 'META') == [[str(v) for v in (2, 5, 3, 7, 3, 9, 18, 9, 1, 2)]]
                    and rows(out, 'UNIFORM')[0] == [bits(ref.uniform(*raw))], out)
        elif name == 'empty-record':
            run(driver, folder, 'empty')
        elif name == 'empty-length':
            require(run(driver, folder, 'reject-empty').strip().endswith('REFUSED'), name)
        elif name in LEGACY_GOOD:
            require(rows(run(driver, folder, 'prod-read'), 'SEED') == [words], name)
        else:
            run(driver, folder, 'prod-read', fails=True)
            require(run(driver, folder, 'legacy-reject').strip().endswith('REFUSED'), name)


def verify_raw(driver, tmp):
    """h5py as the independent reader: every raw case differs from the B8 record in the named way only."""
    import h5py
    import numpy as np

    def differences(path):
        r, found = example(0), set()
        with h5py.File(path) as h:
            version = h.attrs.get_id('restart_version') if 'restart_version' in h.attrs else None
            if version is None or h.attrs['restart_version'] != 2 or version.dtype.str != '<i8':
                found.add('@version')
            found |= {'@' + a for a in h.attrs if a != 'restart_version'}
            names = {k for k in r if k != 'restart_version'}
            present = {k for k in h if k != 'rng'}
            if 'rng' in h:
                present |= {'rng/' + k for k in h['rng']}
            found |= names ^ present
            addresses = []
            for name in names & present:
                if not isinstance(h.get(name, getlink=True), h5py.HardLink):
                    found.add(name)
                    continue
                d = h[name]
                addresses.append((h5py.h5o.get_info(d.id).addr, name))
                value = r[name]
                dtype = '|u1' if isinstance(value, bytes) else \
                    '<f8' if name in ('configuration', 'restart_cache', 'rng/spare') else '<i8'
                expected = np.frombuffer(value, dtype='u1') if isinstance(value, bytes) else np.array(value, dtype=dtype)
                if d.id.get_create_plist().get_external_count() \
                        or d.id.get_create_plist().get_layout() == h5py.h5d.VIRTUAL:
                    found.add(name)
                    continue
                if d.dtype.str != dtype or d.shape != expected.shape or (
                        d.size and d.id.get_space_status() != h5py.h5d.SPACE_STATUS_ALLOCATED) \
                        or d[()].tobytes() != expected.tobytes():
                    found.add(name)
            seen = [a for a, _ in addresses]
            found |= {n for a, n in addresses if seen.count(a) > 1}
        return found

    expected = {'base': set(), 'field-2d': {'configuration'}, 'field-f32': {'configuration'}, 'key-short': {'rng/key'},
                'scalar-as-vector': {'walker_id'}, 'owner-i32': {'walker_id'}, 'key-bigendian': {'rng/key'},
                'version-3': {'@version'}, 'version-i32': {'@version'}, 'marker-gone': {'@version'},
                'no-rng': {k for k in example(0) if k.startswith('rng/')}, 'no-field': {'configuration'},
                'stale-model': {'model_id'}, 'stale-cache-id': {'cache_id'}, 'cache-nan': {'restart_cache'},
                'huge-n_op': {'n_op'}, 'huge-field': {'configuration'}, 'huge-cache': {'restart_cache'},
                'unwritten': {'restart_cache'}, 'soft-link': {'walker_id'}, 'alias': {'walker_id', 'parameter_group'},
                'external-link': {'walker_id'}, 'extra-member': {'unknown'}, 'extra-attr': {'@extra'},
                'external-store': {'restart_cache'}, 'virtual-data': {'restart_cache'},
                'distinct': {'walker_id', 'parameter_group', 'rng/key', 'rng/counter', 'rng/p'}}
    require(set(expected) == {'base', 'distinct', *MALFORMED}, 'case list')
    for name, difference in expected.items():
        folder = tmp / name
        folder.mkdir()
        run(driver, folder, 'make', name)
        found = differences(folder / 'input')
        require(found == difference, (name, found, difference))
    for name in (*LEGACY_GOOD, *LEGACY_BAD):
        folder = tmp / name
        folder.mkdir()
        run(driver, folder, 'make', name)
        with h5py.File(folder / 'input') as h:
            links = {k: isinstance(h.get(k, getlink=True), h5py.HardLink) for k in h}
            require(set(links) - {'unknown'} == {'seed', 'configuration', 'restart_cache'}, name)
            require(('unknown' in links) == (name == 'legacy-extra-group'), name)
            require(links['restart_cache'] == (name not in ('legacy-soft', 'legacy-external-link')), name)
            require(h['seed'].dtype.str == {'legacy-be': '>i4', 'legacy-u64be': '>u8'}.get(name, '<i4'), name)
            conf = h['configuration']
            require(conf.chunks == (2, 3, 2) if name in
                    ('legacy-chunks', 'legacy-half', 'legacy-never') else conf.chunks is None, (name, conf.chunks))
            written = conf.id.get_space_status()
            require(written == {'legacy-half': h5py.h5d.SPACE_STATUS_PART_ALLOCATED,
                                'legacy-never': h5py.h5d.SPACE_STATUS_NOT_ALLOCATED}
                    .get(name, h5py.h5d.SPACE_STATUS_ALLOCATED), (name, written))
            if name == 'legacy-external-store':
                require(h['restart_cache'].id.get_create_plist().get_external_count() == 1, name)


def self_steps(driver, tmp):
    """Each step in its own process and folder, so one crash hides no other. NVHPC traces a signal."""
    env = dict(os.environ, NVCOMPILER_TERM='trace')
    failed, output = [], {}

    def step(name, *args, expect=None):
        """expect: the tag of the success line a step that exits 0 must have written."""
        label = '-'.join([name, *map(str, args)]) if name == 'fail' else name
        folder = tmp / ('step-' + label)
        folder.mkdir()
        try:
            p = subprocess.run([driver, name, *map(str, args)], cwd=folder, env=env, timeout=120,
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            code, out, err = p.returncode, p.stdout, p.stderr
        except subprocess.TimeoutExpired as e:
            code, out, err = 'timeout', e.stdout or b'', e.stderr or b''
        output[label] = out.decode(errors='replace')
        print(f'STEP {label} {" ".join(map(str, args))} exit={code}')
        for line in output[label].splitlines():
            print('  ' + line)
        if code != 0:
            failed.append((label, code))
            print(f'--- stderr of {label}')
            print(err.decode(errors='replace'))
            print(f'--- end of {label}')
            locate(driver, err.decode(errors='replace'))
        elif expect and not rows(output[label], expect):
            failed.append((label, f'exit 0 without {expect}'))
        sys.stdout.flush()
        return output[label]

    step('write1')
    step('refill', expect='REFILLED')
    step('write2', expect='WROTE2')
    step('hooks', expect='HOOKS')
    step('fail', 1, expect='INJECTED')
    step('fail', 4, expect='INJECTED')
    step('delete-idiom')
    step('fresh-record')
    for kind in ('v2-fortran', 'v2-philox', 'legacy'):
        out = step('round-' + kind, expect='ROUNDTRIP')
        require(rows(out, 'ROUNDTRIP') in ([[kind]], []), kind)
    read = rows(step('sweep-read'), 'READSWEEP')
    step('sweep-write', read[0][0] if read else 0)
    require(not failed, ('failed steps', failed))
    require(read and rows(output['sweep-write'], 'WRITESWEEP'), 'sweeps did not report')


def codec_failures(driver, tmp, failures):
    guarded(failures, 'self steps', self_steps, driver, tmp)
    # Any file a step wrote with the own record serves as the existing checkpoint.
    written = [p for p in (tmp / 'step-sweep-read/input', tmp / 'step-write1/w1') if p.is_file()]
    folder = tmp / 'fail'
    folder.mkdir()
    if not written:
        failures.append('collide and limit: no step left a file')
        return
    before = written[0].read_bytes()

    def refused(*args):
        (folder / 'input').write_bytes(before)
        (folder / 'stage').unlink(missing_ok=True)
        run(driver, folder, *args)
        require((folder / 'input').read_bytes() == before, ('input changed', args))

    guarded(failures, 'collide', refused, 'collide')
    for limit in (64, len(before) // 2, len(before) - 1):
        guarded(failures, f'limit {limit}', refused, 'limit', limit)


if __name__ == '__main__':
    driver, what = Path(sys.argv[1]).resolve(), sys.argv[2]
    if what == 'fixtures':
        try:
            import h5py  # noqa: F401
        except ImportError:
            sys.exit(77)
    with tempfile.TemporaryDirectory(dir='.') as name:
        tmp = Path(name).resolve()
        if what == 'disabled':
            (tmp / 'input').write_bytes(b'x')
            require(run(driver, tmp, 'copy').strip().endswith('REFUSED'), 'non-HDF5 handling')
        elif what == 'self':
            failures = []
            guarded(failures, 'raw cases', raw_cases, driver, tmp)
            codec_failures(driver, tmp, failures)
            guarded(failures, 'publication', publication, driver, tmp)
            require(not failures, ('failed', failures))
        else:
            for check in (verify_raw, positive, negative, legacy):
                sub = tmp / check.__name__
                sub.mkdir()
                check(driver, sub)
    print('restart hdf5', what, 'passed')
