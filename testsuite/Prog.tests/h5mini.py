"""Read and edit HDF5 files of the restart tests with the built restart_h5tool: no h5py, no numpy (#373).
ALF_H5TOOL names the program; CMake sets it for HDF5 builds."""
import os, struct, subprocess as sp, tempfile
from pathlib import Path

def tool(*args):
    return sp.run([os.environ['ALF_H5TOOL'], *map(str, args)], check=True, capture_output=True, text=True, timeout=60).stdout

def dump(path):
    """{'/group/name' or '/group@attribute': (tag, kind, element size, extents, bytes)}"""
    out = {}
    for line in tool('dump', path).splitlines():
        words = line.split()
        tag, name, kind, size, rank = words[:5]
        extents = tuple(map(int, words[5:5 + int(rank)]))
        rest = words[5 + int(rank):]
        out[name] = (tag, kind, int(size), extents, bytes.fromhex(rest[0]) if rest else b'')
    return out

def datasets(path, prefix=''):
    """[(name, extents, bytes)] of every dataset whose name starts with prefix."""
    return sorted((n[1:], v[3], v[4]) for n, v in dump(path).items() if v[0] == 'D' and n[1:].startswith(prefix))

def values(path, name):
    """(extents, flat list of numbers) of one dataset."""
    tag, kind, size, extents, data = dump(path)['/' + name]
    code = {('int', 1): 'B', ('int', 4): 'i', ('int', 8): 'q', ('real', 8): 'd'}[kind, size]
    return extents, list(struct.unpack('<%d%s' % (len(data) // size, code), data))

def create(path, items):
    """items: (name, kind 'int'|'byte'|'real', extents, flat values); '@name' is a root attribute."""
    with tempfile.NamedTemporaryFile('w', delete=False) as spec:
        for name, kind, extents, flat in items:
            spec.write('\n'.join(['"%s"' % name, kind, str(len(extents)), *map(str, extents)]) + '\n')
            spec.write(''.join('%r\n' % v for v in flat))
    try:
        tool('create', path, spec.name)
    finally:
        os.unlink(spec.name)
