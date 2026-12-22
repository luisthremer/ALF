#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Test-only HDF5 writer for the fixtures of science_v2: the part of h5py that restart_fixtures.hdf_record
uses, on the HDF5 C library through ctypes. Needs a shared libhdf5; `available()` says whether there is one."""
import ctypes as C
import ctypes.util
import glob
import os


def library():
    root = os.environ.get("ALF_HDF5_DIR", "")
    names = glob.glob(root + "/**/libhdf5.so*", recursive=True) if root else []
    names += [ctypes.util.find_library("hdf5"), "/opt/homebrew/lib/libhdf5.dylib", "/usr/local/lib/libhdf5.dylib"]
    for name in names:
        if name and os.path.exists(name):
            lib = C.CDLL(name)
            lib.H5open()
            for function in ("H5Fcreate", "H5Fopen", "H5Screate", "H5Screate_simple", "H5Dcreate2", "H5Acreate2",
                             "H5Gcreate2"):
                getattr(lib, function).restype = C.c_int64
            return lib
    return None


def available():
    return library() is not None


ZERO = C.c_int64(0)


class Writer:
    """Stands in for the h5py module."""

    class File:
        def __init__(self, path, mode):
            assert mode == "x"
            self.lib = library()
            self.id = C.c_int64(self.lib.H5Fcreate(str(path).encode(), C.c_uint(4), ZERO, ZERO))  # exclusive
            assert self.id.value >= 0
            self.attrs = self
            self.groups = set()

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            self.lib.H5Fclose(self.id)

        def _type(self, symbol):
            return C.c_int64(C.c_int64.in_dll(self.lib, symbol + "_g").value)

        def _data(self, data, dtype):
            shape, probe = [], data
            while isinstance(probe, list):
                shape.append(len(probe))
                probe = probe[0] if probe else 0
            values = [data]
            for _ in shape:
                values = [x for row in values for x in row]
            if dtype == "<f8" or any(isinstance(x, float) for x in values):
                stored, native, ctype = "H5T_IEEE_F64LE", "H5T_NATIVE_DOUBLE", C.c_double
            elif dtype == "u1":
                stored, native, ctype = "H5T_STD_U8LE", "H5T_NATIVE_UCHAR", C.c_ubyte
            else:
                stored, native, ctype = "H5T_STD_I64LE", "H5T_NATIVE_LLONG", C.c_int64
            if shape:
                dims = (C.c_uint64 * len(shape))(*shape)
                space = self.lib.H5Screate_simple(C.c_int(len(shape)), dims, None)
            else:
                space = self.lib.H5Screate(C.c_int(0))
            return (self._type(stored), self._type(native), C.c_int64(space),
                    (ctype * max(1, len(values)))(*values))

        def create(self, name, value, dtype):  # root attribute
            stored, native, space, buffer = self._data(value, dtype)
            attribute = C.c_int64(self.lib.H5Acreate2(self.id, name.encode(), stored, space, ZERO, ZERO))
            assert self.lib.H5Awrite(attribute, native, buffer) >= 0, name
            self.lib.H5Aclose(attribute)
            self.lib.H5Sclose(space)

        def create_dataset(self, name, data, dtype):
            group = name.rpartition("/")[0]
            if group and group not in self.groups:
                handle = C.c_int64(self.lib.H5Gcreate2(self.id, group.encode(), ZERO, ZERO, ZERO))
                assert handle.value >= 0
                self.lib.H5Gclose(handle)
                self.groups.add(group)
            stored, native, space, buffer = self._data(data, dtype)
            dataset = C.c_int64(self.lib.H5Dcreate2(self.id, name.encode(), stored, space, ZERO, ZERO, ZERO))
            assert dataset.value >= 0, name
            assert self.lib.H5Dwrite(dataset, native, ZERO, ZERO, ZERO, buffer) >= 0, name
            self.lib.H5Dclose(dataset)
            self.lib.H5Sclose(space)


def _link(path, call):
    lib = library()
    handle = C.c_int64(lib.H5Fopen(str(path).encode(), C.c_uint(1), ZERO))
    assert handle.value >= 0 and call(lib, handle) >= 0
    lib.H5Fclose(handle)


def soft_link(path):
    _link(path, lambda lib, h: lib.H5Lcreate_soft(b"/bins", h, b"alias", ZERO, ZERO))


def hard_link(path):
    _link(path, lambda lib, h: lib.H5Lcreate_hard(h, b"/bins", h, b"alias", ZERO, ZERO))
