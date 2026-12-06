#!/usr/bin/env python3
"""h5cmp.py dirA dirB   compare data.h5 (all */obser, */sign, */back datasets) and confout_*.h5 of two runs.
Prints per-run acceptance / Precision Green and: max over datasets of max|a-b| / max|a| (relative to the dataset's largest entry),
the worst dataset, and whether the final field configurations (confout) are bit-identical."""
import sys, os, re, glob
import h5py, numpy as np
a, b = sys.argv[1], sys.argv[2]
def rd(d):
    out = {}
    with h5py.File(os.path.join(d, "data.h5")) as f:
        def v(n, o):
            if isinstance(o, h5py.Dataset) and n.rsplit("/", 1)[-1] in ("obser", "sign", "back"): out[n] = np.array(o)
        f.visititems(v)
    return out
A, B = rd(a), rd(b)
worst = (0.0, "-"); n = 0
for k in sorted(set(A) & set(B)):
    x, y = A[k], B[k]
    if x.shape != y.shape: print("shape differs", k); continue
    s = max(np.abs(x).max(), 1e-300); r = np.abs(x - y).max() / s; n += 1
    if r > worst[0]: worst = (r, k)
print("datasets compared %d (only in A %d, only in B %d); max rel diff (vs dataset max) %.3e at %s" % (n, len(set(A) - set(B)), len(set(B) - set(A)), worst[0], worst[1]))
def conf(d):
    o = {}
    for p in sorted(glob.glob(os.path.join(d, "confout_*.h5"))):
        with h5py.File(p) as f:
            f.visititems(lambda n, x: o.__setitem__(p[-8:] + n, np.array(x)) if isinstance(x, h5py.Dataset) else None)
    return o
ca, cb = conf(a), conf(b)
same = set(ca) == set(cb) and all(ca[k].shape == cb[k].shape and np.array_equal(ca[k], cb[k]) for k in ca)
print("confout (field configuration + seeds) bit-identical:", same)
for d in (a, b):
    t = open(os.path.join(d, "info")).read()
    g = lambda p: re.search(p, t, re.M).group(1)
    print(d.rstrip("/").split("/")[-1], "acc", g(r"^\s*Acceptance\s*:\s*(\S+)"), "precG_max", re.search(r"Max :\s*\S+\s+(\S+)", t).group(1))
