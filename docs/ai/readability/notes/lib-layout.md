# Library layout (ticket #6, branch cm/dev/readability-6)

- `Libraries/{common,parallel,io,lattice,linalg,accelerate}`; `accelerate/backends/{host,shared,cuda,hip,sycl_onemkl}`;
  reference QR `.f` files in `linalg/qrref/`. One README per folder.
- Build products stay flat: `Libraries/Modules/` keeps the Makefile, `modules_90.a`, `.mod`, `libalfsb.so`, `libfakeintel.so`.
  `Libraries/libqrref/` keeps its Makefile and `libqrref.a`. File names must stay unique (VPATH, see build-subfolders.md).
- `Mat_subroutines_mod.F90` moved to `Prog/model/`.
- CI check: `testsuite/Build.tests/check_library_layers.py` (linalg/common must not use accelerate; vendor files only under
  accelerate/backends), test `library_layers_test.py`.
- Helma job script comment points to `Libraries/accelerate/backends/host/fakeintel.c`.
- #5 merge: #5 may also create `Prog/model/`; expect conflicts only in AGENTS.md/codemap/Prog/Makefile.
