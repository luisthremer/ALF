#!/bin/bash
# run_cell.sh BUILD_DIR CELL NSWEEP LAYOUT [TOKEN ...]   -- see run_cell.py for tokens. Must run on a GPU node (inside a job).
# Modules and run environment are set here; TILE=<0..7> selects the tile (flat hierarchy, 8 tiles per node).
module load intel/2025.3.0 intel-mpi/2021.15.0 >/dev/null 2>&1
module unload intel-mkl >/dev/null 2>&1; module load intel-mkl/2025.3.0 >/dev/null 2>&1
module load hdf5/1.14.5-intel25 >/dev/null 2>&1
exec python3 "$(dirname "$(readlink -f "$0")")/run_cell.py" "$@"
