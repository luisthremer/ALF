#!/bin/bash
# build_max.sh -- builds qrbench_sycl on the SuperMUC-NG Phase 2 login node (AOT for pvc).
module load intel/2025.3.0 intel-mpi/2021.15.0 >/dev/null 2>&1
module unload intel-mkl >/dev/null 2>&1
module load intel-mkl/2025.3.0 >/dev/null 2>&1
cd "$(dirname "$0")"
icpx -O2 -fsycl -fsycl-targets=spir64_gen -Xs '-device pvc' -fiopenmp -std=c++17 -DMKL_ILP64 be_sycl.cpp -o ${OUT:-qrbench_sycl} \
  -L${MKLROOT}/lib -lmkl_sycl_blas -lmkl_sycl_lapack -lmkl_intel_ilp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -ldl
echo "build rc=$?"
