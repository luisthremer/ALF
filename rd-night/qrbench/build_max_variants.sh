#!/bin/bash
# build_max_variants.sh -- diagnostic builds: v_omp (default flags), v_tbb (consts link line: ILP64 + TBB, no -fiopenmp), v_jit (no AOT)
module load intel/2025.3.0 intel-mpi/2021.15.0 >/dev/null 2>&1
module unload intel-mkl >/dev/null 2>&1
module load intel-mkl/2025.3.0 >/dev/null 2>&1
cd "$(dirname "$0")"
L="-L${MKLROOT}/lib -lmkl_sycl_blas -lmkl_sycl_lapack"
icpx -O2 -fsycl -fsycl-targets=spir64_gen -Xs '-device pvc' -fiopenmp -std=c++17 -DMKL_ILP64 be_sycl.cpp -o v_omp $L -lmkl_intel_ilp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -ldl; echo "v_omp rc=$?"
icpx -O2 -fsycl -fsycl-targets=spir64_gen -Xs '-device pvc' -std=c++17 -DMKL_ILP64 be_sycl.cpp -o v_tbb $L -lmkl_intel_ilp64 -lmkl_tbb_thread -lmkl_core -ltbb; echo "v_tbb rc=$?"
icpx -O2 -fsycl -std=c++17 -DMKL_ILP64 be_sycl.cpp -o v_jit $L -lmkl_intel_ilp64 -lmkl_tbb_thread -lmkl_core -ltbb; echo "v_jit rc=$?"
