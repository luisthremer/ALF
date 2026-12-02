#!/bin/bash
# P2.16: build the SYCL / oneMKL benchmark for the Max 1550 (needs the Intel oneAPI compiler and MKL modules loaded).
set -e
cd "$(dirname "$0")"
icpx -I. -I${ALF_INC:-../../Libraries/Modules} -fsycl -fiopenmp -fopenmp-targets=spir64_gen -Xopenmp-target-backend "-device pvc" -DTVB_OMP_QUEUE -O3 -std=c++17 -fsycl-targets=spir64_gen -Xs "-device pvc" -DMKL_ILP64 -I${MKLROOT}/include -o tvb_sycl tvb_sycl.cpp \
  -L${MKLROOT}/lib/intel64 -L${MKLROOT}/lib -lmkl_sycl_blas -lmkl_intel_ilp64 -lmkl_sequential -lmkl_core -lsycl -lpthread -lm -ldl
echo built tvb_sycl
