#!/bin/bash
# P2.16: build the CUDA benchmark on the A30 test machine (NVHPC SDK). Usage: ./build_a30.sh [SDK root]
set -e
B=${1:-/opt/nvidia/hpc_sdk/Linux_x86_64/26.11}
CU=$(ls -d $B/cuda/1*/ | tail -1); ML=$(ls -d $B/math_libs/1*/ | tail -1)
cd "$(dirname "$0")"
$CU/bin/nvcc -I. -I${ALF_INC:-../../Libraries/Modules} -O3 -std=c++17 -arch=sm_80 -Xcompiler -fopenmp -I$ML/include -o tvb_cuda tvb_cuda.cu -L$ML/lib64 -lcublas -Xlinker -rpath,$ML/lib64 -Xlinker -rpath,$CU/lib64
echo built tvb_cuda
