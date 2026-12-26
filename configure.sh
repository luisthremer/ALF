#!/bin/sh
# shellcheck disable=SC2059
# This script sets necessary environment variables for compiling ALF.
# You need to source it prior to executing make.
USAGE="usage 'source configure.sh MACHINE MODE STAB [HDF5] [Devel] [DEBUG] [GPU=none|host|intel|nvidia|amd|offload]'

Please choose one of the following MACHINEs:
 * GNU
 * Intel
 * IntelLLVM or IntelX
 * PGI
 * SuperMUC-NG
 * SuperMUCNG2 or PVC (SuperMUC-NG Phase 2, Intel Max 1550; also with GPU=intel)
 * JUWELS
 * FRITZ-ifort
 * FRITZ-ifx
 * HELMA
 * HELMAGPU (NHR@FAU Helma H100 nodes, nvfortran; use with GPU=nvidia)
 * AMDFLANG (amdflang of ROCm, LLVM flang; noMPI; use with GPU=amd or GPU=offload)
 * AMDGPU (the amd test machine, MI210: GNU with the gcc 14 offload toolchain and ROCm; use with GPU=offload)
Possible MODEs are:
 * MPI (default)
 * noMPI
 * Tempering
 * PARALLEL_PARAMS (shorthand PP)
Possible STABs are:
 * <no-argument> (default)
 * STAB1 (old)
 * STAB2 (old)
 * STAB3 (newest)
 * LOG (increases accessible scales, e.g. in beta or interaction strength by solving NaN issues)
Further optional arguments: 
  Devel: Compile with additional flags for development and debugging (not with GPU=intel)
  REPLAY: production build that reads the debug namelist for its key replay only (-DALF_REPLAY_BUILD): a device run can take the
         accept/reject decisions of a host run (record/replay) with optimised binaries. No banner, every other debug key is refused.
         DEBUG includes it.
  DEBUG: debug build (-DALF_DEBUG): reads the debug namelist (Debug_file in &VAR_QMC: fault injection, self-tests, traces,
         profiling) and announces itself with a red banner. Not for production; without DEBUG a debug namelist is an error.
  HDF5: Compile with HDF5
  NO-INTERACTIVE: Do not ask for user confirmation during excution of this script
  GPU=none|host|intel|nvidia|amd|offload: GPU target (default none = unchanged CPU build). GPU=host builds the GPU code path with
               -DALF_GPU and the host backend (no offload target; for tests on machines without a GPU).
               GPU=offload: a device without a vendor library: OpenMP offload directives only, flags chosen by the compiler of MACHINE
                        (IntelLLVM, IntelX, SuperMUCNG2: ifx; PGI, HELMAGPU: nvfortran; AMDFLANG: amdflang; GNU, AMDGPU: gfortran with
                        amdgcn offload, KNOWN_ISSUES R2).
               GPU=intel|nvidia|amd: the same code with the large matrix products of oneMKL (ifx, MKLROOT), cuBLAS (nvfortran) or
                        rocBLAS (MACHINE AMDFLANG).
               Environment: ALF_INTEL_AOT=pvc compiles ahead of time for the Max 1550 (start-up 65 s -> 14 s); ALF_GPU_CC, the compute
                        capability (default cc80); ALF_AMD_ARCH (default gfx90a); ROCM_PATH (default /opt/rocm).
  NO-FALLBACK: Do not use a fallback option in case of an unknown/no machine,
               but instead return with value 1
To hand an additional flag to the compiler, export it in the varible ALF_FLAGS_EXT prior to sourcing this script.

ALF usually self-compiles HDF5 and stores the library in subdirectories of ALF/Libraries/HDF5.
This behavior can be changed by setting the environment variable ALF_HDF5_DIR.

For more details check the documentation.\n"

STABCONFIGURATION=""
# STABCONFIGURATION="${STABCONFIGURATION} -DQRREF"

export ALF_DIR="$PWD"

RED='\033[0;31m'
GREEN='\033[0;32m'
NC='\033[0m' # No Color

# Create temporary directory for various checks with temporary files to be run in parallel
tmpdir=$(mktemp -d 2>/dev/null || mktemp -d -t 'tmpdir')
printf "\n${GREEN}Temporary directory %s created${NC}\n" "$tmpdir"

set_hdf5_flags()
{
  CC="$1" FC="$2" CXX="$3"
  
  $FC -o "$tmpdir/get_compiler_version.out" "$ALF_DIR/config/get_compiler_version.F90"
  compiler_vers=$("$tmpdir/get_compiler_version.out" | sed 's/[ ,()]/_/g')
  
  H5_major=1
  H5_minor=14
  H5_patch=6
  H5_suff=""
  if [ -n "${ALF_HDF5_DIR+x}" ]; then
    printf "\nUsing custom HDF5 directory '%s'\n" "${ALF_HDF5_DIR}"
    HDF5_DIR="${ALF_HDF5_DIR}/${compiler_vers}"
  else
    HDF5_DIR="$ALF_DIR/Libraries/HDF5/${compiler_vers}"
    # HDF5 moved from HDF5/ to Libraries/HDF5/ (2026-12, CHANGELOG); an old HDF5/ is not used any more
    if [ -d "$ALF_DIR/HDF5" ]; then
      printf "${RED}Note: HDF5 now lives in Libraries/HDF5/. The old folder HDF5/ is no longer used; delete it with: rm -rf '%s/HDF5'${NC}\n" "$ALF_DIR"
    fi
  fi
  if [ ! -d "$HDF5_DIR" ]; then
    printf "\nHDF5 is not yet installed for compiler '%s'.\n" "$compiler_vers"
    printf "ALF does never use global HDF5 libraries, but installs it locally in subfolders of '%s/Libraries/HDF5'.\n" "$ALF_DIR"
    if [ "$NO_INTERACTIVE" = "" ]; then
      printf "Do you want download and install it now locally in the ALF folder? (Y/n):"
      read -r yn
    else
      yn="Y"
    fi
    case "$yn" in
      y|Y|"")
        printf "${GREEN}Downloading and installing HDF5 in %s.${NC}\n" "$HDF5_DIR"
        CC="$CC" FC="$FC" CXX="$CXX" HDF5_DIR="$HDF5_DIR" "$ALF_DIR/Libraries/HDF5/install_hdf5.sh" ${H5_major} ${H5_minor} ${H5_patch} "${H5_suff}" || return 1
      ;;
      *) 
        printf "Skipping installation of HDF5.\n"
        rm -r "$tmpdir"
        printf "\n${GREEN}Temporary directory %s deleted${NC}\n" "$tmpdir"
        return 1
      ;;
    esac
  fi
  INC_HDF5="-I$HDF5_DIR/include"
  LIB_HDF5="-L$HDF5_DIR/lib $HDF5_DIR/lib/libhdf5hl_fortran.a $HDF5_DIR/lib/libhdf5_hl.a"
  EXTRA_LIBRARIES="$("$HDF5_DIR"/bin/h5fc -showconfig | grep 'Extra libraries:' | cut -f2 -d':')"
  # EXTRA_LIBRARIES="-lz -ldl -lm"
  LIB_HDF5="$LIB_HDF5 $HDF5_DIR/lib/libhdf5_fortran.a $HDF5_DIR/lib/libhdf5.a $EXTRA_LIBRARIES -Wl,-rpath -Wl,$HDF5_DIR/lib"

  if ! "$HDF5_DIR/bin/h5fc" -showconfig | grep "deflate(zlib)" > /dev/null; then
    printf "${RED}Warning: HDF5 installed without compression capabilies. The output files will not be compressed!${NC}\n" 1>&2
  fi
}

check_libs()
{
    FC="$1" LIBS="$2"
    FC0="$(echo "$FC" | cut -f1 -d' ')"
    if command -v "$FC0" > /dev/null; then       # Compiler binary found
        if sh -c "$FC \"$ALF_DIR/config/check_libs.f90\" $LIBS -o $tmpdir/check_libs.out"; then  # Compiling with $LIBS is successful
            "$tmpdir/check_libs.out" || (
              printf "${RED}\n==== Error: Execution of test program using compiler <%s> ====${NC}\n" "$FC" 1>&2
              printf "${RED}==== and linear algebra libraries <%s> not successful. ====${NC}\n\n" "$LIBS" 1>&2
              # script gets terminated, so remove tmpdir
              rm -r "$tmpdir"
              printf "\n${GREEN}Temporary directory %s deleted${NC}\n" "$tmpdir"
              return 1
              )
        else
            printf "${RED}\n==== Error: Linear algebra libraries <%s> not found. ====${NC}\n\n" "$LIBS" 1>&2
              # script gets terminated, so remove tmpdir
              rm -r "$tmpdir"
              printf "\n${GREEN}Temporary directory %s deleted${NC}\n" "$tmpdir"
            return 1
        fi
    else
        printf "${RED}\n==== Error: Compiler <%s> not found. ====${NC}\n\n" "$FC" 1>&2
        # script gets terminated, so remove tmpdir
        rm -r "$tmpdir"
        printf "\n${GREEN}Temporary directory %s deleted${NC}\n" "$tmpdir"
        return 1
    fi
}

check_python()
{
    if ! command -v python3 > /dev/null; then
        printf "${RED}\n==== Error: Python 3 not found. =====${NC}\n\n" 1>&2
        return 1
    fi
}

find_mkl_flag()
{
  if command -v ifort > /dev/null; then
    # default optimization flags for Intel compiler
    ifort_major=2000
    ifort_minor=0
    ifort_major=$(ifort --version | head -n 1 | awk '{print $(NF - 1)}' | cut -d '.' -f 1)
    ifort_minor=$(ifort --version | head -n 1 | awk '{print $(NF - 1)}' | cut -d '.' -f 2)
    if [ "$ifort_major" -gt 2021 ] || { [ "$ifort_major" -eq 2021 ] && [ "$ifort_minor" -gt 3 ]; }; then
      INTELMKL="-qmkl"
    else
      INTELMKL="-mkl"
    fi
  elif command -v ifx > /dev/null; then
    INTELMKL="-qmkl"
  else 
    printf "${RED}\n==== Error: MKL only supported for ifort compiler. ====${NC}\n\n" "$FC" 1>&2
  fi
}

set_intelcc()
{
  if command -v icx > /dev/null; then
    INTELCC="icx"
  elif command -v icc > /dev/null; then
    INTELCC="icc"
  elif command -v gcc > /dev/null; then
    INTELCC="gcc"
  else
    printf "${RED}\n==== Error: C compiler needed for HDF5. None of 'icx', 'icc', 'gcc' found ====${NC}\n\n" 1>&2
  fi
}

set_intelcxx()
{
  if command -v icpx > /dev/null; then
    INTELCXX="icpx"
  elif command -v icpc > /dev/null; then
    INTELCXX="icpc"
  elif command -v g++ > /dev/null; then
    INTELCXX="g++"
  else
    printf "${RED}\n==== Error: C++ compiler needed for HDF5. None of 'icpx', 'icpc', 'g++' found ====${NC}\n\n" 1>&2
  fi
}

# default optimization flags for Intel compiler
INTELOPTFLAGS="-cpp -O3 -fp-model fast=2 -xHost -unroll -finline-functions -ipo -ip -heap-arrays 1024 -no-wrap-margin"
# INTELOPTFLAGS="-cpp -O3 "
#INTELOPTFLAGS="$INTELOPTFLAGS -traceback"
# uncomment the next line if you want to use additional openmp parallelization
INTELOPTFLAGS="${INTELOPTFLAGS} -parallel -qopenmp"
INTELDEVFLAGS="-warn all -check all -g -traceback"
INTELUSEFULFLAGS="-std08"

INTELLLVMOPTFLAGS="-cpp -O3"
INTELLLVMOPTFLAGS="-cpp -O3 -fp-model=fast=2 -no-prec-div -static -xHost -unroll -finline-functions -no-wrap-margin"
# uncomment the next line if you want to use additional openmp parallelization
# INTELLLVMOPTFLAGS="${INTELLLVMOPTFLAGS} -qopenmp"
INTELLLVMDEVFLAGS="-warn all -check all,nouninit -g -traceback"
# #5268: ifx -std08 warns for every source line longer than 132 characters (many in Prog/)
INTELLLVMUSEFULFLAGS="-std08 -diag-disable=5268"


# default optimization flags for GNU compiler
GNUOPTFLAGS="-cpp -O3 -ffree-line-length-none -ffast-math"
#GNUOPTFLAGS="-cpp -O0 -ffree-line-length-none"
# uncomment the next line if you want to use additional openmp parallelization
GNUOPTFLAGS="${GNUOPTFLAGS} -fopenmp"
# GNUDEVFLAGS="-Wconversion -Werror -fcheck=all -ffpe-trap=invalid,zero,overflow,underflow,denormal"
GNUDEVFLAGS="-Wconversion -fcheck=all -g -fbacktrace -fmax-errors=10"
GNUDEVFLAGS="${GNUDEVFLAGS} -pedantic"
# GNUDEVFLAGS="${GNUDEVFLAGS} -Wall -Wno-error=unused-function -Wno-error=unused-variable -Wno-error=unused-dummy-argument -Wno-error=maybe-uninitialized"
GNUDEVFLAGS="${GNUDEVFLAGS} -Werror -Wno-error=cpp"
# "omp master" is deprecated since OpenMP 5.1; its successor "masked" is not known to every compiler of the device kernels
GNUDEVFLAGS="${GNUDEVFLAGS} -Wno-deprecated-openmp"
GNUUSEFULFLAGS="-std=f2008"

# default optimization flags for PGI compiler
PGIOPTFLAGS="-Mpreprocess -O3 -Mfprelaxed -fast"
# uncomment the next line if you want to use additional openmp parallelization
PGIOPTFLAGS="${PGIOPTFLAGS} -mp"
PGIDEVFLAGS="-Minform=inform -C -g -traceback"
PGIUSEFULFLAGS=""

MACHINE=""
Machinev=0
MODE=""
modev=0
STAB=""
stabv=0
HDF5_ENABLED=""
NO_INTERACTIVE=""
NO_FALLBACK=""
GPU_TARGET="none"
DEBUG_BUILD=""
REPLAY_BUILD=""
DEVEL_BUILD=""

while [ "$#" -gt "0" ]; do
  ARG="$(echo "$1" | tr '[:lower:]' '[:upper:]')"
  shift 1
  case "$ARG" in
    STAB1|STAB2|STAB3|LOG)
      if [ "$stabv" = "1" ]; then
         printf "Additional STAB configuration found. Overwriting %s with %s .\n" "$STAB" "$ARG" 1>&2
      fi
      STAB="$ARG"
      stabv="1"
    ;;
    NOMPI|MPI|TEMPERING|SERIAL|PARALLEL_PARAMS|PP)
      if [ "$modev" = "1" ]; then
         printf "Additional MODE configuration found. Overwriting %s with %s .\n" "$MODE" "$ARG" 1>&2
      fi
      MODE="$ARG"
      modev="1"
    ;;
    HDF5)
      HDF5_ENABLED="1"
    ;;
    DEVEL|DEVELOPMENT)
      DEVEL_BUILD="1"
      GNUOPTFLAGS="$GNUOPTFLAGS $GNUDEVFLAGS"
      INTELOPTFLAGS="$INTELOPTFLAGS $INTELDEVFLAGS"
      INTELLLVMOPTFLAGS="$INTELLLVMOPTFLAGS $INTELLLVMDEVFLAGS"
      PGIOPTFLAGS="$PGIOPTFLAGS $PGIDEVFLAGS"
    ;;
    DEBUG)
      DEBUG_BUILD="1"
    ;;
    REPLAY)
      REPLAY_BUILD="1"
    ;;
    NO-INTERACTIVE)
      NO_INTERACTIVE="1"
    ;;
    NO-FALLBACK)
      NO_FALLBACK="1"
    ;;
    GPU=NONE|GPU=HOST|GPU=INTEL|GPU=NVIDIA|GPU=AMD|GPU=OFFLOAD)
      GPU_TARGET="$(echo "${ARG#GPU=}" | tr '[:upper:]' '[:lower:]')"
    ;;
    GPU=*)
      printf "${RED}Error: unknown GPU target '%s'. Allowed: GPU=none, GPU=host, GPU=intel, GPU=nvidia, GPU=amd, GPU=offload.${NC}\n" "${ARG#GPU=}" 1>&2
      rm -r "$tmpdir"
      return 1
    ;;
    *)
      if [ "$Machinev" = "1" ]; then
         printf "Additional MACHINE / unrecognized configuration found. Overwriting %s with %s .\n" "$MACHINE" "$ARG" 1>&2
      fi
      MACHINE="$ARG"
      Machinev="1"
    ;;
  esac
done

# KNOWN_ISSUES MG16: the ifx run-time checks of Devel give wrong results in code offloaded to the Max 1550, without a message
if [ "$GPU_TARGET" = "intel" ] && [ "$DEVEL_BUILD" = "1" ]; then
  printf "${RED}Error: GPU=intel does not allow Devel: the ifx run-time checks give wrong results on the device (job 580863, KNOWN_ISSUES MG16).${NC}\n" 1>&2
  rm -r "$tmpdir"
  return 1
fi

# GPU=offload with ifx: the same checks, the same wrong results
if [ "$GPU_TARGET" = "offload" ] && [ "$DEVEL_BUILD" = "1" ]; then
  case "$MACHINE" in
    SUPERMUCNG2|PVC|INTELLLVM|INTELX)
      printf "${RED}Error: GPU=offload with ifx does not allow Devel: its run-time checks give wrong results on the device (KNOWN_ISSUES MG16).${NC}\n" 1>&2
      rm -r "$tmpdir"
      return 1
    ;;
  esac
fi

printf "\n"

case $MODE in
  NOMPI|SERIAL)
    printf "serial job.\n"
    PROGRAMMCONFIGURATION=""
    INTELCOMPILER="ifort"
    INTELLLVMCOMPILER="ifx"
    GNUCOMPILER="gfortran"
    MPICOMP=0
  ;;

  TEMPERING)
    printf "Activating parallel tempering.\n"
    printf "This requires also MPI parallization which is set as well.\n"
    PROGRAMMCONFIGURATION="-DMPI -DTEMPERING"
    INTELCOMPILER="mpiifort"
    INTELLLVMCOMPILER="mpiifort -fc=ifx"
    GNUCOMPILER="mpifort"
    MPICOMP=1
  ;;

  MPI)
    printf "Activating MPI parallization.\n"
    PROGRAMMCONFIGURATION="-DMPI"
    INTELCOMPILER="mpiifort"
    INTELLLVMCOMPILER="mpiifort -fc=ifx"
    GNUCOMPILER="mpifort"
    MPICOMP=1
  ;;
 
  PARALLEL_PARAMS|PP)
    printf "Activating parallel runs with different parameters.\n"
    printf "This requires also MPI parallization which is set as well.\n"
    PROGRAMMCONFIGURATION="-DMPI -DTEMPERING -DPARALLEL_PARAMS"
    INTELCOMPILER="mpiifort"
    INTELLLVMCOMPILER="mpiifort -fc=ifx"
    GNUCOMPILER="mpifort"
    MPICOMP=1
  ;;

  *)
    printf "Activating ${RED}MPI parallization (default)${NC}.\n"
    printf "To turn MPI off, pass noMPI as the second argument.\n"
    printf "To turn on parallel tempering, pass Tempering as the second argument.\n"
    PROGRAMMCONFIGURATION="-DMPI"
    INTELCOMPILER="mpiifort"
    INTELLLVMCOMPILER="mpiifort -fc=ifx"
    GNUCOMPILER="mpifort"
    MPICOMP=1
  ;;
esac

printf "\n"

case $STAB in
  STAB1)
    STABCONFIGURATION="${STABCONFIGURATION} -DSTAB1"
    printf "Using older stabilization with UDV decompositions\n"
  ;;

  STAB2)
    STABCONFIGURATION="${STABCONFIGURATION} -DSTAB2"
    printf "Using older stabilization with UDV decompositions and additional normalizations\n"
  ;;

  STAB3)
    STABCONFIGURATION="${STABCONFIGURATION} -DSTAB3"
    printf "Using newest stabilization which seperates large and small scales\n"
  ;;

  LOG)
    STABCONFIGURATION="${STABCONFIGURATION} -DSTABLOG"
    printf "Using log storage for internal scales\n"
  ;;

  *)
    printf "Using ${RED}default stabilization${NC}\n"
    printf "Possible alternative options are STAB1, STAB2, STAB3 and LOG\n"
  ;;
esac

case $MACHINE in
  #AMD MI210 test machine (GPU=amd): GNU settings plus the gcc 14 amdgcn offload toolchain and ROCm. Defaults are the layout of
  #the amd machine (ALF_AMD_HOME=~/amd: env.sh, patched libgomp GCN plugin in gccsrc/build/.libs, ROCm dev headers in rocmdev/);
  #override with ALF_AMD_HOME, ALF_GOMP, ROCM_PATH, ROCM_INC. Missing pieces are listed and the script stops.
  AMDGPU)
    ALF_AMD_HOME="${ALF_AMD_HOME:-$HOME/amd}"
    if [ -z "${ALF_GOMP:-}" ] && [ -f "$ALF_AMD_HOME/gccsrc/build/.libs/libgomp-plugin-gcn.so.1" ]; then
      export ALF_GOMP="$ALF_AMD_HOME/gccsrc/build/.libs"
    fi
    if [ -f "$ALF_AMD_HOME/env.sh" ]; then
      . "$ALF_AMD_HOME/env.sh"
    fi
    export ROCM_PATH="${ROCM_PATH:-/opt/rocm/core-7.14}"
    if [ -z "${ROCM_INC:-}" ]; then
      ROCM_INC="$ALF_AMD_HOME/rocmdev/opt/rocm/core-7.14/include"
      [ -d "$ROCM_INC" ] || ROCM_INC="$ROCM_PATH/include"
    fi
    export ROCM_INC
    export LD_LIBRARY_PATH="$ROCM_PATH/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
    export GCN_NUM_THREADS="${GCN_NUM_THREADS:-4}"
    _alf_missing=""
    gfortran -v 2>&1 | grep -q "OFFLOAD_TARGET_NAMES=.*amdgcn" || _alf_missing="${_alf_missing} gfortran-with-amdgcn-offload(gcc>=14)"
    if [ -n "$_alf_missing" ]; then
      printf "${RED}AMDGPU: missing:%s${NC}\n" "$_alf_missing" 1>&2
      unset _alf_missing _alf_h
      rm -r "$tmpdir"
      return 1
    fi
    unset _alf_missing _alf_h
    if [ -z "${ALF_GOMP:-}" ]; then
      printf "AMDGPU: patched libgomp GCN plugin not found (ALF_GOMP unset): HIP deferred synchronisation off, runs slower\n"
    else
      printf "AMDGPU: libgomp GCN plugin from %s; ROCm %s; GCN_NUM_THREADS=%s\n" "$ALF_GOMP" "$ROCM_PATH" "$GCN_NUM_THREADS"
    fi
    F90OPTFLAGS="$GNUOPTFLAGS"
    F90USEFULFLAGS="$GNUUSEFULFLAGS"
    ALF_FC="$GNUCOMPILER"
    LIB_BLAS_LAPACK="-llapack -lblas -fopenmp"
    if [ "${HDF5_ENABLED}" = "1" ]; then
      set_hdf5_flags gcc gfortran g++ || return 1
    fi
  ;;

  #amdflang (LLVM flang of ROCm). Serial only: the mpi module of an MPI library is built with another compiler
  AMDFLANG)
    if [ "$MPICOMP" = "1" ]; then
      printf "${RED}Error: MACHINE AMDFLANG supports noMPI only (issue #494).${NC}\n" 1>&2
      rm -r "$tmpdir"
      return 1
    fi
    F90OPTFLAGS="-cpp -O3 -fopenmp"
    F90USEFULFLAGS=""
    ALF_FC="amdflang"
    LIB_BLAS_LAPACK="-llapack -lblas -fopenmp"
    if [ "${HDF5_ENABLED}" = "1" ]; then
      set_hdf5_flags amdclang amdflang amdclang++ || return 1
    fi
  ;;

  #GNU (as Hybrid code)
  GNU)
    F90OPTFLAGS="$GNUOPTFLAGS"
    F90USEFULFLAGS="$GNUUSEFULFLAGS"
    ALF_FC="$GNUCOMPILER"
    LIB_BLAS_LAPACK="-llapack -lblas -fopenmp"
    # macOS: make the BLAS/LAPACK choice explicit (other platforms are untouched).
    # ALF_MAC_BLAS = accelerate (default, Apple vecLib, uses AMX) | openblas | reference
    if [ "$(uname -s)" = "Darwin" ]; then
      # MAC2: with -ffpe-trap every run stops with SIGILL inside Accelerate and inside OpenBLAS (their kernels raise FP exceptions);
      # the reference BLAS runs. Default to it then; an explicit ALF_MAC_BLAS is kept (testsuite/Build.tests/macos_env_test.py).
      mac_blas_default=accelerate
      case "${ALF_FLAGS_EXT:-}" in
        *-ffpe-trap*) mac_blas_default=reference ;;
      esac
      if [ -z "${ALF_MAC_BLAS:-}" ] && [ "$mac_blas_default" = reference ]; then
        printf "macOS: -ffpe-trap in ALF_FLAGS_EXT: reference BLAS/LAPACK (Accelerate and OpenBLAS trap inside, KNOWN_ISSUES MAC2)\n"
      fi
      case "${ALF_MAC_BLAS:-$mac_blas_default}" in
        accelerate)
          # one token: the CMake test suite splits ALF_LIB at blanks and would turn a bare "Accelerate" into -lAccelerate
          LIB_BLAS_LAPACK="-Wl,-framework,Accelerate -fopenmp"
        ;;
        openblas)
          BREW_PREFIX="$(brew --prefix openblas 2>/dev/null || echo /opt/homebrew/opt/openblas)"
          LIB_BLAS_LAPACK="-L${BREW_PREFIX}/lib -Wl,-rpath,${BREW_PREFIX}/lib -lopenblas -fopenmp"
        ;;
        reference)
          BREW_PREFIX="$(brew --prefix lapack 2>/dev/null || echo /opt/homebrew/opt/lapack)"
          LIB_BLAS_LAPACK="-L${BREW_PREFIX}/lib -Wl,-rpath,${BREW_PREFIX}/lib -llapack -lblas -fopenmp"
        ;;
        *)
          printf "${RED}Unknown ALF_MAC_BLAS='%s' (use accelerate, openblas or reference)${NC}\n" "${ALF_MAC_BLAS}" 1>&2
          return 1
        ;;
      esac
      printf "macOS: BLAS/LAPACK = %s\n" "${ALF_MAC_BLAS:-$mac_blas_default}"
    fi
    if [ "${HDF5_ENABLED}" = "1" ]; then
      set_hdf5_flags gcc gfortran g++ || return 1
    fi
  ;;

  #Intel (as Hybrid code)
  INTEL)
    F90OPTFLAGS="$INTELOPTFLAGS"
    F90USEFULFLAGS="$INTELUSEFULFLAGS"
    ALF_FC="$INTELCOMPILER"
    find_mkl_flag || return 1
    LIB_BLAS_LAPACK="${INTELMKL}"
    if [ "${HDF5_ENABLED}" = "1" ]; then
      set_intelcc
      set_intelcxx
      set_hdf5_flags "$INTELCC" ifort "$INTELCXX" || return 1
    fi
  ;;

  #Intel (as Hybrid code)
  INTELLLVM|INTELX)
    F90OPTFLAGS="$INTELLLVMOPTFLAGS"
    F90USEFULFLAGS="$INTELLLVMUSEFULFLAGS"
    ALF_FC="$INTELLLVMCOMPILER"
    INTELMKL="-qmkl"
    LIB_BLAS_LAPACK="${INTELMKL}"
    if [ "${HDF5_ENABLED}" = "1" ]; then
      set_intelcc
      set_intelcxx
      set_hdf5_flags "$INTELCC" ifx "$INTELCXX" || return 1
    fi
  ;;

  #PGI
  PGI)
    F90OPTFLAGS="$PGIOPTFLAGS"
    F90USEFULFLAGS="$PGIUSEFULFLAGS"
    if [ "$MPICOMP" -eq "0" ]; then
      ALF_FC="pgfortran"
    else
      ALF_FC="mpifort"
      printf "\n${RED}   !! Compiler set to 'mpifort' !!\n" 1>&2
      printf "If this is not your PGI MPI compiler you have to set it manually through e.g.\n" 1>&2
      printf "    'export ALF_FC=<mpicompiler>'${NC}\n" 1>&2
    fi
    LIB_BLAS_LAPACK="-llapack -lblas"
    if [ "${HDF5_ENABLED}" = "1" ]; then
      set_hdf5_flags pgcc pgfortran pgc++ || return 1
    fi

  ;;

  #LRZ enviroment
  SUPERMUC-NG|NG)
    module load hdf5/1.10.7-intel21
    printf "\n${RED}   !!   unsetting  FORT_BLOCKSIZE  !!${NC}\n" 1>&2
    unset FORT_BLOCKSIZE

    F90OPTFLAGS="$INTELOPTFLAGS"
    F90USEFULFLAGS="$INTELUSEFULFLAGS"
    ALF_FC="mpiifort"
    LIB_BLAS_LAPACK="$MKL_LIB"
    LIB_HDF5="$HDF5_F90_SHLIB $HDF5_SHLIB"
    INC_HDF5="$HDF5_INC"
  ;;

  #LRZ SuperMUC-NG Phase 2 (Intel Max 1550 nodes; build on the login node). Module set of gpu-port's Phase 2 production
  #(stp/production-mpi-intel-*): ifx >= 2025.3 (omp_lib interop), MKL of the same release, LRZ HDF5 (no download).
  SUPERMUCNG2|PVC)
    module load intel/2025.3.0 intel-mpi/2021.15.0
    module unload intel-mkl            # the login default MKL is another release
    module load intel-mkl/2025.3.0
    # no -static: the LRZ libraries (and the offload runtime of GPU=intel) are shared
    F90OPTFLAGS="$(echo " ${INTELLLVMOPTFLAGS} " | sed -e 's/ -static / /g' -e 's/^ //' -e 's/ $//')"
    F90USEFULFLAGS="$INTELLLVMUSEFULFLAGS"
    ALF_FC="$INTELLLVMCOMPILER"
    LIB_BLAS_LAPACK="-qmkl"
    if [ "${HDF5_ENABLED}" = "1" ]; then
      module load hdf5/1.14.5-intel25
      INC_HDF5="$HDF5_INC"
      # LRZ HDF5 keeps the Fortran C stubs in separate libraries (after the Fortran ones)
      LIB_HDF5="-L$HDF5_LIBDIR -lhdf5_hl_fortran -lhdf5_hl_f90cstub -lhdf5_fortran -lhdf5_f90cstub -lhdf5_hl -lhdf5 -lz -ldl -lm"
    fi
  ;;

  #JUWELS enviroment
  JUWELS)
    module load Intel
    module load IntelMPI
    module load imkl
    module load HDF5/1.10.6

    F90OPTFLAGS="$INTELOPTFLAGS"
    F90USEFULFLAGS="$INTELUSEFULFLAGS"
    ALF_FC="mpiifort"
    find_mkl_flag || return 1
    LIB_BLAS_LAPACK="${INTELMKL}"
    LIB_HDF5="–lh5df_fortran"
    INC_HDF5=""
  ;;

  #NHR@FAU Fritz cluster with ifort
  FRITZ-IFORT)
    module load intel/2023.2.1
    module load intelmpi/2021.16.0
    module load mkl/2024.2.2

    F90OPTFLAGS="$INTELOPTFLAGS"
    F90USEFULFLAGS="$INTELUSEFULFLAGS"
    ALF_FC="$INTELCOMPILER"
    find_mkl_flag || return 1
    LIB_BLAS_LAPACK="${INTELMKL}"
    if [ "${HDF5_ENABLED}" = "1" ]; then
      set_intelcc
      set_intelcxx
      set_hdf5_flags "$INTELCC" ifort "$INTELCXX" || return 1
    fi
  ;;

  #NHR@FAU Fritz cluster with ifx
  FRITZ-IFX)
    module load intel/2025.2.0
    module load intelmpi/2021.16.0
    module load mkl/2024.2.2

    F90OPTFLAGS="$INTELLLVMOPTFLAGS"
    F90USEFULFLAGS="$INTELLLVMUSEFULFLAGS"
    ALF_FC="$INTELLLVMCOMPILER"
    find_mkl_flag || return 1
    LIB_BLAS_LAPACK="${INTELMKL}"
    if [ "${HDF5_ENABLED}" = "1" ]; then
      set_intelcc
      set_intelcxx
      set_hdf5_flags "$INTELCC" ifx "$INTELCXX" || return 1
    fi
  ;;


  #NHR@FAU Helma CPU cluster
  HELMA)
    module --force switch gpu-env/2025 cpu-env/2026
    module load intel/2025.3.1
    module load intelmpi/2021.17.0
    module load mkl/2024.2.2

    F90OPTFLAGS="$INTELLLVMOPTFLAGS"
    F90USEFULFLAGS="$INTELLLVMUSEFULFLAGS"
    ALF_FC="$INTELLLVMCOMPILER"
    find_mkl_flag || return 1
    LIB_BLAS_LAPACK="${INTELMKL}"
    if [ "${HDF5_ENABLED}" = "1" ]; then
      set_intelcc
      set_intelcxx
      set_hdf5_flags "$INTELCC" ifx "$INTELCXX" || return 1
    fi
  ;;

  #NHR@FAU Helma GPU nodes (H100, nvfortran + OpenMPI-CUDA); build on a login node
  HELMAGPU)
    module load gpu-env/2025
    # nvhpc version: ALF_HELMA_NVHPC=25.7 (default) or 24.11 (gpu-port: 24.11 builds, but its L = 8 GPU run aborted)
    case "${ALF_HELMA_NVHPC:-25.7}" in
      24.11) module load nvhpc/24.11; module load openmpi/5.0.5-nvhpc24.11-cuda ;;
      *)     module load nvhpc/25.7; module load openmpi/5.0.8-nvhpc25.7-cuda; ALF_GPU_CC="${ALF_GPU_CC:-cc90,cuda12.9}" ;;
    esac
    # CUDA >= 12.2 libraries: cusolverDnSetDeterministicMode (the default CUDA 11.8 libraries lack it)
    export ALF_GPU_CC="${ALF_GPU_CC:-cc90,cuda12.6}"
    F90OPTFLAGS="$PGIOPTFLAGS"
    F90USEFULFLAGS="$PGIUSEFULFLAGS"
    ALF_FC="${ALF_FC:-mpifort}"
    LIB_BLAS_LAPACK="-llapack -lblas"
    if [ "${HDF5_ENABLED}" = "1" ]; then
      set_hdf5_flags nvc nvfortran nvc++ || return 1
    fi
  ;;
  #Default (unknown machine)
  *)
    if [ "$NO_FALLBACK" = "1" ]; then
      printf "${RED}  !!     UNKNOW MACHINE     !!${NC}\n" 1>&2
      printf "${RED}  !!  exiting configure.sh  !!${NC}\n" 1>&2
      return 1
    fi
    printf "\n" 1>&2
    printf "${RED}   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!${NC}\n" 1>&2
    printf "${RED}   !!               UNKNOW MACHINE               !!${NC}\n" 1>&2
    printf "${RED}   !!         IGNORING PARALLEL SETTINGS         !!${NC}\n" 1>&2
    printf "${RED}   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!${NC}\n" 1>&2
    printf "\n" 1>&2
    printf "Activating fallback option with gfortran for SERIAL JOB - Deactivating MPI.\n" 1>&2
    printf "\n" 1>&2
    printf "$USAGE"
    PROGRAMMCONFIGURATION=""
    F90OPTFLAGS="-cpp -O3 -ffree-line-length-none -ffast-math"
    F90USEFULFLAGS=""

    ALF_FC="gfortran"
    LIB_BLAS_LAPACK="-llapack -lblas"
    if [ "${HDF5_ENABLED}" = "1" ]; then
      set_hdf5_flags gcc gfortran g++ || return 1
    fi
  ;;
esac

if [ "$GPU_TARGET" = "intel" ] && [ "$MACHINE" != "INTELLLVM" ] && [ "$MACHINE" != "INTELX" ] \
   && [ "$MACHINE" != "SUPERMUCNG2" ] && [ "$MACHINE" != "PVC" ]; then
  printf "${RED}Error: GPU=intel requires MACHINE IntelLLVM, IntelX or SuperMUCNG2 (ifx); got '%s'.${NC}\n" "$MACHINE" 1>&2
  rm -r "$tmpdir"
  return 1
fi
# GPU target: allowed MACHINE (no fallback)
if [ "$GPU_TARGET" = "nvidia" ] && [ "$MACHINE" != "PGI" ] && [ "$MACHINE" != "HELMAGPU" ]; then
  printf "${RED}Error: GPU=nvidia requires MACHINE PGI or HELMAGPU (nvfortran); got '%s'.${NC}\n" "$MACHINE" 1>&2
  rm -r "$tmpdir"
  return 1
fi

if [ "$GPU_TARGET" = "amd" ] && [ "$MACHINE" != "AMDFLANG" ]; then
  printf "${RED}Error: GPU=amd requires MACHINE AMDFLANG (amdflang of ROCm); got '%s'.${NC}\n" "$MACHINE" 1>&2
  rm -r "$tmpdir"
  return 1
fi

if [ "$GPU_TARGET" = "offload" ]; then
  case "$MACHINE" in
    INTELLLVM|INTELX|SUPERMUCNG2|PVC|PGI|HELMAGPU|AMDFLANG|GNU|AMDGPU) ;;
    *)
      printf "${RED}Error: GPU=offload requires MACHINE IntelLLVM, IntelX, SuperMUCNG2, PGI, HELMAGPU, AMDFLANG, GNU or AMDGPU; got '%s' (issue #453).${NC}\n" "$MACHINE" 1>&2
      rm -r "$tmpdir"
      return 1
    ;;
  esac
fi

check_libs "$ALF_FC" "${LIB_BLAS_LAPACK}" || return 1

check_python || return 1

PROGRAMMCONFIGURATION="$STABCONFIGURATION $PROGRAMMCONFIGURATION"

Libs="$ALF_DIR/Libraries"
ALF_INC="-I${Libs}/Modules -I${Libs}/accelerate"   # accelerate: omp_capabilities.inc (ticket #35)
ALF_LIB="${Libs}/Modules/modules_90.a ${LIB_BLAS_LAPACK} ${Libs}/libqrref/libqrref.a"
if [ "${HDF5_ENABLED}" = "1" ]; then
  echo; echo "HDF5 enabled"
  ALF_INC="${ALF_INC} ${INC_HDF5}"
  ALF_LIB="${ALF_LIB} ${LIB_HDF5}"
else
  echo; echo "HDF5 disabled"
fi
export ALF_LIB
# link line of the analysis programs: the libraries without any GPU SDK (ticket #19; GPU targets add only the compiler's
# offload runtime below, because the modules are compiled with the offload flags)
ALF_LIB_ANA="${ALF_LIB}"

export ALF_DIR
export ALF_FC="$ALF_FC"

# macOS + MPI: Homebrew MPICH (4.x, 5.0.1) with its default libfabric provider hangs in MPI_Finalize (KNOWN_ISSUES TU98-1);
# the tcp provider ends normally. A value set by the user is kept (testsuite/Build.tests/macos_env_test.py).
if [ "$(uname -s)" = "Darwin" ] && [ "$MPICOMP" = "1" ] && [ -z "${FI_PROVIDER+x}" ]; then
  export FI_PROVIDER=tcp
  printf "macOS + MPI: FI_PROVIDER=tcp (MPICH MPI_Finalize hang, KNOWN_ISSUES TU98-1)\n"
fi

if [ -n "${ALF_FLAGS_EXT+x}" ]; then
  printf "\nAppending additional compiler flag '%s'\n" "${ALF_FLAGS_EXT}"
fi

ALF_FLAGS_QRREF="${F90OPTFLAGS} ${ALF_FLAGS_EXT}"
ALF_FLAGS_QRREF="$(echo "$ALF_FLAGS_QRREF" | sed 's| -pedantic||')"
# Modules need to know the programm configuration since entanglement needs MPI
ALF_FLAGS_MODULES="${F90OPTFLAGS} ${PROGRAMMCONFIGURATION} ${ALF_FLAGS_EXT}"
ALF_FLAGS_ANA="${F90USEFULFLAGS} ${F90OPTFLAGS} ${ALF_INC} ${ALF_FLAGS_EXT}"
ALF_FLAGS_PROG="${F90USEFULFLAGS} ${F90OPTFLAGS} ${PROGRAMMCONFIGURATION} ${ALF_INC} ${ALF_FLAGS_EXT}"
# Control with flags -DHDF5 -DHDF5_ZLIB -DOBS_LEGACY, which observable format to use
if [ "${HDF5_ENABLED}" = "1" ]; then
  ALF_FLAGS_MODULES="${ALF_FLAGS_MODULES} ${INC_HDF5} -DHDF5 -DHDF5_ZLIB"
  ALF_FLAGS_ANA="${ALF_FLAGS_ANA} ${INC_HDF5} -DHDF5 -DHDF5_ZLIB"
  ALF_FLAGS_PROG="${ALF_FLAGS_PROG} -DHDF5 -DHDF5_ZLIB"
fi
# Debug build: the debug namelist is read (Libraries/accelerate/config/debug_config_mod.F90); every library and Prog file sees the macro
if [ "${DEBUG_BUILD}" = "1" ]; then
  ALF_FLAGS_MODULES="${ALF_FLAGS_MODULES} -DALF_DEBUG -DALF_REPLAY_BUILD"
  ALF_FLAGS_PROG="${ALF_FLAGS_PROG} -DALF_DEBUG -DALF_REPLAY_BUILD"
  printf "\nDebug build: ${RED}DEBUG BUILD${NC} (-DALF_DEBUG), reads the debug namelist; not for production\n"
fi
# Replay build (without DEBUG): the debug namelist is read for the key replay only
if [ "${REPLAY_BUILD}" = "1" ] && [ "${DEBUG_BUILD}" != "1" ]; then
  ALF_FLAGS_MODULES="${ALF_FLAGS_MODULES} -DALF_REPLAY_BUILD"
  ALF_FLAGS_PROG="${ALF_FLAGS_PROG} -DALF_REPLAY_BUILD"
  printf "\nReplay build: ${RED}REPLAY BUILD${NC} (-DALF_REPLAY_BUILD), reads the key replay of the debug namelist\n"
fi
# GPU target (GPU=none: nothing is changed; GPU=host: GPU code path on the host, no offload flags)
case "$GPU_TARGET" in
  host)
    ALF_FLAGS_MODULES="${ALF_FLAGS_MODULES} -DALF_GPU"
    # ALF_OMP_SERIAL_TARGET: target regions with one thread (omp_capabilities.inc; macOS libgomp hang, KNOWN_ISSUES QCF1)
    ALF_FLAGS_PROG="${ALF_FLAGS_PROG} -DALF_GPU -DALF_OMP_SERIAL_TARGET"
    export ALF_GPU="host"
    printf "\nGPU target: ${GREEN}host${NC} (-DALF_GPU, host backend, no offload)\n"
  ;;
  offload|intel|nvidia|amd)
    # OpenMP offload. offload: no vendor library (backend openmp_offload); intel, nvidia, amd: the same code with the matrix
    # products of oneMKL, cuBLAS or rocBLAS. _alf_drop: host flags that go, _alf_omp: offload flags of
    # compile and link, _alf_def: compiler capabilities (omp_capabilities.inc); the C++ runtime serves the host vertex-block chain
    _alf_def="-DALF_GPU"
    _alf_prog=""
    case "$MACHINE" in
      SUPERMUCNG2|PVC|INTELLLVM|INTELX)
        _alf_drop='s/ -static / /g'
        if [ "${ALF_INTEL_AOT:-}" = "pvc" ]; then
          _alf_omp="-fiopenmp -fopenmp-targets=spir64_gen -Xopenmp-target-backend -device -Xopenmp-target-backend pvc -Xopenmp-target-backend -options"
        else
          _alf_omp="-fiopenmp -fopenmp-targets=spir64"
        fi
        _alf_omp="${_alf_omp} -Xopenmp-target-backend -ze-opt-large-register-file"      # the decision chain: 1.4 ms -> 0.94 ms a panel
        # ALF_OMP_LAUNCHERS: one thread starts the kernels. With two, 2 of 66 runs gave one walker other numbers without any message, three
        # or four gave wrong Green functions or hung (oneAPI 2025.3, Max 1550; cause not known, KNOWN_ISSUES SPI1)
        # ALF_OMP_TEAM_LINES: 1.1 to 2.6 times faster hopping on a Max 1550 (2026-12-26)
        _alf_def="$_alf_def -DALF_OMP_PRESENT_MAP -DALF_OMP_TEAM_LINES=256 -DALF_OMP_LAUNCHERS=1"
        # -qmkl next to the offload flags links the SYCL libraries of oneMKL: without GPU=intel, and in the analysis, name the CPU library
        _alf_mkl="s| -qmkl[=a-z]* | -L${MKLROOT}/lib -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core |g"
        [ "$GPU_TARGET" = "intel" ] || ALF_LIB="$(echo " ${ALF_LIB} " | sed -e "$_alf_mkl")"
        ALF_LIB_ANA="$(echo " ${ALF_LIB_ANA} " | sed -e "$_alf_mkl")"
        unset _alf_mkl
      ;;
      PGI|HELMAGPU)
        _alf_drop='s/ -mp / /g'
        _alf_omp="-mp=gpu -gpu=${ALF_GPU_CC:-cc80}"
        # ALF_OMP_LINE_PARTS: 1.2 to 1.8 times faster hopping on an A30 (2026-12-26)
        _alf_def="$_alf_def -DALF_OMP_NO_FLUSH -DALF_OMP_LINE_PARTS"
        _alf_prog="-Mnofma"                          # KNOWN_ISSUES G12, as GPU=nvidia
      ;;
      AMDFLANG)
        _alf_drop='s/ -static / /g'
        _alf_omp="--offload-arch=${ALF_AMD_ARCH:-gfx90a} -DALF_OMP_FLAT_TEAMS"
        # the device linker of amdflang needs more than 20 minutes for one analysis of the panel kernels without this limit
        ALF_LIB="${ALF_LIB} -Xoffload-linker -mllvm=-openmp-opt-max-iterations=32"
        # A thread whose stack the linker cannot bound gets too little of it by default (memory faults in kernels with local arrays,
        # 2026-12-26, flang 23.0): 16 KB. The environment variable LIBOMPTARGET_STACK_SIZE of the run still replaces it.
        ALF_LIB="${ALF_LIB} -Xoffload-linker -mllvm=-amdgpu-assume-external-call-stack-size=16384"
      ;;
      *)
        _alf_drop='s/ -static / /g; s/ -ffast-math / /g'
        _alf_omp="-foffload=amdgcn-amdhsa -foffload-options=amdgcn-amdhsa=-march=${ALF_AMD_ARCH:-gfx90a}"
        printf "${RED}GPU=offload with gfortran: its amdgcn kernels gave wrong results in full runs (KNOWN_ISSUES R2). Prefer AMDFLANG.${NC}\n" 1>&2
      ;;
    esac
    ALF_FLAGS_MODULES="$(echo "${ALF_FLAGS_MODULES} " | sed -e "$_alf_drop" -e 's/ $//') ${_alf_omp} ${_alf_def}"
    ALF_FLAGS_ANA="$(echo "${ALF_FLAGS_ANA} " | sed -e "$_alf_drop" -e 's/ $//') ${_alf_omp} ${_alf_def}"
    ALF_FLAGS_PROG="$(echo "${ALF_FLAGS_PROG} " | sed -e "$_alf_drop" -e 's/ $//') ${_alf_omp} ${_alf_def}${_alf_prog:+ $_alf_prog}"
    ALF_LIB_ANA="${ALF_LIB_ANA} ${_alf_omp}"
    ALF_LIB="${ALF_LIB} ${_alf_omp} -lstdc++"
    _alf_ven="no vendor library"
    case "$GPU_TARGET" in
      intel)
        _alf_ven="matrix product of oneMKL"
        ALF_FLAGS_MODULES="${ALF_FLAGS_MODULES} -I${MKLROOT}/include"
        ALF_LIB="${ALF_LIB} -qmkl -lmkl_sycl_blas -lsycl -ldl"
      ;;
      nvidia)
        _alf_ven="matrix product of cuBLAS"
        ALF_LIB="${ALF_LIB} -cuda -cudalib=cublas"
      ;;
      amd)
        _alf_ven="matrix product of rocBLAS"
        # rocBLAS of the installation that amdflang belongs to, unless ROCM_PATH names one
        _alf_rocm="${ROCM_PATH:-}"
        if [ -z "$_alf_rocm" ]; then
          _alf_rocm="$(readlink -f "$(command -v amdflang)")"
          while [ "${#_alf_rocm}" -gt 1 ] && [ ! -e "$_alf_rocm/lib/librocblas.so" ]; do _alf_rocm="$(dirname "$_alf_rocm")"; done
          [ -e "$_alf_rocm/lib/librocblas.so" ] || _alf_rocm=/opt/rocm
        fi
        ALF_LIB="${ALF_LIB} -L$_alf_rocm/lib -Wl,-rpath,$_alf_rocm/lib -lrocblas -lamdhip64"
        unset _alf_rocm
      ;;
    esac
    export ALF_LIB
    export ALF_GPU="$GPU_TARGET"
    printf "\nGPU target: ${GREEN}%s${NC} (%s, OpenMP offload %s, %s)\n" "$GPU_TARGET" "$ALF_FC" "$_alf_omp" "$_alf_ven"
    unset _alf_ven _alf_def _alf_prog _alf_drop _alf_omp
  ;;
  *)
    unset ALF_GPU
  ;;
esac
export ALF_LIB_ANA
export ALF_FLAGS_QRREF
export ALF_FLAGS_MODULES
export ALF_FLAGS_ANA
export ALF_FLAGS_PROG

# T344-2: GNU 14.3 on arm64 can lose conjg in a vectorized column product.
# Keep the probe out of line so the compiler sees a variable trip count. Only
# Operator_mod.o needs the extra flag, and only after verifying that it works.
check_operator_product()
{
  sh -c 'exec "$ALF_FC" $ALF_FLAGS_PROG -fno-inline "$ALF_DIR/config/check_conjugate.f90" "$@"' \
    sh "$@" -o "$tmpdir/check_conjugate.out" >&2 && "$tmpdir/check_conjugate.out"
}

ALF_FLAGS_OPERATOR=""
if [ "$MACHINE" = GNU ] || [ "$MACHINE" = AMDGPU ] || [ "$ALF_FC" = gfortran ]; then
  _alf_product=$(check_operator_product) || _alf_product=ERROR
  if [ "$_alf_product" = WRONG ]; then
    ALF_FLAGS_OPERATOR="-fno-tree-loop-vectorize"
    _alf_product=$(check_operator_product "$ALF_FLAGS_OPERATOR") || _alf_product=ERROR
    if [ "$_alf_product" = PASS ]; then
      printf 'T344-2: lost complex conjugation. Applying %s to Operator_mod.o only.\n' "$ALF_FLAGS_OPERATOR"
    fi
  fi
  if [ "$_alf_product" != PASS ]; then
    printf 'T344-2: cannot verify complex conjugation with %s.\n' "$ALF_FC" >&2
    # A separate make after a failed source must also refuse to compile.
    unset ALF_FC ALF_FLAGS_OPERATOR _alf_product
    rm -r "$tmpdir"
    return 1
  fi
  unset _alf_product
fi
export ALF_FLAGS_OPERATOR

rm -r "$tmpdir"
printf "\n${GREEN}Temporary directory %s deleted${NC}\n" "$tmpdir"

printf "\nTo compile your program use:    'make'\n\n"
