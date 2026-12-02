#!/bin/bash
#SBATCH --job-name=p217_build
#SBATCH --output=%x.%j.log
#SBATCH --error=%x.%j.err
#SBATCH --time=00:40:00
#SBATCH --no-requeue
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=64
# P2.17: copy of the P213 build_intel.sh (GPU=intel, ifx, oneMKL, LRZ HDF5 shim), paths changed to $SCRATCH/P217.
# Every build directory and source directory must lie inside $SCRATCH/P217; anything else is refused.
# usage: sbatch build_p217.sh <nompi|pp>      nompi = serial HDF5 build (one process), pp = PARALLEL_PARAMS MPI build (harness)
V=${1:-nompi}
A=${SCRATCH:?SCRATCH not set}/P217
SRC=${SRC:-$A/src}
BLD=${BLD:-$A/build_$V}
case "$BLD" in "$A"/build_*) ;; *) echo "refusing BLD=$BLD (outside $A)"; exit 1;; esac
case "$BLD" in *..*) echo "refusing BLD=$BLD"; exit 1;; esac
case "$SRC" in "$A"/src|"$A"/src/*) ;; *) echo "refusing SRC=$SRC"; exit 1;; esac
source $A/jobs/env_intel_pvc.sh
export TMPDIR=$A/tmp
module -t list 2>&1; echo MKLROOT=$MKLROOT
rm -rf $BLD; mkdir -p $BLD; cp -r $SRC/. $BLD/; cd $BLD
case $V in
  nompi) ARGS="IntelLLVM noMPI GPU=intel HDF5 NO-INTERACTIVE" ;;
  pp)    ARGS="IntelLLVM PP GPU=intel HDF5 NO-INTERACTIVE" ;;
  *) echo "unknown variant $V"; exit 1 ;;
esac
# no internet: point configure.sh at the LRZ HDF5 (directory name = compiler version string, as configure computes it)
ifx -o $BLD/gcv $BLD/get_compiler_version.F90; CV=$($BLD/gcv | sed 's/[ ,()]/_/g'); rm -f $BLD/gcv
H5=$(dirname $(dirname $(which h5fc)))
# LRZ HDF5 uses libhdf5_hl_fortran.a (configure.sh expects libhdf5hl_fortran.a) and prints CMake-style 'm;dl': build a thin shim dir
HD=$BLD/h5ext/$CV; mkdir -p $HD/lib $HD/bin
ln -s $H5/include $HD/include
for f in $H5/lib/*.a; do ln -s $f $HD/lib/$(basename $f); done
ln -s $H5/lib/libhdf5_hl_fortran.a $HD/lib/libhdf5hl_fortran.a
printf '#!/bin/bash\n%s/bin/h5fc "$@" | sed -e "s/Extra libraries:.*/Extra libraries: -lm -ldl -lz/"\n' $H5 > $HD/bin/h5fc; chmod +x $HD/bin/h5fc
export ALF_HDF5_DIR=$BLD/h5ext
echo "configure $ARGS"; date -Is
source ./configure.sh $ARGS > configure.log 2>&1; tail -12 configure.log   # never pipe a sourced script
# LRZ HDF5 has separate Fortran C-stub libs (libhdf5_f90cstub.a, libhdf5_hl_f90cstub.a); they must follow libhdf5_fortran.a
case "$ARGS" in *HDF5*) export ALF_LIB="$ALF_LIB $H5/lib/libhdf5_hl_f90cstub.a $H5/lib/libhdf5_hl.a $H5/lib/libhdf5_f90cstub.a $H5/lib/libhdf5.a -lz -ldl -lm";; esac
env | grep ^ALF_ | cut -c1-400
export OMP_NUM_THREADS=1
( time make -j48 all ) 2>&1 | tail -60
date -Is; ls -l Prog/ALF*.out 2>&1
# provenance of this binary (versions and checksum), kept in the build dir
{
  echo "variant $V  build $BLD"
  echo "source commit: $(cat $A/jobs/source_commit.txt 2>/dev/null)"
  echo "ifx: $(ifx --version 2>&1 | head -1)"
  echo "impi: $(mpiexec -V 2>&1 | head -2 | tr '\n' ' ')"
  echo "mkl: $(grep -m1 -E '__INTEL_MKL__ |INTEL_MKL_VERSION' $MKLROOT/include/mkl_version.h 2>/dev/null | tr -s ' ') MKLROOT=$MKLROOT"
  echo "hdf5: $H5"
  echo "md5 Prog/ALF.out: $(md5sum Prog/ALF.out | cut -c1-32)"
} > $BLD/provenance.txt
cat $BLD/provenance.txt
