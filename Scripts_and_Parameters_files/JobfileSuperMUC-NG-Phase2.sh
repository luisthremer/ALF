#!/bin/bash
#
# Sample jobscript for the GPU nodes of SuperMUC-NG Phase 2 (LRZ), Intel Data Center GPU Max 1550 (Ponte Vecchio).
# ALF has to be built with GPU=intel, e.g.  source configure.sh SUPERMUCNG2 MPI GPU=intel  (same modules as below).
#
# The following jobscript contains a few 'variables' marked by the ##...## pattern.
# The user has to provide the appropriate values, e.g. replace ##Nnodes## by 1 if the job is supposed to run on a single node.
# Most variables are self-explanatory, one exception might be NrankPtile, the number of MPI tasks sharing one GPU tile.
#
# One node has 4 GPUs with 2 tiles each (8 tiles, used as 8 separate devices) and 2 sockets x 56 cores.
# GPUs 0,1 (tiles 0-3) sit on socket 0 (cores 0-55), GPUs 2,3 (tiles 4-7) on socket 1 (cores 56-111).
# Each tile therefore has 14 nearby cores. Useful configurations are NrankPtile = 1, 2 or 4 (4 gave the best
# throughput per node for independent Monte Carlo chains), i.e. NtaskPnode = 8 * NrankPtile.
# A rank must not be pinned to a single core: the GPU runtime starts helper threads (one core made it ~6x slower).
#
# Acceleration settings (update scheme, N_delay): copy the machine file Accel_SuperMUC-NG-Phase2 of this folder into the run directory
# and set Accel_file = "Accel_SuperMUC-NG-Phase2" in &VAR_QMC of the parameters file.
#
#SBATCH --job-name ##NAME##
#SBATCH --output=out.%j.log
#SBATCH --error=err.%j.log
#Notification and type
#SBATCH --mail-type=ALL
#SBATCH --mail-user=##EMAIL##
# Wall clock limit (HH:MM:SS):
#SBATCH --time=##TIME##
#SBATCH --no-requeue
#Setup of execution environment
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH --account=##projectID##

#available partitions: test, general (GPU nodes are always allocated as whole nodes)
#SBATCH --partition=##PARTITION##
#SBATCH --nodes=##Nnodes##
#SBATCH --ntasks-per-node=##NtaskPnode##

#Important
module load slurm_setup

# ifx >= 2025.3 is needed (omp_lib of 2025.1/2025.2 lacks omp_get_interop_*, used by the oneMKL backend).
# Never pipe 'module load' (a pipe runs it in a subshell and nothing is loaded).
module load intel/2025.3.0 intel-mpi/2021.15.0
module unload intel-mkl
module load intel-mkl/2025.3.0 hdf5/1.14.5-intel25

# Stop instead of silently running on the host if no GPU is found.
export OMP_TARGET_OFFLOAD=MANDATORY
# OpenMP threads per rank on the host side (most work runs on the GPU).
export OMP_NUM_THREADS=3

NrankPtile=##NrankPtile##
# Let several ranks share one tile efficiently: one compute command streamer (CCS) per rank on each tile.
export ZEX_NUMBER_OF_CCS=0:$NrankPtile,1:$NrankPtile,2:$NrankPtile,3:$NrankPtile,4:$NrankPtile,5:$NrankPtile,6:$NrankPtile,7:$NrankPtile

# The pinning is done per rank by the small wrapper below, so Intel MPI pinning is switched off.
# Local rank r uses tile r / NrankPtile (ZE_AFFINITY_MASK) and the 14 cores next to that tile (plus their hyperthreads).
# This DOES NOT have to be adapted to the choice of Ntasks.
export I_MPI_PIN=0 NrankPtile
cat > pin_tile.sh <<'EOF'
#!/bin/bash
r=${MPI_LOCALRANKID:?MPI_LOCALRANKID not set}
tile=$(( r / NrankPtile )); s=$(( tile / 4 ))
c0=$(( s * 56 + (tile % 4) * 14 )); c1=$(( c0 + 13 ))
export ZE_AFFINITY_MASK=$tile
exec numactl --physcpubind=$c0-$c1,$(( c0 + 112 ))-$(( c1 + 112 )) --membind=$s "$@"
EOF
chmod +x pin_tile.sh

# Run the restart script from this run directory before launching ALF.
if [ -f out_to_in_temper.sh ]; then
  bash ./out_to_in_temper.sh || exit 1
elif [ -f out_to_in.sh ] && ! ls Temp_*/confout_[0-9]* >/dev/null 2>&1; then
  bash ./out_to_in.sh || exit 1
else
  # A first run or prepared input needs no move. Ignore logs and temporary files.
  for f in confout.manifest out_to_in.pending confout_[0-9]* Temp_*/confout_[0-9]*; do
    [ -e "$f" ] || continue
    case "$f" in
      confout.manifest|out_to_in.pending) ;;
      *) echo "${f##*/}" | grep -Eq '^confout_[0-9]+(\.g[0-9]+)?(\.h5)?$' || continue ;;
    esac
    echo "job: $f needs the matching out_to_in script (Temp_*: out_to_in_temper.sh) in this directory" >&2
    exit 1
  done
fi
mpiexec -n $SLURM_NTASKS ./pin_tile.sh ##EXECUTABLE##
