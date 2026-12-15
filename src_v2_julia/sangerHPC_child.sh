#!/bin/env bash
# author: ph-u
# script: sangerHPC_child.sh
# desc: ONE job script for the NFDS individual-based model, used by BOTH stages
#       (pilot and fit) and on BOTH hosts (Sanger LSF farm and OpenStack VM).
#       Do not run directly: sangerHPC.sh replaces the placeholders vEr
#       (version), tHs (threads), mEm (memory MB) and qUe (queue), and writes
#       the result as sC.sh.
#       2026-12-15: the pilot no longer gets a script of its own (there used to
#       be a second copy, sP.sh).  The STAGE and the SEED ENTRY are inputs, not
#       placeholders, so one script covers every case:
#         NFDS_STAGE   pilot | fit        (default fit)
#         seed entry   ${LSB_JOBINDEX} on LSF, else the first argument
#       The job NAME and the dependency are given to bsub on the command line
#       (bsub -J … -w …), which overrides the #BSUB lines below.
# in: LSF : NFDS_STAGE=pilot bsub -J <name> < sC.sh
#           NFDS_STAGE=fit   bsub -J "<name>[1-N]" -w "done(<pilot>)" < sC.sh
#     VM  : NFDS_STAGE=pilot bash sC.sh 1
#           NFDS_STAGE=fit   bash sC.sh <seed entry>
# out: ../work/pj01-<version>-<jobID>-<index>.{o,e}  (LSF)
# arg: 0-1   (seed entry; only used when LSB_JOBINDEX is unset)
# date: 20260702, 20260824, 20261201 (version selection), 20261215 (one script for both stages)

#BSUB -G ph17g
#BSUB -o ../work/pj01-vEr-%J-%I.o
#BSUB -e ../work/pj01-vEr-%J-%I.e
#BSUB -q qUe
#BSUB -n tHs
#BSUB -M mEm
#BSUB -R "select[mem>mEm] rusage[mem=mEm] span[hosts=1]"
#BSUB -J "gdy-vEr"

PATH="/software/isg/private/wrappers/apptainer/1.4.0:$PATH"

# Stage and seed entry come from the environment / the argument list, so the
# SAME file serves the pilot and every fit.  On LSF the array index is set by
# the scheduler; on the VM it is the first argument.
sTg="${NFDS_STAGE:-fit}"
iDx="${LSB_JOBINDEX:-${1:-1}}"

# NFDS_THREADS / NFDS_MEM_MB tell run.sh the job's CPU and memory budget.
# NFDS_STAGE: pilot (one job: the good region) or fit (one ABC fit per seed).
# OPENBLAS_NUM_THREADS=1: each simulation is single-threaded; parallelism
# comes from Julia threads (v2_julia) or BRREWABC worker processes (R).
apptainer run \
  --env NFDS_THREADS=tHs --env NFDS_MEM_MB=mEm --env NFDS_STAGE="${sTg}" \
  --env JULIA_NUM_THREADS=tHs --env OPENBLAS_NUM_THREADS=1 \
  --bind ${PWD}/../data:/data --pwd /src_j \
  gene_epidemiology_dynamics_latest.sif bash run.sh vEr "${iDx}"

exit
## any BSUB -J with the correct format, no matter at any line, later line will replace earlier lines # BSUB -J "tdy[1-360]"
