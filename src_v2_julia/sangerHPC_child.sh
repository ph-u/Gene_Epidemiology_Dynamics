#!/bin/env bash
# author: ph-u
# script: sangerHPC_child.sh
# desc: LSF job TEMPLATE for the NFDS individual-based model (all versions).
#       Do not submit directly: sangerHPC.sh replaces the placeholders
#       vEr (version), tHs (threads), mEm (memory MB), qUe (queue), jNm (job
#       name, an array "…[1-N]" for fits), sTg (stage: pilot | fit) and the
#       dependency line #wDp, and writes sP.sh (pilot job) and sC.sh (fits).
# in: bsub < sC.sh
# out: ../work/pj01-<version>-<jobID>-<index>.{o,e}
# arg: 0
# date: 20260702, 20260824, 20261201 (version selection)

#BSUB -G ph17g
#BSUB -o ../work/pj01-vEr-%J-%I.o
#BSUB -e ../work/pj01-vEr-%J-%I.e
#BSUB -q qUe
#BSUB -n tHs
#BSUB -M mEm
#BSUB -R "select[mem>mEm] rusage[mem=mEm] span[hosts=1]"
#BSUB -J "jNm"
#wDp

PATH="/software/isg/private/wrappers/apptainer/1.4.0:$PATH"

# NFDS_THREADS / NFDS_MEM_MB tell run.sh the job's CPU and memory budget.
# NFDS_STAGE: pilot (one job: the good region) or fit (array: one ABC fit per seed).
# OPENBLAS_NUM_THREADS=1: each simulation is single-threaded; parallelism
# comes from Julia threads (v2_julia) or BRREWABC worker processes (R).
apptainer run \
  --env NFDS_THREADS=tHs --env NFDS_MEM_MB=mEm --env NFDS_STAGE=sTg \
  --env JULIA_NUM_THREADS=tHs --env OPENBLAS_NUM_THREADS=1 \
  --bind ${PWD}/../data:/data --pwd /src_j \
  gene_epidemiology_dynamics_latest.sif bash run.sh vEr ${LSB_JOBINDEX:-1}

exit
## any BSUB -J with the correct format, no matter at any line, later line will replace earlier lines # BSUB -J "tdy[1-360]"
