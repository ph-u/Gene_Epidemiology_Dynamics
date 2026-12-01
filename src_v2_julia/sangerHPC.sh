#!/bin/env bash
# author: ph-u
# script: sangerHPC.sh
# desc: submit NFDS ABC-SMC jobs (one per seed) for ANY of the three model versions
# in: bash sangerHPC.sh [version] [threads] [memory_MB] [queue]
#       version   = v2_julia (default) | v2_r | v1
#       threads   = CPU slots per job          (default: 7 for v2_julia, 20 for R)
#       memory_MB = LSF memory limit per job   (default: 8000 for v2_julia, 12000 for R)
#       queue     = LSF queue                  (default: week for v2_julia, basement for R)
#     examples:
#       bash sangerHPC.sh                     # latest model, Julia, defaults
#       bash sangerHPC.sh v2_r                # expanded R model
#       bash sangerHPC.sh v1                  # baseline R model (benchmark)
#       bash sangerHPC.sh v2_julia 10 12000   # Julia with 10 threads, 12 GB
# out: one LSF array job (sC.sh is the filled-in copy of sangerHPC_child.sh)
# arg: 0-4
# date: 20260702, 20260824, 20261201 (version selection)
#
# Why these defaults?
#   v2_julia: measured on the Massachusetts data (k = 800 000) after the
#             2026-12-01 alignment with v2_r, 6 threads: peak RSS 1.2 GB during
#             the ABC and 1.8 GB during the posterior export (with the heap
#             hint run.sh derives from this limit).  8000 MB leaves > 3x headroom.
#   v1, v2_r: the settings these R models were already run with
#             (20 slots, 12000 MB, basement).

PATH="/software/isg/private/wrappers/apptainer/1.4.0:$PATH"

##### Arguments #####
vEr="${1:-v2_julia}"
case "${vEr}" in
  v2_julia) dThr=7;  dMem=8000;  dQue=week ;;
  v2_r|v1)  dThr=20; dMem=12000; dQue=basement ;;
  *) echo "sangerHPC.sh: unknown version '${vEr}' (use v1 | v2_r | v2_julia)" >&2; exit 2 ;;
esac
tHs="${2:-$dThr}"; mEm="${3:-$dMem}"; qUe="${4:-$dQue}"
echo -e "`date`: version=${vEr} threads=${tHs} mem=${mEm}MB queue=${qUe}"

mkdir -p ../data

##### Container (all three versions live in the same image) #####
[[ -f gene_epidemiology_dynamics_latest.sif ]] && rm gene_epidemiology_dynamics_latest.sif
apptainer pull docker://ghcr.io/ph-u/gene_epidemiology_dynamics:latest

##### Fill in the job template #####
# Placeholders in sangerHPC_child.sh:  vEr (version)  tHs (threads)
#                                      mEm (memory)   qUe (queue)   mAx (array size)
fIll=(-e "s/vEr/${vEr}/g" -e "s/tHs/${tHs}/g" -e "s/mEm/${mEm}/g" -e "s/qUe/${qUe}/g")

if [[ $USER != "ubuntu" ]];then
  ##### Sanger farm (LSF): one array element per line of seed.csv #####
  sed "${fIll[@]}" -e "s/mAx/$(( `wc -l < ../upload/seed.csv` ))/" sangerHPC_child.sh > sC.sh
  bsub < sC.sh
else
  ##### OpenStack VM (no LSF): run seeds locally, lIm at a time #####
  # ${LSB_JOBINDEX} -> ${1}, so "bash sC.sh i" runs seed entry i.
  lIm=2
  sed "${fIll[@]}" -e "s/LSB_JOBINDEX/1/" sangerHPC_child.sh > sC.sh
  i0=`wc -l < ../data/seed.csv`
  for i in `seq 1 ${i0}`;do
    while (( $(jobs -rp | wc -l) >= lIm ));do
      wait -n
    done
    bash sC.sh ${i} 1> ../work/pj01-${vEr}-${i}.txt &
    echo -e "`date`: Submitted ${vEr} ${i}"
  done
  wait
fi

exit
