#!/bin/env bash
# author: ph-u
# script: sangerHPC.sh
# desc: run the NFDS ABC-SMC fits (one per seed) for ANY of the three model
#       versions, on the Sanger LSF farm OR on an OpenStack VM (detected below).
# in: bash sangerHPC.sh [version] [threads] [memory_MB] [queue] [concurrent]
#       version    = v2_julia (default) | v2_r | v1
#       threads    = CPU slots per job          (default: 7 for v2_julia, 20 for R)
#       memory_MB  = LSF memory limit per job   (default: 8000 for v2_julia, 12000 for R)
#       queue      = LSF queue                  (default: week for both v2 versions, basement for v1)
#       concurrent = VM ONLY: fits running at the same time
#                    (default: as many as the VM's cores allow, cores / threads,
#                     at least 1; LSF ignores it and schedules the array itself)
#     examples:
#       bash sangerHPC.sh                     # latest model, Julia, defaults
#       bash sangerHPC.sh v2_r                # expanded R model
#       bash sangerHPC.sh v1                  # baseline R model (benchmark)
#       bash sangerHPC.sh v2_julia 10 12000   # Julia with 10 threads, 12 GB
#       bash sangerHPC.sh v2_julia 13 8000 week 2   # 26-core VM: 2 fits x 13 threads
# out: v2 versions: the pilot runs FIRST and writes ../data/good_region_<version>.csv,
#      then one ABC fit per seed in ../raw/seed.csv, every fit using that SAME
#      region.  The fits follow the pilot automatically: on LSF through
#      bsub -w "done(<pilot>)", on the VM because the pilot runs to completion
#      before the loop starts.  v1: the fits only (it has no pilot stage).
#      BOTH stages use the SAME generated script, sC.sh (a filled-in copy of
#      sangerHPC_child.sh); the stage is passed in NFDS_STAGE, so there is no
#      separate pilot script any more (sP.sh is gone, 2026-12-15).
#      An existing ../data/good_region_<version>.csv is reused (no pilot run);
#      NFDS_REPILOT=1 forces a new pilot (e.g. after changing the data).
#      Fits resume automatically, so after a queue time-out just run this again.
# arg: 0-5
# date: 20260702, 20260824, 20261201 (version selection), 20261215 (one job script,
#       seed list read from ../raw/seed.csv, VM concurrency is an argument)
#
# Why these defaults?
#   v2_julia: measured on the Massachusetts data (k = 800 000) after the
#             2026-12-01 alignment with v2_r, 6 threads: peak RSS 1.2 GB during
#             the ABC and 1.8 GB during the posterior export (with the heap
#             hint run.sh derives from this limit).  8000 MB leaves > 3x headroom.
#   v2_r:     the slots and memory this R model was already run with
#             (20 slots, 12000 MB), on the same queue as v2_julia.
#   v1:        the settings this benchmark was already run with
#             (20 slots, 12000 MB, basement).
#   Queue:    both v2 versions use "week" (2026-12-15).  A fit that does not
#             finish inside the queue's limit is simply resubmitted: it resumes
#             from the generations already written (see run.sh / README).

PATH="/software/isg/private/wrappers/apptainer/1.4.0:$PATH"

##### Arguments #####
vEr="${1:-v2_julia}"
case "${vEr}" in
  v2_julia) dThr=7;  dMem=8000;  dQue=week ;;
  v2_r)     dThr=20; dMem=12000; dQue=week ;;
  v1)       dThr=20; dMem=12000; dQue=basement ;;   # benchmark: unchanged settings
  *) echo "sangerHPC.sh: unknown version '${vEr}' (use v1 | v2_r | v2_julia)" >&2; exit 2 ;;
esac
tHs="${2:-$dThr}"; mEm="${3:-$dMem}"; qUe="${4:-$dQue}"

# VM only: how many fits run at the same time.  The default fills the machine
# (26-core VM, 7 threads -> 3) but never drops below 1; each extra concurrent
# fit also costs another ~mEm of RAM, so lower it on a memory-tight VM.
nCpu=$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 1)
lIm="${5:-$(( nCpu / tHs > 0 ? nCpu / tHs : 1 ))}"
echo -e "`date`: version=${vEr} threads=${tHs} mem=${mEm}MB queue=${qUe} concurrent=${lIm} (cores=${nCpu})"

mkdir -p ../data

##### Container (all three versions live in the same image) #####
[[ -f gene_epidemiology_dynamics_latest.sif ]] && rm gene_epidemiology_dynamics_latest.sif
apptainer pull docker://ghcr.io/ph-u/gene_epidemiology_dynamics:latest

##### Fill in the job template -> ONE script for both stages #####
# Placeholders in sangerHPC_child.sh: vEr (version) tHs (threads) mEm (memory)
#   qUe (queue).  The STAGE is NOT a placeholder: sC.sh reads it from
#   NFDS_STAGE, and the seed entry from ${LSB_JOBINDEX} (LSF) or its first
#   argument (VM).  So the pilot and the fits run the very same file.
sed -e "s/vEr/${vEr}/g" -e "s/tHs/${tHs}/g" -e "s/mEm/${mEm}/g" -e "s/qUe/${qUe}/g" \
    sangerHPC_child.sh > sC.sh

##### Good region: one pilot for all seeds (v2 versions) #####
gRf="../data/good_region_${vEr}.csv"
pIlot=0
if [[ "${vEr}" != "v1" ]]; then
  if [[ -f "${gRf}" && "${NFDS_REPILOT:-0}" != "1" ]]; then
    echo "`date`: reusing ${gRf} (NFDS_REPILOT=1 to recompute)"
  else
    rm -f "${gRf}"; pIlot=1
  fi
fi
pNm="gdyP-${vEr}-$$"                      # unique pilot job name (dependency target)

##### Seed list: ../raw/seed.csv is the SAME file the container reads as #####
##### /raw/seed.csv (Dockerfile: COPY raw /raw), so the number of fits here #####
##### always matches the seeds run.sh can look up.                          #####
sDf="../raw/seed.csv"
[[ -f "${sDf}" ]] || { echo "sangerHPC.sh: ${sDf} not found" >&2; exit 4; }
nSd=$(grep -c '[^[:space:]]' "${sDf}")   # non-blank lines = seeds
(( nSd > 0 )) || { echo "sangerHPC.sh: ${sDf} holds no seed" >&2; exit 4; }

if [[ $USER != "ubuntu" ]];then
  ##### Sanger farm (LSF): submit sC.sh twice, same file, different stage #####
  # The job name, the array range and the dependency are given on the bsub
  # COMMAND LINE, which overrides the #BSUB lines inside the file.
  dEp=()
  if (( pIlot )); then
    NFDS_STAGE=pilot bsub -J "${pNm}" < sC.sh
    dEp=(-w "done(${pNm})")             # fits start only after the pilot succeeded
  fi
  ##### one array element per seed #####
  # ${dEp[@]+…}: expands to nothing when there is no dependency (empty array)
  NFDS_STAGE=fit bsub -J "gdy-${vEr}[1-${nSd}]" ${dEp[@]+"${dEp[@]}"} < sC.sh
else
  ##### OpenStack VM (no LSF): the same sC.sh, run here, lIm fits at a time #####
  if (( pIlot )); then
    echo -e "`date`: pilot (${vEr}) — the fits start when it is done"
    NFDS_STAGE=pilot bash sC.sh 1 1> ../work/pj01-${vEr}-pilot.txt \
      || { echo "pilot failed: see ../work/pj01-${vEr}-pilot.txt" >&2; exit 1; }
  fi
  # The pilot above has finished (and written the region file) before any fit
  # starts, which is what bsub -w does on the farm.
  for i in `seq 1 ${nSd}`;do
    while (( $(jobs -rp | wc -l) >= lIm ));do
      wait -n
    done
    NFDS_STAGE=fit bash sC.sh ${i} 1> ../work/pj01-${vEr}-${i}.txt &
    echo -e "`date`: Started ${vEr} seed entry ${i} of ${nSd}"
  done
  wait
fi

exit
