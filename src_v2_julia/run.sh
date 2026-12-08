#!/bin/env bash
# author: ph-u
# script: run.sh
# desc: run ONE ABC-SMC NFDS parameter-estimation job, for any of the three model
#       versions, INSIDE the container (called by sangerHPC_child.sh).
# in: bash run.sh [version] [seed entry]
#       version    = v2_julia (default) | v2_r | v1
#       seed entry = line number in ../raw/seed.csv (1, 2, 3 …), e.g. ${LSB_JOBINDEX}
#     Backwards compatible: "bash run.sh 3" (a number only) = v2_julia, seed entry 3.
# out: ../data/run_<seed>/              (v1;       fixed by src_v1/model.r)
#      ../data/run_v2_r_<seed>/         (v2_r;     via NFDS_OUT)
#      ../data/run_v2_julia_<seed>/     (v2_julia; via NFDS_OUT)
#      Separate folders so different versions run with the same seed never
#      overwrite each other's files.
# arg: 2
# env (optional): NFDS_THREADS  number of threads / CPU slots   (default: LSB_DJOB_NUMPROC, else 1)
#                 NFDS_MEM_MB   job memory limit in MB, used to cap Julia's heap
#                 NFDS_STAGE    fit (default) | pilot   (v2 versions only, 2026-12-08)
#                   pilot: find the GOOD REGION of distances once (one job) and write
#                          ../data/good_region_<version>.csv (lo,hi,…);
#                   fit:   the ABC fit; its final threshold is placed inside the
#                          region read from that file, so ALL seeds of an array
#                          use the SAME region.  Without the file a v2 fit stops
#                          with an error (set NFDS_GOOD_REGION="lo,hi" to override).
#                 NFDS_N_PARTICLES  particles per generation (default 500)
#   A fit folder that already holds generations is RESUMED automatically, so a
#   job killed by the queue's time limit can simply be resubmitted.
# date: 20260824, 20261201 (multi-version dispatch)
#
# Container layout (see Dockerfile):
#   /src_v1  = src_v1/      (files renamed *.1.r -> *.r at build time)
#   /src_r   = src_v2_r/
#   /src_j   = src_v2_julia/
#   /raw     = raw/          /data = bind-mounted host data directory

set -euo pipefail

##### Parse arguments (version is optional for backwards compatibility) #####
if [[ $# -ge 1 && "$1" =~ ^[0-9]+$ ]]; then
  vEr="v2_julia"; iDx="$1"
else
  vEr="${1:-v2_julia}"; iDx="${2:-1}"
fi

nThr="${NFDS_THREADS:-${LSB_DJOB_NUMPROC:-1}}"
# The ACTUAL seed value on line iDx of seed.csv (Julia takes the value; the
# R models take the line number and look the value up themselves).
sEed=$(sed -n "${iDx}p" /raw/seed.csv | tr -d '[:space:]')
[[ -n "${sEed}" ]] || { echo "run.sh: no seed on line ${iDx} of /raw/seed.csv" >&2; exit 1; }
sTg="${NFDS_STAGE:-fit}"

echo "`date`: run.sh | version=${vEr} | stage=${sTg} | seed entry=${iDx} (seed ${sEed}) | threads=${nThr} | mem=${NFDS_MEM_MB:-unset} MB"

##### Good region shared by all seeds of a version (v2 only) #####
gRf="/data/good_region_${vEr}.csv"
if [[ "${vEr}" != "v1" && "${sTg}" == "fit" && -z "${NFDS_GOOD_REGION:-}" ]]; then
  [[ -f "${gRf}" ]] || { echo "run.sh: ${gRf} missing - run the pilot stage first (sangerHPC.sh does this)" >&2; exit 3; }
  export NFDS_GOOD_REGION=$(awk -F, 'NR == 2 {print $1 "," $2}' "${gRf}")
  echo "`date`: good region ${NFDS_GOOD_REGION} (from ${gRf}, shared by all seeds)"
fi
[[ "${sTg}" == "pilot" ]] && export PILOT=region
# pilot jobs write to their own folder; the region file is copied to /data afterwards
oUt() { if [[ "${sTg}" == "pilot" ]]; then echo "../data/pilot_${vEr}"; else echo "../data/run_${vEr}_${sEed}"; fi; }
cpRegion() { [[ "${sTg}" == "pilot" ]] && cp "${NFDS_OUT}/res/csv/pilot_good_region.csv" "${gRf}" \
               && echo "`date`: good region written to ${gRf}: $(awk -F, 'NR == 2 {print $1 "," $2}' "${gRf}")"; true; }

case "${vEr}" in

  ##### v1 — baseline R model (src_v1, unchanged) #####
  v1)
    [[ "${sTg}" == "fit" ]] || { echo "run.sh: v1 has no pilot stage" >&2; exit 2; }
    cd /src_v1
    export NFDS_SRC=/src_v1            # BRREWABC workers re-load the model from here
    # v1 reads the ORIGINAL data layout (column "VT", no Deme/Age), i.e.
    # data/mass.input, not the v2 pre-processed pp-mass.tsv.  Build a v1 copy
    # of input.csv once, pointing its "data" row at mass.input.
    if [[ ! -f ../data/input_v1.csv ]]; then
      sed -e 's#^data,[^,]*,#data,../data/mass.input,#' ../data/input.csv > ../data/input_v1.csv
      echo "`date`: created ../data/input_v1.csv (data -> ../data/mass.input)"
    fi
    Rscript model.r ../data/input_v1.csv "${iDx}"
    ;;

  ##### v2_r — expanded R model #####
  v2_r)
    cd /src_r
    export NFDS_SRC=/src_r
    export NFDS_OUT="$(oUt)"
    Rscript model.r ../data/input.csv "${iDx}"
    cpRegion
    ;;

  ##### v2_julia — expanded model in Julia (default) #####
  v2_julia)
    cd /src_j
    export NFDS_OUT="$(oUt)"
    # One BLAS thread per simulation: parallelism comes from Julia threads.
    export OPENBLAS_NUM_THREADS=1
    # Heap size hint: tell Julia's garbage collector the real memory budget
    # (60 % of the LSF limit) instead of letting it size itself from the whole
    # node's RAM.  Expected peak is ~0.25 GB per thread + ~1 GB (see README).
    hEap=()
    [[ -n "${NFDS_MEM_MB:-}" ]] && hEap=(--heap-size-hint="$(( NFDS_MEM_MB * 6 / 10 ))M")
    # ${hEap[@]+...} expands to nothing when the array is empty (safe with set -u)
    julia --project=/src_j --threads "${nThr}" ${hEap[@]+"${hEap[@]}"} model.jl ../data/input.csv "${sEed}"
    cpRegion
    ;;

  *)
    echo "run.sh: unknown version '${vEr}' (use v1 | v2_r | v2_julia)" >&2
    exit 2
    ;;
esac

exit
