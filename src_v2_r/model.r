#!/usr/bin/env Rscript
# author: ph-u, nickjcroucher
# script: model.r
# desc: NFDS ABCSMC v2 -- ABC fitting and posterior export
# Features: metapopulation (heterogeneous mWithin matrix) | multi-vaccine |
#           host age structure | co-infection | infection/colonisation history
# in: Rscript model.r [../raw/input.csv] [seed entry]
# out: ../data/run_<seed>/{setupState.RData, tmp/, res/,
#                          nfdsG_*.rds, nfdsHostState_*.rds,
#                          nfdsHHist_*.rds, nfdsGenotypes_*.csv}
# arg: 1
# date: 20260919

argv = (commandArgs(TRUE))
if(length(argv) != 2){ argv = c("../data/input.csv", 1) }

##### Environment #####
library(BRREWABC)
nCPU = as.integer(Sys.getenv("LSB_DJOB_NUMPROC", unset = "1"))
sEed = read.csv("../raw/seed.csv", header = FALSE)[[1]][as.numeric(argv[2])]
stopifnot(length(sEed) == 1, !is.na(sEed))

##### Per-run directory (concurrent seeds must NOT share tmp/) #####
## NFDS_OUT (optional, added 2026-12-01) overrides the folder.  src_v2_julia/run.sh
## sets it to ../data/run_v2_r_<seed> so v1 / v2_r / v2_julia never share a folder.
oUtDir = Sys.getenv("NFDS_OUT", unset = file.path("..", "data", paste0("run_", sEed)))
dir.create(oUtDir, recursive = TRUE, showWarnings = FALSE)
oUtDir = normalizePath(oUtDir, mustWork = TRUE)

## BRREWABC communicates between master and workers by writing one CSV file per
## simulation into oUtDir/tmp/.  At ~1.8 s per read.csv call and 1,069 calls,
## this consumed 98.8% of wall time when tmp/ lived on a network/spinning-disk
## filesystem.  Redirecting tmp/ to /dev/shm (a RAM-backed tmpfs present on
## Linux hosts including Sanger farm22 nodes) eliminates the filesystem latency.
## If /dev/shm is unavailable the fallback creates a normal on-disk directory.
tmpTarget = file.path(oUtDir, "tmp")
## (2026-12-08) a function, because abcsmc() deletes tmp/ when it returns and
## the fit now calls abcsmc() once per generation (see "ABC-SMC fitting").
ensure_tmp = function(quiet = FALSE){
  if(dir.exists("/dev/shm")){
    ramTmp = file.path("/dev/shm", paste0("nfds_", sEed, "_tmp"))
    dir.create(ramTmp, recursive = TRUE, showWarnings = FALSE)
    ## Remove any existing directory and replace with a symlink to RAM
    if(dir.exists(tmpTarget) && !identical(Sys.readlink(tmpTarget), ramTmp))
      unlink(tmpTarget, recursive = TRUE)
    if(!file.exists(tmpTarget)) file.symlink(ramTmp, tmpTarget)
    if(!quiet) message(date(), ": BRREWABC tmp/ -> ", ramTmp, " (RAM disk)")
  } else {
    dir.create(tmpTarget, recursive = TRUE, showWarnings = FALSE)
    if(!quiet) message(date(), ": /dev/shm unavailable; BRREWABC tmp/ on disk")
  }
}
ensure_tmp()
Sys.setenv(NFDS_STATE = file.path(oUtDir, "setupState.RData"))

source("setup.r")

## Save BEFORE set.seed() -- workers must not share one RNG state.
## compress = FALSE: the state file is larger on disk (~3-5x) but loads in
## ~0.5 s instead of ~8-15 s per worker, because there is no decompression
## step.  Workers call load(NFDS_STATE) once at cold-start; with 10 workers
## across a full ABC-SMC run this saves several minutes of pure overhead.
save(list = ls(envir = globalenv()), file = Sys.getenv("NFDS_STATE"),
     envir = globalenv(), compress = FALSE)
set.seed(sEed)

##### Priors (all unif(0,1); m.nfds rescales internally) #####
## Parameters:
##   propStrong       -- fraction of loci under strong NFDS
##   fSelected        -- strong NFDS coefficient   (rescaled x0.22)
##   wSelected        -- weak NFDS coefficient     (rescaled x0.15)
##   migration        -- external immigration       (rescaled x0.2)
##   (coInf           -- NOT fitted: fixed at COINF_FIXED = 0, so a transmission
##                       burst never lands in an occupied host; user decision,
##                       2026-12-15)
##   x_m              -- probability a bacterium is cleared by immunity before
##                       it transmits                               U(0, 1)
##   lambdaC_q        -- strain ceiling: lambda_c = qpois(lambdaC_q, 2), i.e. a
##                       Poisson(mean 2) prior on lambda_c (BRREWABC only has
##                       uniform priors).  Host ceiling C = 1 + floor(Exp(mean
##                       lambda_c)); see https://doi.org/10.1128/jcm.00157-11 and
##                       https://doi.org/10.1038/s41564-022-01238-1
##   mWithin_d1_d2    -- directed migration d1->d2  (rescaled x0.1)
##   vSelected_v      -- vaccine v efficacy         (rescaled x0.5)
##
## Total parameters: 6 + nD*(nD-1) + nVac
prior_dist <- list(nfds = c(
  list(c("propStrong", "unif", 0, 1),
       c("fSelected",  "unif", 1e-6, .22),
       c("wSelected",  "unif", 1e-6, .15),
       c("migration",  "unif", 0, 1),
       c("x_m",        "unif", 0, 1),
       c("lambdaC_q",  "unif", 0, 1)),
  ## Heterogeneous migration: one parameter per DIRECTED deme pair
  do.call(c, lapply(seq_len(nD), function(d1)
    lapply(seq_len(nD)[seq_len(nD) != d1], function(d2)
      c(paste0("mWithin_", d1, "_", d2), "unif", 0, 1)))),
  ## Per-vaccine efficacy
  lapply(seq_len(nVac), function(v) c(paste0("vSelected", v), "unif", 0, 1))))

##### Pilot mode: distance range of prior draws (quick look; the fit itself
##### runs the good-region pilot below) #####
## Usage: PILOT=200 Rscript model.r ../raw/input.csv 1
## Read the printed quantiles; set distance_threshold_min just below them.
if(nzchar(Sys.getenv("PILOT")) && Sys.getenv("PILOT") != "region"){
  pR = prior_dist$nfds
  d  = replicate(as.integer(Sys.getenv("PILOT")), nfds_jsd(
         setNames(lapply(pR, function(z) runif(1, as.numeric(z[3]), as.numeric(z[4]))),
                  vapply(pR, `[`, character(1), 1)), mIg0))
  print(summary(d)); print(quantile(d, c(.01, .05, .10)))
  cat("rejected simulations:", sum(d == ncol(mIg0) * log(2)), "of", length(d), "\n")
  quit(save = "no")
}

##### Pilot: the GOOD REGION of distances (2026-12-08, user decision) #####
## BRREWABC's distance_threshold_min = 0.05 is never reached on real data:
## even good parameter values give distances of ~0.15-0.18 on Massachusetts,
## because the model is random and the survey finite.  The fit must stop with
## its threshold epsilon INSIDE the range of distances good parameters produce
## (the "good region"): not above it (stopped too early), not below it (only
## lucky runs pass).  A pilot of prior draws cannot see that region, so the
## pilot also searches for good parameters (same procedure as v2_julia's
## pilot_good_region in model.jl):
##   1. n0 prior points (Latin hypercube), one run each; the nPre best are
##      re-scored by the mean of repsScore runs (one run varies by ~+-0.02).
##   2. Refinement rounds: propose nRound points around the nElite best (by
##      mean score; Gaussian steps with the elite's spread, inside the prior),
##      score each by the mean of repsScore runs; stop after `patience`
##      rounds without a >= 1 % improvement of the elite's median score.
##   3. Luck check: re-run the nCand best points candReps times; keep the one
##      with the lowest median distance (thetaHat).
##   4. Re-run thetaHat nReps times; good region = 5 % - 95 % quantiles.
## NFDS_GOOD_REGION="lo,hi" skips the pilot.  Simulations run in parallel on
## nCPU cores (parallel::mclapply; each calls the shared C core).
pR    = prior_dist$nfds
pNm   = vapply(pR, `[`, character(1), 1)
pLo   = as.numeric(vapply(pR, `[`, character(1), 3))
pHi   = as.numeric(vapply(pR, `[`, character(1), 4))
## distances of the rows of M (parameter matrix, columns = pNm), in parallel
evalRows = function(M){
  as.numeric(unlist(parallel::mclapply(seq_len(nrow(M)), function(i)
    nfds_jsd(as.list(setNames(M[i, ], pNm)), mIg0), mc.cores = nCPU, mc.set.seed = TRUE)))
}
scoreRows = function(M, reps){
  d = evalRows(M[rep(seq_len(nrow(M)), each = reps), , drop = FALSE])
  colMeans(matrix(d, nrow = reps))
}
perturbRow = function(x, sd){
  vapply(seq_along(x), function(j){
    repeat{ v = rnorm(1, x[j], sd[j]); if(v >= pLo[j] && v <= pHi[j]) return(v) } }, 0)
}
pilot_good_region = function(n0 = 300, nPre = 30, nRound = 60, repsScore = 3,
                             maxRounds = 25, patience = 3, nElite = 15, nCand = 5,
                             candReps = 12, nReps = 32, qLo = .05, qHi = .95){
  message(date(), ": pilot - searching for the good region of distances ...")
  RNGkind("L'Ecuyer-CMRG"); set.seed(sEed + 7L)
  L  = lhs::randomLHS(n0, length(pNm))
  M0 = sweep(sweep(L, 2, pHi - pLo, `*`), 2, pLo, `+`); colnames(M0) = pNm
  d0 = evalRows(M0); nSim = n0
  M  = M0[order(d0)[seq_len(min(nPre, n0))], , drop = FALSE]
  s  = scoreRows(M, repsScore); nSim = nSim + nrow(M) * repsScore
  best = Inf; stale = 0
  for(r in seq_len(maxRounds)){
    el  = order(s)[seq_len(min(nElite, length(s)))]
    E   = M[el, , drop = FALSE]
    sdE = pmax(apply(E, 2, sd), 1e-3 * (pHi - pLo))
    med = median(s[el])
    message(sprintf("Pilot round %2d: elite median score %.4f | best %.4f | %d simulations",
                    r, med, min(s), nSim))
    if(med < best * .99){ best = med; stale = 0 } else { stale = stale + 1; if(stale >= patience) break }
    Mn = t(vapply(seq_len(nRound), function(i) perturbRow(E[sample.int(nrow(E), 1), ], sdE),
                  numeric(length(pNm))))
    colnames(Mn) = pNm
    M = rbind(M, Mn); s = c(s, scoreRows(Mn, repsScore)); nSim = nSim + nRound * repsScore
  }
  cand = order(s)[seq_len(min(nCand, length(s)))]
  meds = vapply(cand, function(c) median(evalRows(M[rep(c, candReps), , drop = FALSE])), 0)
  nSim = nSim + nCand * candReps
  thetaHat = M[cand[which.min(meds)], ]
  reps = evalRows(matrix(thetaHat, nReps, length(pNm), byrow = TRUE, dimnames = list(NULL, pNm)))
  nSim = nSim + nReps
  gr = c(lo = unname(quantile(reps, qLo)), hi = unname(quantile(reps, qHi)))
  message(sprintf("Pilot done: good region [%.4f, %.4f] (median %.4f) from %d simulations",
                  gr[["lo"]], gr[["hi"]], median(reps), nSim))
  csvD = file.path(oUtDir, "res", "csv"); dir.create(csvD, recursive = TRUE, showWarnings = FALSE)
  write.csv(data.frame(lo = gr[["lo"]], hi = gr[["hi"]], median = median(reps), q_lo = qLo,
                       q_hi = qHi, n_sims = nSim, t(thetaHat)),
            file.path(csvD, "pilot_good_region.csv"), row.names = FALSE, quote = FALSE)
  write.csv(data.frame(M, score = s, runs = repsScore),
            file.path(csvD, "pilot_points.csv"), row.names = FALSE, quote = FALSE)
  RNGkind("default"); set.seed(sEed)          # the fit's own random stream
  gr
}
## Order: NFDS_GOOD_REGION="lo,hi"; an earlier pilot's res/csv/pilot_good_region.csv
## in this output folder (resubmitted job, or a fit after a PILOT=region job);
## otherwise a new pilot.  PILOT=region runs only the pilot and stops.
grFile = file.path(oUtDir, "res", "csv", "pilot_good_region.csv")
goodRegion = if(nzchar(Sys.getenv("NFDS_GOOD_REGION"))){
  v = as.numeric(strsplit(Sys.getenv("NFDS_GOOD_REGION"), ",")[[1]])
  stopifnot(length(v) == 2, v[1] <= v[2])
  message("Good region from NFDS_GOOD_REGION: [", v[1], ", ", v[2], "]")
  c(lo = v[1], hi = v[2])
} else if(file.exists(grFile)){
  v = read.csv(grFile)
  message("Good region from ", grFile, ": [", v$lo, ", ", v$hi, "]")
  c(lo = v$lo[1], hi = v$hi[1])
} else pilot_good_region()
if(Sys.getenv("PILOT") == "region") quit(save = "no")

##### ABC-SMC fitting #####
## BRREWABC::abcsmc() is called ONCE PER GENERATION and resumed from the
## previous generations (its previous_gens / previous_epsilons arguments), so
## the threshold can be controlled: BRREWABC's next epsilon is the 90 %
## quantile of the last generation's distances; as soon as that is <= the
## good region's upper edge, it is clamped into [lo, hi] and ONE final
## generation runs with it (= v2_julia run_abc_smc with good_region).
## Clamping works by handing abcsmc() a copy of the last generation whose
## dist1 values all equal the clamped epsilon (its 90 % quantile is then
## exactly that value; dist1 is used for nothing else); the true distances
## are restored in the outputs afterwards.  BRREWABC's own stops (acceptance
## rate < 0.1 %, > 100 000 attempts) still apply; epsilon unchanged twice
## also stops, as in BRREWABC.  A fit that stops before reaching the good
## region writes res/csv/GOOD_REGION_NOT_REACHED.txt.
nPart = as.integer(Sys.getenv("NFDS_N_PARTICLES", unset = "500"))   # particles per generation
runGen = function(maxGen, prevGens = NA, prevEps = NA){
  ensure_tmp(quiet = TRUE)
  abcsmc(
    model_list             = list(nfds = nfds_jsd),
    prior_dist             = prior_dist,
    ss_obs                 = mIg0,
    nb_threshold           = 1,
    nb_acc_prtcl_per_gen   = nPart,
    max_number_of_gen      = maxGen,
    new_threshold_quantile = .9,
    distance_threshold_min = 0,         # stopping is decided below (good region)
    acceptance_rate_min    = .001,
    experiment_folderpath  = oUtDir,
    max_concurrent_jobs    = nCPU,
    use_lhs_for_first_iter = TRUE,
    previous_gens          = prevGens,
    previous_epsilons      = prevEps,
    verbose                = TRUE,
    progressbar            = FALSE)
}
maxGenAll = 1000
## RESUME (2026-12-08): a farm job can hit its queue's time limit long before
## the fit ends.  If this folder already holds generations, carry on from
## them (resubmit the same seed); a fit that already ended inside the good
## region goes straight to the export.
accFile = file.path(oUtDir, "res", "csv", "all_accepted_particles.csv")
thrFile = file.path(oUtDir, "res", "csv", "thresholds.csv")
reached = FALSE; finalGen = FALSE; lastEps = Inf; stale = 0
if(file.exists(accFile)){
  res = list(particles  = read.csv(accFile),
             thresholds = if(file.exists(thrFile)) read.csv(thrFile)
                          else data.frame(gen = integer(0), dist1 = numeric(0),
                                          acceptance_rate = numeric(0)))
  message("Resuming from generation ", max(res$particles$gen))
  tE = res$thresholds$dist1
  if(length(tE) && max(res$particles$gen) > 1 &&
     tail(tE, 1) >= goodRegion[["lo"]] && tail(tE, 1) <= goodRegion[["hi"]]){
    finalGen = TRUE                               # already finished inside the good region
    message("This fit already ended inside the good region.")
  }
  set.seed(sEed + max(res$particles$gen))
} else res = runGen(1)                            # generation 1 (Latin hypercube)
repeat{
  gCur    = max(res$particles$gen)
  if(finalGen){ reached = TRUE; message("Final generation run inside the good region; the fit stops."); break }
  if(gCur >= maxGenAll || is.null(res$particles$dist1)) break
  nxt  = unname(quantile(res$particles$dist1[res$particles$gen == gCur], .9))
  prev = res$particles
  if(nxt <= goodRegion[["hi"]]){
    nxt = min(max(nxt, goodRegion[["lo"]]), goodRegion[["hi"]]); finalGen = TRUE
    prev$dist1[prev$gen == gCur] = nxt               # makes BRREWABC use exactly nxt
  }
  if(isTRUE(nxt == lastEps)){ stale = stale + 1; if(stale >= 2) break }
  lastEps = nxt
  new = runGen(gCur + 1, prev, res$thresholds)
  if(max(new$particles$gen) <= gCur) break           # generation abandoned by BRREWABC
  new$particles$dist1[new$particles$gen == gCur] = res$particles$dist1[res$particles$gen == gCur]
  res = new
}
csvD = file.path(oUtDir, "res", "csv")
write.csv(res$particles, file.path(csvD, "all_accepted_particles.csv"), row.names = FALSE, quote = FALSE)
if(!reached){
  msg = sprintf(paste("WARNING: the fit stopped before epsilon entered the good region [%.4f, %.4f].",
                      "Do not use this posterior; see README section 5."),
                goodRegion[["lo"]], goodRegion[["hi"]])
  message(msg); writeLines(msg, file.path(csvD, "GOOD_REGION_NOT_REACHED.txt"))
}

##### Export: re-run each posterior particle to obtain full genotype and host state #####
pOst = res$particles[res$particles$gen == max(res$particles$gen), ]
oUt  = vector("list", nrow(pOst))

for(p in seq_len(nrow(pOst))){
  sP = sEed + p; set.seed(sP)

  ## Assemble per-vaccine vector
  vS = vapply(seq_len(nVac), function(v) pOst[[paste0("vSelected", v)]][p], 0)

  ## Assemble heterogeneous migration matrix
  mW = matrix(0, nD, nD)
  for(d1 in seq_len(nD)) for(d2 in seq_len(nD))
    if(d1 != d2) mW[d1, d2] = pOst[[paste0("mWithin_", d1, "_", d2)]][p]

  r = m.nfds(pOst$propStrong[p], pOst$fSelected[p], pOst$wSelected[p], vS,
             pOst$migration[p], mW,
             pOst$x_m[p], pOst$lambdaC_q[p],
             keepGenotypes = TRUE)
  if(is.null(r)){ next }   # accepted particle may fail under a different seed

  gT = r$genotypes; gT$particle = p; gT$seed = sP
  colnames(r$demeCount) = paste0("n_", dLev)
  gT = cbind(gT, as.data.frame(r$demeCount))
  oUt[[p]] = gT

  ## (i) Genotype table + deme counts + history summary + parameters
  saveRDS(list(G          = r$G,
               genotypes  = gT,
               demeCount  = r$demeCount,
               hHistStats = r$hHistStats,
               blocked    = r$blocked,          # bursts blocked by strain ceilings, per month
               par        = cbind(pOst[p, , drop = FALSE],
                                  ## coInf is recorded although it is not fitted,
                                  ## so the table states the value actually used
                                  coInf   = COINF_FIXED,
                                  lambdaC = nfds_lambda_c(pOst$lambdaC_q[p]))),
          file.path(oUtDir, paste0("nfdsG_", sP, ".rds")))

  ## (ii) Host state snapshot (one row per bacterium at the final generation)
  saveRDS(r$hostState,
          file.path(oUtDir, paste0("nfdsHostState_", sP, ".rds")))

  ## (iii) Infection/colonisation history (cleared episodes during the simulation)
  saveRDS(r$hHist,
          file.path(oUtDir, paste0("nfdsHHist_", sP, ".rds")))
};rm(p)

write.csv(do.call(rbind, oUt),
          file.path(oUtDir, paste0("nfdsGenotypes_", gsub(" ", "-", date()),
                                   "_", sEed, ".csv")),
          row.names = FALSE, quote = FALSE)

