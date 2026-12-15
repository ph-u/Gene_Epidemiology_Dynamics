#!/usr/bin/env Rscript
# author: ph-u
# script: nfds.r
# desc: NFDS ABCSMC v2 -- individual-based simulation (R front end of the shared C core)
#
# ============================================================
# SINCE 2026-12-08 THE SIMULATION RUNS IN C
#   The monthly simulation loop lives in ONE C file shared with the Julia
#   model:  src_v2_c/nfds_core.c  (interface: nfds_core.h, R glue: nfds_r.c).
#   This file prepares the data in the layout the core expects
#   (nfds_core_data), loads the compiled library (nfds_lib), calls it, and
#   turns the results into R objects (m.nfds).  The same seed gives the same
#   result in R and in Julia.  Read nfds_core.c for the model itself; the
#   summary below is kept for orientation.
#
# VERSION 2 FEATURES
#
# METAPOPULATION
#   Bacteria live across nD demes (cities / study sites).
#   HETEROGENEOUS MIGRATION: mWithin is an nD x nD matrix.
#   mWithin[d1, d2] = probability per generation that a HOST
#   in deme d1 travels to deme d2.  All bacteria carried by
#   that host travel with them.
#
# MULTIPLE VACCINES
#   Each vaccine has its own efficacy (vSel, a vector) and its
#   own roll-out schedule (vStart, aCoh, uPt -- all nVac x nD).
#
# HOST AGE STRUCTURE
#   Every host gets an age drawn from its deme's observed age
#   distribution each month (hosts are new people every month,
#   because transmission moves bacteria into new hosts).
#   Vaccine coverage follows from age and roll-out -- not fitted.
#
# TRANSMISSION (2026-12-08)
#   Immunity clearance: each bacterium is cleared with probability
#   x_m before it transmits (fixed, the same for every strain/host).
#   A bacterium that is not cleared has Poisson(lambda) offspring.
#
# CO-INFECTION AND STRAIN CEILING (2026-12-08)
#   Each parent's offspring go together into one host.  With
#   probability coInf / (1 + coInf) they land in a host already
#   infected this month in the same deme.  coInf is NOT fitted: it
#   is FIXED at COINF_FIXED = 0 (user decision, 2026-12-15), so two
#   transmission bursts never share a host; hosts are still shared
#   through travelling hosts and immigrants.  Every host carries at
#   most C strains, C = 1 + floor(X), X ~ Exponential(mean lambda_c);
#   lambda_c ~ Poisson(2) prior (fitted through lambdaC_q ~ U(0,1)).
#   A new strain arriving at a full host is blocked and lost.
#   Sources for a small, host-specific number of co-colonising strains:
#     https://doi.org/10.1128/jcm.00157-11 ; https://doi.org/10.1038/s41564-022-01238-1
#
# INFECTION HISTORY (colonisation history)
#   Every host gets a unique ID (hID).  When an infection clears
#   (no onward transmission, or immunity), it is written into the
#   history book (hHist): host, bacterial type, deme, host age,
#   start and end month, bacteria sharing the host, and whether
#   immunity cleared it (clrImm).
# ============================================================
#
# in: source("nfds.r")
# out: NA
# arg: 0
# date: 20261215 (Pareto transmission removed),
#       20261208 (shared C core; x_m, strain ceiling),
#       20260919 (infection/colonisation history + heterogeneous mWithin matrix),
#       20260918 (age stratification, metapopulation, multi-vaccine), 20260820

##### Shared C core: locate, build if needed, load #####
## Where is src_v2_c?  In order: NFDS_C_SRC (the Docker image sets /src_c);
## ../src_v2_c next to the REAL location of this file (resolves symlinks, so
## the test fixture works); ../src_v2_c from the working directory.
nfds_c_src = function(){
  cand = c(Sys.getenv("NFDS_C_SRC"),
           if(file.exists("nfds.r")) file.path(dirname(normalizePath("nfds.r")), "..", "src_v2_c"),
           file.path(Sys.getenv("NFDS_SRC", unset = getwd()), "..", "src_v2_c"),
           file.path(getwd(), "..", "src_v2_c"))
  cand = cand[nzchar(cand)]
  hit  = cand[file.exists(file.path(cand, "nfds_core.c")) | file.exists(file.path(cand, "lib", "nfds_r.so"))]
  if(!length(hit)) stop("shared C core not found; set NFDS_C_SRC to the src_v2_c folder")
  normalizePath(hit[1])
}

## Load lib/nfds_r.so once per R process (each BRREWABC worker loads its own).
## (Helper names have no leading dot: model.r saves the workspace with ls(),
## which skips dot-names, and the workers need these functions.)
## Rebuilt with build.sh when missing or older than the C sources.
nfds_lib = function(){
  if(is.loaded("nfds_sim_R", PACKAGE = "nfds_r")) return(invisible(TRUE))
  dC  = nfds_c_src()
  lib = file.path(dC, "lib", "nfds_r.so")
  src = file.path(dC, c("nfds_core.c", "nfds_core.h", "nfds_r.c"))
  src = src[file.exists(src)]
  if(!file.exists(lib) || (length(src) && max(file.mtime(src)) > file.mtime(lib))){
    message("Building the C simulation core in ", dC, " ...")
    stopifnot(system2("bash", file.path(dC, "build.sh")) == 0)
  }
  dyn.load(lib)
  invisible(TRUE)
}

## The prepared data in the core's layout (see struct nfds_data in nfds_core.h):
## 0-based integer indices, double matrices (column-major, as R stores them).
## Built from the objects setup.r creates, on every call (a few ms, against
## seconds per simulation), so a changed global (e.g. in a test) is always used.
nfds_core_data = function(meanStandardize = FALSE){
  pct = as.numeric(g("percentage initial infected"))
  dbl = function(x){ x = as.matrix(x); storage.mode(x) = "double"; dimnames(x) = NULL; x }
  nT  = length(eQm.date)
  dat = list(
    eqm_dates = as.integer(eQm.date),
    nobs      = matrix(as.integer(nObs[as.character(eQm.date), , drop = FALSE]), nT, nD),
    G0        = dbl(G0),
    eqm_pre   = dbl(eqm.pre),
    sel_rank  = as.integer(order(selMode$strength) - 1L),
    VT        = dbl(VTmat),
    vstart    = dbl(vStart),
    a_coh     = dbl(aCoh),
    u_pt      = dbl(uPt),
    a_lev     = as.double(aLev),
    a_prob    = dbl(aProb),
    kD        = as.double(kD),
    n_init    = as.integer(pmax(1L, round(kD * pct / 100))),
    pre_off   = as.integer(c(0L, cumsum(lengths(tag.pre)))),
    pre_gen   = as.integer(unlist(tag.pre) - 1L),
    mP0       = dbl(mP0),
    dProp     = as.double(dProp),
    class_idx = as.integer(vtsc.idx - 1L),
    k         = as.double(k),
    nG = nrow(G0), nL = length(gNam), nD = as.integer(nD), nV = as.integer(nVac),
    nC = length(vtsc.lev), nA = length(aLev), nT = nT,
    t_min = as.integer(min(eQm$Month)), n_gen = as.integer(nGen),
    mean_std = as.integer(meanStandardize))
  for(nm in c("nG", "nL", "nC", "nA", "nT")) dat[[nm]] = as.integer(dat[[nm]])
  dat
}

## lambda_c = Poisson(mean 2) quantile of lambdaC_q (same function as the core).
nfds_lambda_c = function(q){ nfds_lib(); .Call("nfds_lambda_c_R", as.double(q), PACKAGE = "nfds_r") }

## One call into the core.  theta in PRIOR units, order of nfds_core.h.
## The core gets its own 64-bit seed from R's RNG, so set.seed() makes a run
## reproducible.  Returns list(code, ss, dist, rec).
nfds_run = function(theta, meanStandardize = FALSE, obs = NULL, eps = Inf, maxHist = 0L,
                     seed = floor(runif(2) * 2^32)){  # low and high 32-bit halves of the seed
  nfds_lib()
  .Call("nfds_sim_R", nfds_core_data(meanStandardize), as.double(theta), seed,
        if(is.null(obs)) NULL else { o = as.matrix(obs); storage.mode(o) = "double"; o },
        as.double(eps), as.integer(maxHist), PACKAGE = "nfds_r")
}

## Co-infection parameter: FIXED, not fitted (user decision, 2026-12-15).
## The C core still takes it as its 5th parameter, so the model code is
## unchanged; the front end simply always supplies this constant.  Pass an
## explicit coInf to nfds_theta()/m.nfds() to study the mechanism in tests.
COINF_FIXED = 0

## Parameter vector in the core's order from the R-level arguments.
nfds_theta = function(propStrong, fSelected, wSelected, vSel, migration, mWithin,
                       x_m, lambdaC_q, coInf = COINF_FIXED){
  stopifnot(is.matrix(mWithin), nrow(mWithin) == nD, ncol(mWithin) == nD,
            all(diag(mWithin) == 0), length(vSel) == nVac)
  mw = unlist(lapply(seq_len(nD), function(d1) mWithin[d1, seq_len(nD)[-d1]]))
  c(propStrong, fSelected, wSelected, migration, coInf, x_m, lambdaC_q, mw, vSel)
}

##### NFDS individual-based simulation #####
## Arguments are in PRIOR units (as fitted); the core rescales:
##   migration x 0.2, mWithin x 0.1, vSel x 0.5, lambda_c = qpois(lambdaC_q, 2).
## Returns the simulated statistic (keepGenotypes = FALSE), a list of tables
## (keepGenotypes = TRUE), or NULL when the run fails (a deme empties, the
## population dies out, or it reaches 10 x k).
m.nfds = function(propStrong, fSelected, wSelected, vSel, migration,
                  mWithin,              # mWithin: nD x nD matrix, zero diagonal
                  x_m, lambdaC_q, coInf = COINF_FIXED,
                  meanStandardize = FALSE, keepGenotypes = FALSE){
  th = nfds_theta(propStrong, fSelected, wSelected, vSel, migration, mWithin,
                   x_m, lambdaC_q, coInf)
  maxHist = 500L   # history rows kept per month (memory bound); increase if needed
  r  = nfds_run(th, meanStandardize, maxHist = if(keepGenotypes) maxHist else 0L)
  if(r$code != 1L) return(NULL)
  if(!keepGenotypes) return(r$ss)

  U  = nrow(G0);  x = r$rec
  ## === INFECTION HISTORY: cleared infections (history book) ===
  hHist = data.frame(hID = x$h_id, geno = x$h_geno, deme = x$h_deme, age = x$h_age,
                     tInf = x$h_tinf, tClr = x$h_tclr, nCoInf = x$h_ncoinf, clrImm = x$h_imm)
  ## === Snapshot of current hosts (final generation) ===
  hostState = data.frame(
    hID          = x$f_id,
    geno         = x$f_geno,
    tag          = tag0[x$f_geno],
    SC           = sc0[x$f_geno],
    deme         = x$f_deme,
    tInf         = x$f_tinf,
    duration_now = nGen - x$f_tinf,
    nCoInf       = x$f_ncoinf,
    coInfected   = x$f_ncoinf > 1L,
    nStrain      = x$f_nstr,
    strainCap    = x$f_cap)
  demeCount = vapply(seq_len(nD), function(dd) tabulate(x$f_geno[x$f_deme == dd], nbins = U),
                     numeric(U))
  list(ss         = r$ss,
       genotypes  = data.frame(row        = seq_len(U), tag = tag0, SC = sc0,
                               as.data.frame(VTmat),
                               finalCount = tabulate(x$f_geno, nbins = U)),
       demeCount  = demeCount,
       hostState  = hostState,
       hHist      = hHist,
       hHistStats = hist_stats(hHist),
       blocked    = x$blocked,          # bursts blocked by a strain ceiling, per month
       G          = G0)
}

##### Jensen-Shannon divergence (translated from functions.cpp) #####
## (The core computes the ABC distance itself with the same formula; this R
## version is kept for analysis and tests.)
jsd = function(p, q){
  p = p / sum(p); q = q / sum(q); m = (p + q) / 2; s = 0
  i = m > 0 & p > 0; s = s + 0.5 * sum(p[i] * log(p[i] / m[i]))
  i = m > 0 & q > 0; s = s + 0.5 * sum(q[i] * log(q[i] / m[i]))
  return(s)
}

##### Distance function for BRREWABC (called by each parallel worker) #####
nfds_jsd = function(x, ss_obs){
  ## Workers are fresh R processes -- globalenv() was not serialised.
  ## The bootstrap block restores all setup.r objects from the state file.
  if(!exists("m.nfds", envir = globalenv(), inherits = FALSE)){
    d  = Sys.getenv("NFDS_SRC", unset = getwd())
    ow = setwd(d); on.exit(setwd(ow), add = TRUE)
    sT = Sys.getenv("NFDS_STATE", unset = "../data/setupState.RData")
    if(file.exists(sT)) load(sT, envir = globalenv())
    else sys.source("setup.r", envir = globalenv())
  }
  ## Assemble per-vaccine vector from named parameters vSelected1, vSelected2, ...
  vSel = vapply(seq_len(nVac), function(v) x[[paste0("vSelected", v)]], 0)
  ## Assemble nD x nD migration matrix from named parameters mWithin_d1_d2
  mW = matrix(0, nD, nD)
  for(d1 in seq_len(nD)) for(d2 in seq_len(nD))
    if(d1 != d2) mW[d1, d2] = x[[paste0("mWithin_", d1, "_", d2)]]
  ## Verbose: print the full parameter vector to stdout before the simulation
  ## starts so it appears in the LSF .o file.  PID identifies which worker is
  ## reporting; timestamp lets you correlate with bjobs wall-clock time.
  ## flush() is mandatory: R workers run non-interactively and buffer stdout;
  ## without it output may be lost if the process is killed before it exits.
  cat(sprintf("[%s | PID %d] \xce\xb8: %s\n",
              format(Sys.time(), "%H:%M:%S"),
              Sys.getpid(),
              paste(names(x), sprintf("%.5f", as.numeric(x)),
                    sep = "=", collapse = "  ")))
  flush(stdout())

  ## The core computes the distance (sum over survey months of the JSD;
  ## nT * log(2) when the run fails or a month is non-finite) [= Julia abc_distance!].
  th = nfds_theta(x[["propStrong"]], x[["fSelected"]], x[["wSelected"]], vSel,
                   x[["migration"]], mW,
                   x[["x_m"]], x[["lambdaC_q"]])   # coInf: COINF_FIXED
  r = nfds_run(th, obs = ss_obs)
  return(r$dist)
}

