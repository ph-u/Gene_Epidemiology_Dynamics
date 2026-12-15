#!/bin/env Rscript
# author: ph-u
# script: convergenceCheck.r
# desc: check for SMC convergence (v2 output)
# in: Rscript convergenceCheck.r <date folder in ../data> [version: v2_julia (default) | v2_r]
#     expects files named run_<version>_<seed>-<file>.csv (as collected by resMigrate.sh)
# out: ../res/convergenceCheck--*_<version>_<date>.pdf
# arg: 2
# date: 20260909, 20261215 (v2 output)

argv = (commandArgs(T))
dAte = argv[1]
vEr  = ifelse(length(argv) < 2, "v2_julia", argv[2])

##### env #####
source("colour.r")
## One file per seed of the chosen model version
f.in0 = list.files(paste0("../data/",dAte), pattern = paste0("^run_", vEr, "_[0-9]+-thresholds"), full.names = T)
f.in1 = list.files(paste0("../data/",dAte), pattern = paste0("^run_", vEr, "_[0-9]+-all_"), full.names = T)
stopifnot(length(f.in1) > 0, length(f.in0) == length(f.in1))
sEed = as.numeric(sub("^run_.*_([0-9]+)-.*$", "\\1", basename(f.in1)))  # seed = number before the "-"
## A fit that stopped outside the good region must not be used (see README section 5.1)
bAd = list.files(paste0("../data/",dAte), pattern = paste0("^run_", vEr, "_[0-9]+-GOOD_REGION_NOT_REACHED"))
if(length(bAd)) warning("fits that did not reach the good region: ", paste(bAd, collapse = ", "))
for(i in seq_len(length(f.in0))){
  d0 = read.csv(f.in0[i], header = T)              # epsilon (dist1) per SMC generation
  d0$f.in = sEed[i]
  d0$drop = c(NA, -diff(d0$dist1))                 # absolute fall of epsilon between generations
  d0$dropRatio = c(NA, d0$drop[-1]/d0$dist1[-nrow(d0)])  # relative fall; ~0 = plateau
  d1 = read.csv(f.in1[i], header = T)              # all accepted particles, all generations
  ## Fitted parameters = every column except the BRREWABC bookkeeping ones
  ## (v2: 7 base parameters + directed deme migration mWithin_* + per-vaccine vSelected*)
  if(i==1){pArams = setdiff(colnames(d1), c("gen", "model", "pWeight", "dist1")); par.Nam = c("gen", paste0(rep(pArams, each = 2), ".", c("median", "sd")))}
  ## Per generation: median and sd of each parameter across particles
  d1.agg = as.data.frame(matrix(unlist(aggregate(d1[pArams], list(gen = d1$gen), function(v) c(med = median(v, na.rm = T), sd = sd(v)))), ncol = length(par.Nam)))
  colnames(d1.agg) = par.Nam
  d1$f.in = d1.agg$f.in = sEed[i]
  if(i>1){
    d0.all = rbind(d0.all, d0)
    d1.all = rbind(d1.all, d1)
    d1.allAgg = rbind(d1.allAgg, d1.agg)
  }else{
    d0.all = d0
    d1.all = d1
    d1.allAgg = d1.agg
  }
};rm(i, f.in0, d0, f.in1, d1, d1.agg)
oUt = paste0("_", vEr, "_", dAte)                  # output file suffix

##### Check plateau #####
## One line per seed: drop ratio of epsilon against SMC generation
d0 = reshape(d0.all[,c("gen","f.in","dropRatio")], direction = "wide", timevar = "f.in", idvar = "gen")
pdf(paste0("../res/convergenceCheck--dropRatio",oUt,".pdf"))
par(mar = c(4,4,0,0)+.1)
matplot(x = d0[,1], y = d0[,-1], type = "l", lty = 1, xlab = "SMC generation", ylab = "Data-simulation discrepancy drop ratio")
invisible(dev.off())

##### Posterior stability #####
## Median and sd of each parameter per generation, one line per seed
d1 = reshape(d1.allAgg, direction = "wide", timevar = "f.in", idvar = "gen")
pdf(paste0("../res/convergenceCheck--params",oUt,".pdf"), height = 1.4 * length(pArams))
par(mfrow = c(length(pArams),2), mar = c(4,4,1,0)+.1)  # one row per parameter: median | sd
for(i in seq_len(length(par.Nam)-1)){
  i0 = d1[,c(1,which(startsWith(colnames(d1), paste0(par.Nam[i+1], "."))))]
  matplot(x = i0[,1], y = i0[,-1], type = "l", lty = 1, xlab = "SMC generation", ylab = par.Nam[i+1])
};rm(i, i0)
invisible(dev.off())

##### Between-seed agreement #####
## Posterior = last generation of each seed's fit (README section 6)
d2 = do.call(rbind, lapply(split(d1.all, d1.all$f.in), function(z) z[z$gen == max(z$gen),]))
d2$seed = d2$f.in
pdf(paste0("../res/convergenceCheck--paramsLastAccept",oUt,".pdf"), height = 2.3 * ceiling(length(pArams)/2))
par(mfrow = c(ceiling(length(pArams)/2),2), mar = c(4,4,1,0)+.1)
for(i in seq_len(length(pArams))){
  boxplot(d2[,which(colnames(d2)==pArams[i])] ~ d2$seed, col = "#00000000", xlab = "Simulations", ylab = pArams[i], xaxt = "n")
};rm(i)
invisible(dev.off())

## Spread of the per-seed medians vs the average spread within a seed (want between << within)
sapply(pArams, function(p){
  m = tapply(d2[[p]], d2$seed, median)
  c(between_sd = sd(m), within_sd = mean(tapply(d2[[p]], d2$seed, sd)))
})

##### Effective sample size ##### aim: >10% of particle count
(sum(d2$pWeight)^2 / sum(d2$pWeight^2))/nrow(d2)

##### Recovery on synthetic data #####
## Per-seed 2.5 / 50 / 97.5 % quantiles of each parameter
sapply(pArams, function(p){
  c(p.025 = tapply(d2[[p]], d2$seed, quantile, probs = .025), p.500 = tapply(d2[[p]], d2$seed, quantile, probs = .5), p.975 = tapply(d2[[p]], d2$seed, quantile, probs = .975))
})
## Pairwise scatter of the final particles (all seeds): reveals correlated parameters
pdf(paste0("../res/convergenceCheck--paramsPairwiseLastAccept",oUt,".pdf"))
# plot(d1.all, col = "#00000022") # file size = 187.9 MB
plot(d2[,pArams], cex = .1)
invisible(dev.off())
