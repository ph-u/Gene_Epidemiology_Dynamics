#!/bin/env Rscript
# author: ph-u
# script: dyRecap.r
# desc: Plot check if dynamics recap published dynamics (v2 posterior vs 2017 estimates)
# in: Rscript dyRecap.r <date folder in ../data> [version: v2_julia (default) | v2_r]
#     expects files named run_<version>_<seed>-all_accepted_particles.csv
# out: ../res/dyRecap--parHist_<version>_<date>.jpeg
# arg: 2
# date: 20260901, 20261215 (v2 output)

argv = (commandArgs(T))
dAte = argv[1]
vEr  = ifelse(length(argv) < 2, "v2_julia", argv[2])

##### env #####
source("colour.r")
f.in = list.files(paste0("../data/",dAte), pattern = paste0("^run_", vEr, "_[0-9]+-all_"), full.names = T)
stopifnot(length(f.in) > 0)
sEed = as.numeric(sub("^run_.*_([0-9]+)-.*$", "\\1", basename(f.in)))  # seed = number before the "-"
for(i in seq_len(length(f.in))){
  d0 = read.csv(f.in[i], header = T)
  d0$f.in = sEed[i]
  if(i>1){d.all = rbind(d.all, d0)}else{d.all = d0}
};rm(i, f.in, d0)
## Posterior = last generation of each seed's fit (v2 stops inside the good region; README section 6)
d.all$plot = d.all$gen == ave(d.all$gen, d.all$f.in, FUN = max)
pArams = setdiff(colnames(d.all), c("gen", "model", "pWeight", "dist1", "f.in", "plot"))

## Re-transformation from prior units to model units (same scaling as the C core, src_v2_r/nfds.r)
for(v in grep("^vSelected", pArams, value = T)) d.all[[v]] = d.all[[v]] * .5   # vaccine efficacy
for(v in grep("^mWithin_", pArams, value = T))  d.all[[v]] = d.all[[v]] * .1   # deme-to-deme migration
d.all$migration = d.all$migration * .2                                          # external immigration
## Strain ceiling: lambda_c = Poisson(mean 2) quantile of lambdaC_q (= src_v2_r nfds_lambda_c)
d.all$lambdaC_q = qpois(d.all$lambdaC_q, 2); colnames(d.all)[colnames(d.all) == "lambdaC_q"] = "lambdaC"
pArams[pArams == "lambdaC_q"] = "lambdaC"

##### Mark parameter values in paper #####
## Published value (solid) and its interval (dashed); names = v2 column holding that parameter.
## Parameters new in v2 (coInf, x_m, lambdaC, mWithin_*) have no published value.
tRuth = c(propStrong = 0.2483, fSelected = 0.1363, wSelected = 0.0023, vSelected1 = 0.0812, migration = 0.0044) # 2017 publication
t1 = c(propStrong = 0.1197, fSelected = 0.0213, wSelected = 0.0010, vSelected1 = 0.0491, migration = 0.0015)
t2 = c(propStrong = 0.5448, fSelected = 0.2113, wSelected = 0.0514, vSelected1 = 0.1254, migration = 0.0165)

jpeg(paste0("../res/dyRecap--parHist_",vEr,"_",dAte,".jpeg"), height = 400 * ceiling(length(pArams)/2), width = 1600, res = 300)
par(mfrow = c(ceiling(length(pArams)/2),2), mar = c(5,4,1,0)+.1)
for(i in pArams){
  ## x range covers the posterior and any published values; wSelected is zoomed to its small range
  xLim = if(i == "wSelected") c(0,.05) else range(d.all[[i]], tRuth[i], t1[i], t2[i], na.rm = T)
  ## One semi-transparent histogram per seed, overlaid
  for(i0 in seq_len(length(sEed))){
    hist(d.all[which(d.all$f.in==sEed[i0] & d.all$plot == T),i], xlim = xLim, breaks = 100, freq = T, xlab = i, main = "", border = NA, col = paste0(substr(cBp[i0],1,7),"33"), add = !(i0==1))
  };rm(i0)
  if(i %in% names(tRuth)){
    abline(v = tRuth[i], lwd = 2, col = "#ff00ffff")
    abline(v = c(t1[i], t2[i]), lwd = 2, lty = 2, col = "#ff00ffff")
  }
};rm(i, xLim)
invisible(dev.off())
