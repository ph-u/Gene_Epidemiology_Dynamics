#!/bin/env Rscript
# author: ph-u
# script: scMatchPlot.r
# desc: Visualizing sequence cluster distribution from NFDS model (v2): data vs posterior simulations
# in: Rscript scMatchPlot.r <date folder in ../data> [version: v2_julia (default) | v2_r] [max particles, default 1000]
#     expects files named run_<version>_<seed>-all_accepted_particles.csv
#     re-simulates with the v2 R front end (../src_v2_r) and the shared C core: ~2.5 s per
#     particle on the Massachusetts data, so run the full set on the farm, not locally.
# out: ../res/scMatchPlot--compare_<version>_<date>.jpeg
# arg: 3
# date: 20260903, 20261215 (v2 output)

args = (commandArgs(T))
dAte = ifelse(length(args)==0, "20260923" , args[1])
vEr  = ifelse(length(args) < 2, "v2_julia", args[2])
nMax = ifelse(length(args) < 3, 1000, as.numeric(args[3]))

##### env #####
source("colour.r")
f.in = list.files(paste0("../data/",dAte), pattern = paste0("^run_", vEr, "_[0-9]+-all_"), full.names = T)
stopifnot(length(f.in) > 0)
sEed = as.numeric(sub("^run_.*_([0-9]+)-.*$", "\\1", basename(f.in)))  # seed = number before the "-"
for(i in seq_len(length(f.in))){
  d0 = read.csv(f.in[i], header = T)
  d0 = d0[d0$gen == max(d0$gen),]                  # posterior = last SMC generation (README section 6)
  d0$f.in = sEed[i]
  if(i>1){parIn = rbind(parIn, d0)}else{parIn = d0}
};rm(i, f.in, d0)
parIn = parIn[order(parIn$dist1)[seq_len(min(nMax, nrow(parIn)))],]  # the nMax closest particles
## Load the v2 data set-up (genotypes, survey months, observed statistic mIg0) and m.nfds();
## setup.r reads its input paths relative to src_v2_r/
argv = c("../data/input.csv", 1)
pOri = getwd(); setwd("../src_v2_r/"); source("setup.r"); setwd(pOri); rm(pOri)

##### Simulation reconstruction #####
## Summary statistic = counts per (VT profile;SC class x deme) [rows] at each survey month [columns]
cLass = data.frame(deme = rep(dLev, each = length(vtsc.lev)), vtsc = rep(vtsc.lev, nD))
cLass$sc = sub("^.*;", "", cLass$vtsc)             # SC = last field of "VT1;...;VTn;SC"
cLass$vt = sub(";[^;]*$", "", cLass$vtsc)          # VT profile = all fields before it
## Proportions within each deme and survey month
toProp = function(m){ m = as.matrix(m); p = m; for(dd in dLev){ s = cLass$deme == dd; p[s,] = t(t(m[s,,drop = F])/colSums(m[s,,drop = F])) }; p }
cat(date(),": start model\n")
set.seed(20261005)
rEs = list()
for(i in seq_len(nrow(parIn))){
  cat(date(),":",i,"/",nrow(parIn),"(",round(i/nrow(parIn)*100,2),"% )       \r")
  ## v2 parameters: per-vaccine efficacies and the directed deme-to-deme migration matrix
  vS = vapply(seq_len(nVac), function(v) parIn[[paste0("vSelected", v)]][i], 0)
  mW = matrix(0, nD, nD)
  for(d1 in seq_len(nD)) for(d2 in seq_len(nD)) if(d1 != d2) mW[d1, d2] = parIn[[paste0("mWithin_", d1, "_", d2)]][i]
  ## Arguments after `migration` are passed BY NAME: m.nfds()'s argument ORDER
  ## differs between the fitted-coInf model and the fixed-coInf one
  ## (2026-12-15 diagnostic run), but the NAMES are the same in both, so this
  ## call works either way and needs no change when that run is reverted.
  ## coInf comes from the parameter table, which records the value the fit
  ## actually used (0 while coInf is fixed).
  sS = m.nfds(parIn$propStrong[i], parIn$fSelected[i], parIn$wSelected[i], vS, parIn$migration[i],
              mWithin = mW, x_m = parIn$x_m[i], lambdaC_q = parIn$lambdaC_q[i],
              coInf = parIn$coInf[i], meanStandardize = F)
  if(is.null(sS)) next                              # run failed (population died out / exploded)
  r.nfds = toProp(sS); colnames(r.nfds) = paste0("t", eQm.date)
  rEs[[i]] = cbind(rep = i, cLass, r.nfds)
};rm(i, r.nfds, sS, vS, mW);cat("\n")
rEs = do.call(rbind, rEs)

## Observed proportions on the same class grid (mIg0 from setup.r)
r.Data = toProp(mIg0); colnames(r.Data) = paste0("t", eQm.date)

##### Compare data & simulation #####
## 5 / 50 / 95 % quantiles of the simulated proportion per class and month, next to the data
pLt = do.call(rbind, lapply(seq_along(eQm.date), function(j){
  q = aggregate(rEs[[paste0("t", eQm.date[j])]], rEs[c("deme","vtsc","vt","sc")], quantile, probs = c(.05,.5,.95), na.rm = T)
  q = cbind(q[1:4], month = eQm.date[j], as.data.frame(q$x))
  colnames(q)[6:8] = c("p.05", "p.50", "p.95")
  q$real = r.Data[match(paste(q$deme, q$vtsc), paste(cLass$deme, cLass$vtsc)), j]
  q
}))
pLt$real[is.na(pLt$real)] = 0                      # empty data month in a deme -> 0

##### Plot #####
## One panel per deme x survey month; x = sequence cluster; symbol = VT profile
## black = data, coloured dot + bar = simulation median and 5-95 % range
vtLev = sort(unique(pLt$vt)); yMax = max(unlist(pLt[,c("p.95","real")]), na.rm = T)
pAn = unique(pLt[,c("deme","month")])
jpeg(paste0("../res/scMatchPlot--compare_",vEr,"_",dAte,".jpeg"), width = 6000, height = 1050 * nrow(pAn), res = 300)
par(mfrow = c(nrow(pAn),1), mar = c(5,4,3,0)+.1)
for(i in seq_len(nrow(pAn))){
  pLt.0 = pLt[pLt$deme==pAn$deme[i] & pLt$month==pAn$month[i],]; pLt.0 = pLt.0[order(as.numeric(pLt.0$sc)),]
  plot(x = seq_len(nrow(pLt.0)), y = pLt.0$real, col = "#000000ff", pch = match(pLt.0$vt, vtLev)+2, xaxt = "n", xlab = "Sequence Cluster", ylab = "Proportion", ylim = c(0, yMax), main = paste0("Deme ", pAn$deme[i], ", month ", pAn$month[i], "; black = data, colour = simulation"), cex = 2)
  segments(x0 = seq_len(nrow(pLt.0)), y0 = pLt.0$p.05, y1 = pLt.0$p.95, col = cBp[2])
  points(x = seq_len(nrow(pLt.0)), y = pLt.0$p.50, col = cBp[2], pch = 20)
  axis(1, at = seq_len(nrow(pLt.0)), labels = pLt.0$sc)
  legend("topright", legend = paste0("VT profile ", vtLev), pch = seq_along(vtLev)+2, bty = "n")
};rm(i, pLt.0)
invisible(dev.off())
