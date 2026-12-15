#!/bin/env Rscript
# author: ph-u
# script: smc_coda.r
# desc: coda package MC chain test (v2 output)
# in: Rscript smc_coda.r <date folder in ../data> [version: v2_julia (default) | v2_r]
#     expects files named run_<version>_<seed>-all_accepted_particles.csv
# out: diagnostic tests; ../res/mcChainAnalysis_<version>_<date>.png
# arg: 2
# date: 20260925, 20261215 (v2 output)

argv = (commandArgs(T))
dAte = argv[1]
vEr  = ifelse(length(argv) < 2, "v2_julia", argv[2])

library(coda)
ff <- list.files(paste0("../data/",dAte), pattern = paste0("^run_", vEr, "_[0-9]+-all_"), full.names = T)
stopifnot(length(ff) > 0)
## Fitted parameters = every column except the BRREWABC bookkeeping ones
pr <- setdiff(colnames(read.csv(ff[1], nrows = 1)), c("gen", "model", "pWeight", "dist1"))

mc <- mcmc.list(lapply(ff, function(f) {
  z <- read.csv(f)
  z <- z[z$gen == max(z$gen), ]     # posterior = last SMC generation (README section 6)
  mcmc(as.matrix(z[, pr]))          # one "chain" = one seed's final particles
}))

print(gelman.diag(mc, autoburnin = FALSE, multivariate = FALSE))

print(summary(mc))                 # per-parameter quantiles; SE column is unreliable (assumes a chain)

## Panel height grows with the number of parameters (v2: 7 + migration matrix + vaccines)
png(paste0("../res/mcChainAnalysis_",vEr,"_",dAte,".png"), width = 1500, height = 400 * ceiling(length(pr)/2), res = 300)
par(mfrow = c(ceiling(length(pr)/2), 2), mar = c(5,3,3,0)+.1)  # all densities on one page
plot(mc, trace = FALSE, auto.layout = FALSE)   # densities only -- trace plots are meaningless for particles
invisible(dev.off())

print(crosscorr(mc))               # the propStrong/wSelected correlation, properly across seeds
print(HPDinterval(mc, prob = 0.95))

print(effectiveSize(mc))     # assumes autocorrelation; particles are independent
print(autocorr.diag(mc))     # same
print(raftery.diag(mc))      # quantile accuracy for a chain
print(heidel.diag(mc))       # stationarity of a time series
print(geweke.diag(mc))       # compares chain segments -- generations aren't segments
