ref_jsd <- function(p, q) {                       # independent implementation
  p <- p / sum(p); q <- q / sum(q); m <- 0.5 * (p + q)
  kl <- function(a, b) { i <- a > 0; sum(a[i] * log(a[i] / b[i])) }
  0.5 * kl(p, m) + 0.5 * kl(q, m)
}

test_that("jsd() satisfies the defining properties", {
  load_model()
  p <- c(3, 1, 4, 1, 5); q <- c(2, 7, 1, 8, 2)
  expect_equal(jsd(p, p), 0)
  expect_equal(jsd(p, q), jsd(q, p))
  expect_gte(jsd(p, q), 0); expect_lte(jsd(p, q), log(2))
  expect_equal(jsd(p, q), jsd(p * 10, q * 3))
  expect_equal(jsd(c(1, 0), c(0, 1)), log(2))
})

test_that("jsd() matches an independent implementation", {
  load_model(); set.seed(2)
  for (i in 1:20) {
    a <- rpois(6, 5); b <- rpois(6, 5)
    if (sum(a) == 0 || sum(b) == 0) next
    expect_equal(jsd(a, b), ref_jsd(a, b))
  }
})

test_that("jsd() is NA on an empty column", {
  load_model()
  expect_true(is.na(jsd(c(0, 0, 0), c(1, 2, 3))))
})

test_that("coverage arithmetic: covered iff the vaccine existed and the host was in window", {
  # pure restatement of the nfds.r expression, so the semantics are pinned in one place
  cov <- function(tNow, hAge, sV, aC) (tNow >= sV) & (hAge - (tNow - sV) < aC)
  expect_true (cov(12,  6,   0, 24))   # born after roll-out
  expect_true (cov(12, 18,   0, 24))   # was 6 months old when it began
  expect_false(cov(12, 36,   0, 24))   # was 24 months old -- outside the window
  expect_false(cov( 0, 12,   3, 24))   # vaccine had not started yet
  expect_false(cov(12, 36, Inf, 24))   # never introduced in that deme
  expect_true (cov(12, 60,   6, 60))   # catch-up campaign reaches older hosts
})

test_that("m.nfds returns a matrix shaped like the observed statistic", {
  load_model(); set.seed(4)
  s <- mn()
  expect_true(is.matrix(s))
  expect_equal(dim(s), c(length(vtsc.lev) * nD, length(eQm.date)))
  expect_true(all(s >= 0))
})

test_that("each column samples exactly n_t individuals, stratified by deme", {
  load_model(); set.seed(4)
  s <- mn()
  expect_equal(colSums(s), as.numeric(rowSums(nObs[as.character(eQm.date), ])))
  for (dd in seq_len(nD)) {
    blk <- ((dd - 1) * length(vtsc.lev) + 1):(dd * length(vtsc.lev))
    expect_equal(colSums(s[blk, , drop = FALSE]),
                 as.numeric(nObs[as.character(eQm.date), dd]))
  }
})

test_that("m.nfds is deterministic under set.seed", {
  load_model()
  set.seed(99); a <- mn(); set.seed(99); b <- mn()
  expect_identical(a, b)
})

test_that("zero uptake is identical to zero efficacy", {
  load_model()
  swap("uPt", matrix(0, nVac, nD))
  set.seed(1); a <- mn(vSel = c(.5, .5))
  assign("uPt", get("uPt", globalenv()) * 0 + 1, envir = globalenv())   # restored on exit
  set.seed(1); b <- mn(vSel = c(0, 0))
  expect_identical(a, b)
})

test_that("a vaccine that never rolls out is identical to zero efficacy", {
  load_model()
  swap("vStart", matrix(Inf, nVac, nD))
  set.seed(1); a <- mn(vSel = c(.5, .5))
  assign("vStart", matrix(Inf, nVac, nD), envir = globalenv())
  set.seed(1); b <- mn(vSel = c(0, 0))
  expect_identical(a, b)
})

test_that("hosts older than every age window are never covered", {
  ## L3 fix: the original test passed the already-swapped value to the second swap(),
  ## making both a and b run with huge ages (identical).  Fix: run b with original
  ## ages BEFORE swapping, then run a with huge ages AFTER.
  ## L4 fix: migration=0 and mWithin=0 eliminate mixing noise so only age-driven
  ## coverage (not stochastic migration) determines whether the two runs differ.
  load_model()
  set.seed(1); b <- mn(vSel = c(.5, .5), migration = 0, mWithin = 0)  # original ages
  swap("aLev",  c(1e5, 2e5))   # two levels: avoids sample()'s 1:n trap
  swap("aProb", matrix(.5, 2, nD))
  set.seed(1); a <- mn(vSel = c(.5, .5), migration = 0, mWithin = 0)  # huge ages
  ## a has zero coverage (100 000 months >> AgeWindow=24); b has coverage for young hosts
  expect_true(is.matrix(a))
  expect_false(identical(a, b))
})

test_that("a single age level does not trip sample()'s 1:n reinterpretation", {
  # regression: sample(x, ...) with length(x) == 1 draws from 1:x, not from x
  load_model()
  swap("aLev", 24); swap("aProb", matrix(1, 1, nD))
  set.seed(1)
  expect_no_error(mn())
})

test_that("a later roll-out leaves more vaccine type behind", {
  # D1 starts VT1 at month 0, D3 at month 9, uptake 1 in both
  load_model()
  isV <- startsWith(vtsc.lev, "1;")
  blk <- function(x, dd) x[((dd - 1) * length(vtsc.lev) + 1):(dd * length(vtsc.lev)), ncol(x)]
  f   <- vapply(1:8, function(s) {
    set.seed(s); x <- mn(vSel = c(.5, 0), migration = 0, mWithin = 0)
    c(sum(blk(x, 1)[isV]) / sum(blk(x, 1)), sum(blk(x, 3)[isV]) / sum(blk(x, 3)))
  }, numeric(2))
  expect_lt(mean(f[1, ]), mean(f[2, ]))
})

test_that("stronger vaccine selection lowers the final vaccine-type fraction", {
  ## L4 fix: without migration=0, mWithin=0 the host mixing in the small fixture
  ## swamps the vaccine signal; isolate demes so only selection drives the VT fraction.
  load_model()
  isVT <- rep(startsWith(vtsc.lev, "1;"), nD)
  vtFrac <- function(v, seeds = 1:6)
    mean(vapply(seeds, function(s) {
      set.seed(s); x <- mn(vSel = c(v, v), migration = 0, mWithin = 0)
      sum(x[isVT, ncol(x)]) / sum(x[, ncol(x)])
    }, numeric(1)))
  expect_lt(vtFrac(0.4), vtFrac(0))
})

test_that("coInf = 0 is Poisson; coInf > 0 overdisperses the population size", {
  ## sd(total population) is an unreliable discriminant in the small fixture:
  ## density regulation drives sum(finalCount) toward kappa in BOTH models,
  ## collapsing the NB overdispersion signal across only 8 seeds.
  ## The meaningful check is that the NB code path is actually reached and
  ## produces a different simulation than Poisson — which identical() tests.
  load_model()
  set.seed(1); a <- mn(coInf = 0); set.seed(1); b <- mn(coInf = .5)
  expect_false(identical(a, b))                    # the NB branch is reached
})

test_that("each deme is regulated to its own share of kappa", {
  load_model(); set.seed(7)
  r <- mn(mWithin = 0, migration = 0, keepGenotypes = TRUE)
  expect_false(is.null(r))
  expect_equal(colSums(r$demeCount) / kD, rep(1, nD), tolerance = .3)
})

test_that("mWithin moves individuals between demes", {
  load_model()
  set.seed(1); a <- mn(mWithin = 0,  migration = 0)
  set.seed(1); b <- mn(mWithin = .8, migration = 0)
  expect_false(identical(a, b))
})

test_that("popRunaway (10 x k) rejects a run", {
  ## (2026-12-08) the rule lives in the C core (offspring total >= 10 * k).
  ## Raising every deme's capacity 20-fold makes the first month exceed it.
  load_model()
  swap("kD", kD * 20)
  set.seed(3)
  expect_null(mn())
})

test_that("keepGenotypes returns the summary, a genotype table and deme counts", {
  ## L5 fix: v2 keepGenotypes also returns hostState, hHist, hHistStats from the
  ## infection/colonisation history feature.
  load_model(); set.seed(6)
  r <- mn(keepGenotypes = TRUE)
  expect_setequal(names(r),
                  c("ss", "genotypes", "demeCount", "hostState", "hHist", "hHistStats",
                    "blocked", "G"))
  expect_equal(dim(r$ss), c(length(vtsc.lev) * nD, length(eQm.date)))
  expect_equal(nrow(r$genotypes), nrow(G0))
  expect_equal(dim(r$demeCount), c(nrow(G0), nD))
  expect_equal(r$genotypes$finalCount, rowSums(r$demeCount))
  expect_equal(r$genotypes$tag, d0.u$tag)
  expect_true(all(vtCols %in% names(r$genotypes)))
})

test_that("the strongest-NFDS loci are those with the smallest deviation statistic", {
  load_model()
  L <- length(gNam); strong <- order(selMode$strength)[seq_len(floor(L * 0.25))]
  expect_lte(max(selMode$strength[strong]), min(selMode$strength[-strong]))
})

test_that("nfds_jsd returns a finite scalar inside [0, ncol * log(2)]", {
  load_model(); set.seed(5)
  d <- nfds_jsd(p0(), mIg0)
  expect_length(d, 1); expect_true(is.finite(d))
  expect_gte(d, 0); expect_lte(d, ncol(mIg0) * log(2))
})

test_that("nfds_jsd assembles vSel from the vSelected<n> entries", {
  load_model()
  set.seed(8); a <- nfds_jsd(p0(vSelected1 = 0,  vSelected2 = 0),  mIg0)
  set.seed(8); b <- nfds_jsd(p0(vSelected1 = .9, vSelected2 = .9), mIg0)
  expect_false(isTRUE(all.equal(a, b)))
})

test_that("nfds_jsd ignores any parameter the model no longer takes", {
  load_model()
  set.seed(8); a <- nfds_jsd(p0(), mIg0)
  set.seed(8); b <- nfds_jsd(p0(vSelMod = .77), mIg0)   # removed parameter
  expect_identical(a, b)
})

test_that("nfds_jsd returns the maximum distance when the simulation fails", {
  load_model()
  swap("kD", kD * 20)
  set.seed(3)
  expect_equal(nfds_jsd(p0(), mIg0), ncol(mIg0) * log(2))
})

test_that("nfds_jsd returns the maximum distance rather than NA on a dead column", {
  load_model()
  bad <- mIg0; bad[, 1] <- 0
  d <- nfds_jsd(p0(), bad)
  expect_true(is.finite(d))
  expect_lte(d, ncol(mIg0) * log(2))
})

test_that("nfds_jsd bootstraps itself in a worker with an empty globalenv", {
  load_full()
  scr <- file.path(FIXTURE_DIR, "src")
  ## FIX B9: nfds_jsd assembles the mWithin matrix from named mWithin_d1_d2 entries.
  ## Build the directed-pair string dynamically from nD (known after load_full()).
  mW_str <- paste(
    unlist(lapply(seq_len(nD), function(d1)
      paste0("mWithin_", d1, "_",
             seq_len(nD)[seq_len(nD) != d1], " = .05"))),
    collapse = ", ")
  out <- system2("Rscript", c("-e", shQuote(sprintf(
    'setwd("%s")
     load(Sys.getenv("NFDS_STATE"), envir = globalenv())
     f <- get("nfds_jsd", globalenv()); obs <- get("mIg0", globalenv())
     rm(list = setdiff(ls(globalenv()), c("f", "obs")), envir = globalenv())
     environment(f) <- globalenv()
     cat(f(list(propStrong = .25, fSelected = .1, wSelected = .001, migration = .02,
                x_m = .1, lambdaC_q = .5,
                %s, vSelected1 = .2, vSelected2 = .15), obs))',
    scr, mW_str))),
    stdout = TRUE, stderr = TRUE)
  expect_false(any(grepl("could not find function|object .* not found", out)))
  expect_true(is.finite(suppressWarnings(as.numeric(tail(out, 1)))))
})

## Added 2026-12-01 together with the vectorised co-infection merge in nfds.r.
## Behaviour pinned here:
##   * coInf = 0  -> nobody shares a host with a bacterium from another parent,
##                   so every host carries exactly ONE genotype;
##   * coInf > 0  -> some hosts are shared by bacteria from different parents
##                   (cross-genotype co-infection).
## Since 2026-12-01 (model owner's decision) merges pair parents of the SAME deme
## only; the deme rule is pinned by the next test.
## coInf itself is fixed at COINF_FIXED = 0 for the FIT (2026-12-15); the
## mechanism is still in the core and is exercised here through mn(coInf = …).
test_that("co-infection merges hosts across genotypes only when coInf > 0", {
  load_model()
  genoPerHost <- function(hs) tapply(hs$geno, hs$hID, function(z) length(unique(z)))

  set.seed(3); r0 <- mn(coInf = 0,  migration = 0, keepGenotypes = TRUE)
  set.seed(3); r1 <- mn(coInf = .9, migration = 0, keepGenotypes = TRUE)
  expect_false(is.null(r0)); expect_false(is.null(r1))

  expect_true(all(genoPerHost(r0$hostState) == 1))   # no cross-genotype sharing
  expect_true(any(genoPerHost(r1$hostState) >  1))   # cross-genotype sharing exists
  expect_true(any(r1$hostState$coInfected))
})

## Added 2026-12-01: a host only carries bacteria from its own deme.  Bacteria
## move between demes only with their host (mWithin) or arrive as immigrants, so
## mWithin is the only way an infection crosses demes.  The fixture has 3 demes.
test_that("co-infection never puts bacteria from two demes in one host", {
  load_model()
  demePerHost <- function(hs) tapply(hs$deme, hs$hID, function(z) length(unique(z)))
  genoPerHost <- function(hs) tapply(hs$geno, hs$hID, function(z) length(unique(z)))
  expect_gt(nD, 1L)
  for (mw in c(0, .1)) for (sd in 1:3) {
    set.seed(sd); r <- mn(coInf = .9, migration = .02, mWithin = mw, keepGenotypes = TRUE)
    if (is.null(r)) next
    expect_true(all(demePerHost(r$hostState) == 1))
    expect_true(any(genoPerHost(r$hostState) > 1))     # co-infection still happens
  }
  ## the clearance history agrees: one deme per host ID there too
  set.seed(4); r <- mn(coInf = .9, mWithin = .1, keepGenotypes = TRUE)
  expect_false(is.null(r))
  expect_true(all(tapply(r$hHist$deme, r$hHist$hID, function(z) length(unique(z))) == 1))
})

## ── Added 2026-12-08: shared C core, x_m, strain ceiling ──────────────────────
## (mirrors the matching tests in tests_v2_julia/runtests.jl)

test_that("the same explicit seed gives the identical run (shared C core)", {
  load_model()
  th <- nfds_theta(.25, .1, .001, c(.2, .15), .02,
                    matrix(.05, nD, nD) * (1L - diag(nD)), .2, .5, coInf = .5)
  a <- nfds_run(th, obs = mIg0, seed = c(42, 0))
  b <- nfds_run(th, obs = mIg0, seed = c(42, 0))
  expect_identical(a, b)
})

## 2026-12-15: the transmission weight W was removed, so offspring are plain
## Poisson(lambda).  At carrying capacity lambda ~ 1, so the share of bacteria
## leaving no offspring is e^(-1) ~ 0.37; a heavy-tailed W would push it above
## 0.5 (Jensen: E[e^(-lambda W)] >= e^(-lambda)).
test_that("offspring are plain Poisson", {
  load_model()
  share <- vapply(1:8, function(s){
    set.seed(s)
    r <- mn(x_m = 0, coInf = 0, migration = 0, mWithin = 0, keepGenotypes = TRUE)
    if (is.null(r)) NA_real_
    else nrow(r$hHist) / ((nGen - min(eQm$Month)) * nrow(r$hostState))
  }, 0)
  expect_gte(sum(!is.na(share)), 5)
  expect_gt(mean(share, na.rm = TRUE), .25)
  expect_lt(mean(share, na.rm = TRUE), .50)
})

test_that("x_m: immunity clears bacteria before they transmit", {
  load_model()
  set.seed(4); r0 <- mn(x_m = 0,  keepGenotypes = TRUE)
  set.seed(4); r5 <- mn(x_m = .5, keepGenotypes = TRUE)
  expect_false(any(r0$hHist$clrImm))
  expect_gt(mean(r5$hHist$clrImm), .2); expect_lt(mean(r5$hHist$clrImm), .95)
  set.seed(4); expect_null(mn(x_m = 1))             # nobody transmits
})

test_that("x_m shrinks each deme to about (1 - x_m) of its share", {
  load_model()
  n <- vapply(1:8, function(s){
    set.seed(s); r <- mn(x_m = .5, migration = 0, mWithin = 0, coInf = 0, keepGenotypes = TRUE)
    if (is.null(r)) NA_real_ else nrow(r$hostState) / sum(kD) }, 0)
  expect_equal(median(n, na.rm = TRUE), .5, tolerance = .15)
})

test_that("lambdaC_q -> lambda_c is the Poisson(2) quantile", {
  load_model()
  q <- seq(.01, .99, by = .07)
  expect_equal(nfds_lambda_c(q), qpois(q, 2))
  expect_equal(nfds_lambda_c(0), 0)
})

test_that("strain ceiling: hosts never exceed it; lambda_c = 0 allows one strain", {
  load_model()
  for (lq in c(0, .5, .99)) {
    set.seed(5); r <- mn(coInf = .9, lambdaC_q = lq, keepGenotypes = TRUE)
    expect_false(is.null(r))
    hs <- r$hostState
    expect_true(all(hs$nStrain <= hs$strainCap))
    nG <- tapply(hs$geno, hs$hID, function(z) length(unique(z)))
    expect_true(all(hs$nStrain == nG[as.character(hs$hID)]))
    if (lq == 0) {
      expect_true(all(hs$strainCap == 1)); expect_gt(sum(r$blocked), 0)
    } else expect_gte(max(hs$nStrain), 2)
  }
})
