## nicu-cv.R -- ONE array element of the cross-validated bandwidth sweep.
## =============================================================================
## Each (epsilon, variable, bandwidth CHUNK) cell is one LSF array element, so the
## grid is swept in parallel rather than serially.
##
## Why this is safe: cv() freezes the RNG state on entry to its bandwidth loop
## and restores it at the top of every iteration (paired=TRUE), so every element
## sees the same sample split, the same nuisance fits AND the same estimator
## stream at every h -- only h differs.  A multi-h cv() call therefore gives the
## same risks as separate per-h calls, and how the grid is partitioned across
## elements has no effect on the result.
##
## That is what makes a wide grid affordable.  The three SuperLearner nuisance
## fits per split dominate the cost and are paid once per CHUNK, not once per
## bandwidth: NICU_HCHUNKS is a pure scheduling knob, traded against the queue's
## slot cap.  One part file is still written per bandwidth, so combine-cv.R is
## unchanged.
##
## Config: NICU_METHOD (lp|smooth) from the submit script.
##   LSB_JOBINDEX runs 1..NICU_CV_N = 2 (epsilon) x 2 (y, a) x NICU_HCHUNKS.
## =============================================================================
t0 <- Sys.time()
source("applications/nicu/estimation/common.R")
cfg <- nicu_cfg()

stopifnot(cfg$method %in% c("lp", "smooth"))
i  <- cfg$idx
nk <- NICU_HCHUNKS
if (i < 1L || i > NICU_CV_N)
  stop("LSB_JOBINDEX ", i, " out of range 1..", NICU_CV_N,
       " (2 epsilon x 2 variables x ", nk, " bandwidth chunks)")
eps <- NICU_EPS_GRID[1 + (i - 1) %/% (2 * nk)]
vr  <- c("y", "a")[1 + ((i - 1) %/% nk) %% 2]
hs  <- NICU_H_CHUNKS[[1 + (i - 1) %% nk]]

## epsilon must be set BEFORE applications/nicu/functions/utils.R is sourced -- it is read there.
Sys.setenv(NICU_EPS = format(eps, scientific = FALSE))
suppressPackageStartupMessages({
  library(mvtnorm); library(ranger); library(SuperLearner)
  library(lokern);  library(KernSmooth); library(numDeriv)
})
source(liv_path("applications", "nicu", "functions", "utils.R"))

nicu_banner(cfg, sprintf("cv  method=%s  eps=%g  var=%s  hs=%s  [array %d of %d]",
                         cfg$method, eps, vr, paste(hs, collapse = ","), i, NICU_CV_N))

d <- prep_nicu(cfg)
set.seed(cfg$seed)
outcome <- if (vr == "y") d$y else d$a

res <- cv(outcome, d$z, d$x, hs = hs, method = cfg$method, family.y = "binomial")
print(data.frame(h = res$hs, risk = res$risks), row.names = FALSE)

## One part file per bandwidth, exactly as when every h had its own element.
si <- utils::capture.output(sessionInfo())
for (j in seq_along(hs)) {
  f <- file.path(cfg$partdir,
                 sprintf("cv-%s-%s-%s-h%s.rds", cfg$method, vr, eps_tag(eps), h_tag(hs[j])))
  saveRDS(list(method = cfg$method, eps = eps, var = vr, h = hs[j], risk = res$risks[j],
               n = d$n, nsub = cfg$nsub, seed = cfg$seed, sessioninfo = si), f)
  cat(sprintf("        -> %s\n", f))
}
nicu_done(t0, sprintf("%d part file(s) in %s", length(hs), cfg$partdir))

