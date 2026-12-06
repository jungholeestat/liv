## nicu-est.R -- ONE array element of the LIV estimation step.
## =============================================================================
## npliv_lp / npliv_smooth are each just TWO independent estimator calls -- a
## numerator on the outcome y and a denominator on the treatment a -- combined
## only at the very end.  Running them as separate array elements halves both
## wall clock and peak memory; combine-est.R does the (cheap) ratio and the
## influence-function standard errors.
##
## Config: NICU_METHOD (lp|smooth) from the submit script.
##   lp      LSB_JOBINDEX 1..4 -> eps(2) x part(numer, denom), at h = NICU_H_LP
##   smooth  LSB_JOBINDEX 1..4 -> eps(2) x part(numer, denom), at h1 = 7, h2 = 6
##
## Both bandwidths are fixed rather than cross-validated; see common.R.
##
## The numerator and denominator each start from NICU_SEED, so neither depends on
## the order in which they are run.
## =============================================================================
t0 <- Sys.time()
source("applications/nicu/estimation/common.R")
cfg <- nicu_cfg()
stopifnot(cfg$method %in% c("lp", "smooth"))
i <- cfg$idx

if (i < 1L || i > 4L)
  stop("LSB_JOBINDEX ", i, " out of range 1..4 for method=", cfg$method)
eps  <- NICU_EPS_GRID[1 + (i - 1) %/% 2]
part <- c("numer", "denom")[1 + (i - 1) %% 2]

Sys.setenv(NICU_EPS = format(eps, scientific = FALSE))
suppressPackageStartupMessages({
  library(mvtnorm); library(ranger); library(SuperLearner)
  library(lokern);  library(KernSmooth); library(numDeriv)
})
source(liv_path("utils", "utils.R"))
use_liv_utils("application")

nicu_banner(cfg, sprintf("est method=%s  eps=%g  part=%s  [array %d of 4]",
                         cfg$method, eps, part, i))

d <- prep_nicu(cfg)
set.seed(cfg$seed)

## ---- evaluation points ------------------------------------------------------
if (cfg$method == "lp") {
  ## 100 points sampled from the trimmed support, drawn identically in every
  ## array element because the seed was just set.
  z.out <- sort(sample(d$z.out, min(100, length(d$z.out))))
} else {
  z.out <- d$z.out                       # the full trimmed support
}
cat(sprintf("        |z.out| = %d   range [%.2f, %.2f]\n",
            length(z.out), min(z.out), max(z.out)))

## ---- bandwidths -------------------------------------------------------------
tag <- eps_tag(eps)
hh <- if (cfg$method == "lp") { c(numer = NICU_H_LP, denom = NICU_H_LP)
      } else                   { c(numer = 7,         denom = 6) }
cat(sprintf("        bandwidths: numer h1=%g  denom h2=%g\n", hh["numer"], hh["denom"]))

## ---- the one estimator call this element is responsible for -----------------
outcome <- if (part == "numer") d$y else d$a
h       <- unname(hh[part])
res <- if (cfg$method == "lp") {
  dctseff(outcome, d$z, d$x, a.out = z.out, h, family = "binomial", ifs = TRUE)
} else {
  smooth_est(outcome, d$z, d$x, a.out = z.out, h, family = "binomial", ifs = TRUE)
}

cat(sprintf("        est: %d points, %d NA;  ifs: %d x %d, %d NA\n",
            length(res$est), sum(is.na(res$est)),
            nrow(res$ifs), ncol(res$ifs), sum(is.na(res$ifs))))

f <- file.path(cfg$partdir, sprintf("est-%s-%s-%s.rds", cfg$method, tag, part))
saveRDS(list(method = cfg$method, eps = eps, part = part, h = h,
             z.out = z.out, est = res$est, ifs = res$ifs, n = d$n,
             nsub = cfg$nsub, seed = cfg$seed), f, compress = FALSE)
nicu_done(t0, f)

