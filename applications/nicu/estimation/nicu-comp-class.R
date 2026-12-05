## nicu-comp-class.R -- ONE array element of the maximal-complier-class step.
## =============================================================================
## comp_class() is two independent drc() calls (numerator on the outcome y,
## denominator on the treatment a) evaluated at the two boundary points of the
## trimmed instrument support.  Split into separate array elements; combined by
## combine-comp-class.R.
##
## NOTE the treatment coding here differs from every other script: a is
## high.level.NICU.overall (NOT negated) and the data are sorted by z, which is
## what prep_nicu(a_positive = TRUE, sort_z = TRUE) does.
##
## LSB_JOBINDEX 1..4 -> eps(2) x part(numer = y, denom = a)
## =============================================================================
t0 <- Sys.time()
source("applications/nicu/estimation/common.R")
cfg <- nicu_cfg()
i <- cfg$idx
if (i < 1L || i > NICU_CC_N) stop("LSB_JOBINDEX ", i, " out of range 1..", NICU_CC_N)
eps  <- NICU_EPS_GRID[1 + (i - 1) %/% 2]
part <- c("numer", "denom")[1 + (i - 1) %% 2]

Sys.setenv(NICU_EPS = format(eps, scientific = FALSE))
suppressPackageStartupMessages({
  library(foreign); library(mvtnorm); library(ranger); library(SuperLearner)
  library(lokern);  library(KernSmooth); library(numDeriv)
})
source(liv_path("applications", "nicu", "functions", "complier-class-utils.R"))

nicu_banner(cfg, sprintf("comp-class  eps=%g  part=%s  [array %d of 4]", eps, part, i))

d <- prep_nicu(cfg, a_positive = TRUE, sort_z = TRUE)
set.seed(cfg$seed)

z.eval <- c(min(d$z.out), max(d$z.out))
cat(sprintf("        z.eval = (%.2f, %.2f)\n", z.eval[1], z.eval[2]))

outcome <- if (part == "numer") d$y else d$a
res <- drc(outcome, d$z, d$x, a.out = z.eval, family = "binomial", ifs = TRUE)

cat(sprintf("        est = (%.6f, %.6f);  ifs %d x %d, %d NA\n",
            res$est[1], res$est[2], nrow(res$ifs), ncol(res$ifs), sum(is.na(res$ifs))))

f <- file.path(cfg$partdir, sprintf("cc-%s-%s.rds", eps_tag(eps), part))
saveRDS(list(eps = eps, part = part, z.eval = z.eval, est = res$est, ifs = res$ifs,
             n = d$n, nsub = cfg$nsub, seed = cfg$seed), f, compress = FALSE)
nicu_done(t0, f)

