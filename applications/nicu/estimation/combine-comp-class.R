## combine-comp-class.R -- reproduce comp_class()'s 2x2 result matrix from the
## numerator/denominator parts.   Rscript combine-comp-class.R
##   [1,1] complier-class proportion   [1,2] effect within that class
##   [2,*] the corresponding standard errors
source("applications/nicu/estimation/common.R")
cfg <- nicu_cfg()

## Fail closed: a partial run must not look like a complete one to `set -e`, to a
## batch driver, or to a reader skimming a log.  Missing cells are still assembled
## around -- a partial result is better than none for diagnosis -- but the exit
## status says the run was incomplete.
.nicu_skipped <- 0L
.nicu_skip <- function(...) { .nicu_skipped <<- .nicu_skipped + 1L; cat(sprintf(...)) }


cc_one <- function(cfg, tag) {
  fs <- file.path(cfg$partdir, sprintf("cc-%s-%s.rds", tag, c("numer", "denom")))
  if (!all(file.exists(fs))) return(NULL)
  list(numer = readRDS(fs[1]), denom = readRDS(fs[2]))
}

## The headline epsilon is written under the plain filename applications/nicu/main/ loads.
out_sfx <- function(eps) if (isTRUE(all.equal(eps, NICU_EPS_MAIN))) "" else paste0("-", eps_tag(eps))

for (eps in NICU_EPS_GRID) {
  tag <- eps_tag(eps)
  got <- cc_one(cfg, tag)
  if (is.null(got)) {
    .nicu_skip("SKIP  comp-class eps=%g : parts missing\n", eps); next
  }
  numer <- got$numer; denom <- got$denom
  stopifnot(numer$n == denom$n, identical(numer$z.eval, denom$z.eval))
  n <- numer$n

  res <- matrix(NA_real_, nrow = 2, ncol = 2,
                dimnames = list(c("est", "sd"), c("proportion", "effect")))
  ifs1 <- c(numer$ifs[, 2] - numer$ifs[, 1])
  ifs2 <- c(denom$ifs[, 2] - denom$ifs[, 1])
  est1 <- numer$est[2] - numer$est[1]
  est2 <- denom$est[2] - denom$est[1]
  res[1, 1] <- est2
  res[2, 1] <- sd(ifs2)/sqrt(n)
  res[1, 2] <- est1/est2
  res[2, 2] <- sd(ifs1/est2 - ifs2*est1/(est2^2))/sqrt(n)

  res_complier <- res
  f <- file.path(cfg$outdir, sprintf("complier-class-out%s.RData", out_sfx(eps)))
  save(res_complier, file = f)

  cat(sprintf("\ncomplier class, eps = %g   (n = %d, z.eval = %.2f / %.2f)\n",
              eps, n, numer$z.eval[1], numer$z.eval[2]))
  print(round(res, 5))
  cat(sprintf("  class size  %.1f%%  (95%% CI %.1f to %.1f)\n",
              100*res[1,1], 100*(res[1,1] - 1.96*res[2,1]), 100*(res[1,1] + 1.96*res[2,1])))
  cat(sprintf("  effect      %.2f per 1,000 births  (95%% CI %.2f to %.2f)\n",
              1000*res[1,2], 1000*(res[1,2] - 1.96*res[2,2]), 1000*(res[1,2] + 1.96*res[2,2])))
  if (abs(res[1,1]) > 1)
    cat("  NOTE: |proportion| > 100% -- outside the valid range\n")
  cat(sprintf("  -> %s\n", f))
  rm(numer, denom, got); gc(FALSE)
}

if (.nicu_skipped > 0L) {
  cat(sprintf("\nINCOMPLETE -- %d cell%s could not be assembled. Outputs above cover only\nwhat was present; do not treat this run as finished.\n",
              .nicu_skipped, if (.nicu_skipped == 1L) "" else "s"))
  quit(status = 1L)
}
cat("\nCOMPLETE -- every expected cell was assembled.\n")

