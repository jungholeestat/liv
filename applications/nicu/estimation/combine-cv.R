## combine-cv.R -- reassemble the per-bandwidth array outputs into the cv_res
## objects the estimation step expects.  Cheap; run on the login node:
##     Rscript combine-cv.R
## Writes, for each epsilon:
##   results/applications/nicu/routput/nicu-liv-cv-{y,a}-local-<eps>.RData   (cv_res_{y,a}_lp, hhat.{y,a}.lp)
##   results/applications/nicu/routput/nicu-liv-cv-{y,a}-sm-<eps>.RData      (cv_res_{y,a}_sm, hhat.{y,a}.sm)
source("applications/nicu/estimation/common.R")
cfg <- nicu_cfg()

## Fail closed: a partial run must not look like a complete one to `set -e`, to a
## batch driver, or to a reader skimming a log.  Missing cells are still assembled
## around -- a partial result is better than none for diagnosis -- but the exit
## status says the run was incomplete.
.nicu_skipped <- 0L
.nicu_skip <- function(...) { .nicu_skipped <<- .nicu_skipped + 1L; cat(sprintf(...)) }


for (eps in NICU_EPS_GRID) for (meth in c("lp", "smooth")) for (vr in c("y", "a")) {
  fs <- file.path(cfg$partdir,
                  sprintf("cv-%s-%s-%s-h%s.rds", meth, vr, eps_tag(eps), h_tag(NICU_HS)))
  ok <- file.exists(fs)
  if (!all(ok)) {
    .nicu_skip("SKIP  %s / %s / eps=%g : missing %d of %d parts (%s)\n",
                meth, vr, eps, sum(!ok), length(fs),
                paste(basename(fs[!ok]), collapse = ", "))
    next
  }
  parts <- lapply(fs, readRDS)
  risks <- vapply(parts, function(p) p$risk, numeric(1))
  hs    <- vapply(parts, function(p) p$h,    numeric(1))
  stopifnot(identical(hs, as.numeric(NICU_HS)))
  ## A bandwidth that was infeasible for this cell carries risk = NA (see the
  ## try() in cv()).  Drop those from the curve rather than losing the cell.
  if (any(is.na(risks))) {
    cat(sprintf("  NOTE: %d of %d bandwidths returned NA and were dropped (%s)\n",
                sum(is.na(risks)), length(risks),
                paste(hs[is.na(risks)], collapse = ", ")))
    keep <- !is.na(risks); hs <- hs[keep]; risks <- risks[keep]
  }
  if (!length(risks)) { .nicu_skip("  SKIP: every bandwidth failed for this cell\n"); next }
  cv_res <- list(hs = hs, risks = risks)
  hhat   <- hs[which.min(risks)]

  cat(sprintf("\n%s / %s / eps=%g   selected h = %g\n", meth, vr, eps, hhat))
  print(data.frame(h = hs, risk = risks, selected = ifelse(hs == hhat, "<--", "")))
  if (hhat %in% range(hs))
    cat("  NOTE: the selected bandwidth is at the EDGE of the grid -- consider widening NICU_HS.\n")

  tag <- eps_tag(eps)
  if (meth == "lp") {
    f <- file.path(cfg$outdir, sprintf("nicu-liv-cv-%s-local-%s.RData", vr, tag))
    if (vr == "y") { cv_res_y_lp <- cv_res; hhat.y.lp <- hhat
                     save(cv_res_y_lp, hhat.y.lp, file = f)
    } else         { cv_res_a_lp <- cv_res; hhat.a.lp <- hhat
                     save(cv_res_a_lp, hhat.a.lp, file = f) }
  } else {
    f <- file.path(cfg$outdir, sprintf("nicu-liv-cv-%s-sm-%s.RData", vr, tag))
    if (vr == "y") { cv_res_y_sm <- cv_res; hhat.y.sm <- hhat
                     save(cv_res_y_sm, hhat.y.sm, file = f)
    } else         { cv_res_a_sm <- cv_res; hhat.a.sm <- hhat
                     save(cv_res_a_sm, hhat.a.sm, file = f) }
  }
  cat(sprintf("  -> %s\n", f))
}

if (.nicu_skipped > 0L) {
  cat(sprintf("\nINCOMPLETE -- %d cell%s could not be assembled. Outputs above cover only\nwhat was present; do not treat this run as finished.\n",
              .nicu_skipped, if (.nicu_skipped == 1L) "" else "s"))
  quit(status = 1L)
}
cat("\nCOMPLETE -- every expected cell was assembled.\n")

