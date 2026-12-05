## combine-est.R -- form the LIV ratio and its influence-function standard errors
## from the numerator/denominator parts.  Cheap but memory-hungry (it holds two
## n x |z.out| influence-function matrices); run it as a job, not on the login
## node, if |z.out| is large:   Rscript combine-est.R
##
## Writes the objects the scripts in applications/nicu/main/ consume.
source("applications/nicu/estimation/common.R")
cfg <- nicu_cfg()

## Fail closed: a partial run must not look like a complete one to `set -e`, to a
## batch driver, or to a reader skimming a log.  Missing cells are still assembled
## around -- a partial result is better than none for diagnosis -- but the exit
## status says the run was incomplete.
.nicu_skipped <- 0L
.nicu_skip <- function(...) { .nicu_skipped <<- .nicu_skipped + 1L; cat(sprintf(...)) }


liv_combine <- function(numer, denom) {
  stopifnot(identical(numer$z.out, denom$z.out), numer$n == denom$n)
  ifs1 <- t(numer$ifs); ifs2 <- t(denom$ifs)
  est1 <- numer$est;    est2 <- denom$est
  ifs_ratio <- ifs1/est2 - ifs2*est1/(est2^2)
  list(est1 = est1, est2 = est2, liv = est1/est2,
       sd_error = apply(ifs_ratio, 1, sd)/sqrt(numer$n),
       z.out = numer$z.out, h = c(numer = numer$h, denom = denom$h), n = numer$n)
}

rd <- function(meth, tag, part) {
  f <- file.path(cfg$partdir, sprintf("est-%s-%s-%s.rds", meth, tag, part))
  if (!file.exists(f)) return(NULL)
  readRDS(f)
}

## The headline epsilon is written under the plain filename the reporting scripts
## in applications/nicu/main/ load; the other is suffixed and used by the appendix scripts.
out_sfx <- function(eps) if (isTRUE(all.equal(eps, NICU_EPS_MAIN))) "" else paste0("-", eps_tag(eps))

for (eps in NICU_EPS_GRID) {
  tag <- eps_tag(eps)

  ## ---- local polynomial -> nicu-liv-output-lp*.RData (Figure 2a) ----
  nu <- rd("lp", tag, "numer"); de <- rd("lp", tag, "denom")
  if (is.null(nu) || is.null(de)) {
    .nicu_skip("SKIP  lp / eps=%g : parts missing\n", eps)
  } else {
    out.nicu.lp <- liv_combine(nu, de)
    z.out <- out.nicu.lp$z.out
    f <- file.path(cfg$outdir, sprintf("nicu-liv-output-lp%s.RData", out_sfx(eps)))
    save(out.nicu.lp, z.out, file = f)
    cat(sprintf("\nlp   eps=%g  h=%g  LIV range [%.4f, %.4f]  mean se %.4f\n  -> %s\n",
                eps, out.nicu.lp$h[1], min(out.nicu.lp$liv), max(out.nicu.lp$liv),
                mean(out.nicu.lp$sd_error), f))
    rm(nu, de, out.nicu.lp); gc(FALSE)
  }

  ## ---- smoothing approximation -> nicu-liv-output-sm-se*.RData (Figure 2b) ----
  nu <- rd("smooth", tag, "numer"); de <- rd("smooth", tag, "denom")
  if (is.null(nu) || is.null(de)) {
    .nicu_skip("SKIP  smooth / eps=%g : parts missing\n", eps)
  } else {
    out.nicu.sm <- liv_combine(nu, de)
    z.out <- out.nicu.sm$z.out
    f <- file.path(cfg$outdir, sprintf("nicu-liv-output-sm-se%s.RData", out_sfx(eps)))
    save(out.nicu.sm, z.out, file = f)
    cat(sprintf("\nsm   eps=%g  h=(%g, %g)  LIV range [%.4f, %.4f]  mean se %.4f\n  -> %s\n",
                eps, out.nicu.sm$h[1], out.nicu.sm$h[2],
                min(out.nicu.sm$liv), max(out.nicu.sm$liv), mean(out.nicu.sm$sd_error), f))
    rm(nu, de, out.nicu.sm); gc(FALSE)
  }
}

if (.nicu_skipped > 0L) {
  cat(sprintf("\nINCOMPLETE -- %d cell%s could not be assembled. Outputs above cover only\nwhat was present; do not treat this run as finished.\n",
              .nicu_skipped, if (.nicu_skipped == 1L) "" else "s"))
  quit(status = 1L)
}
cat("\nCOMPLETE -- every expected cell was assembled.\n")

