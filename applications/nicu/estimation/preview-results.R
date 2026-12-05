## preview-results.R -- read back everything the pipeline produced and check it.
## =============================================================================
##     Rscript preview-results.R              # reads results/applications/nicu/routput/
##     Rscript preview-results.R <dir>
##
## Reports, per epsilon: the cross-validation risk curves and where each selection
## sits on the grid; the two LIV curves; and the maximal complier class.  Exits
## non-zero if anything expected is missing, non-finite, or out of range.
## =============================================================================
source("applications/nicu/estimation/common.R")
root <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else nicu_cfg()$outdir
problems <- character(0)
note <- function(...) problems <<- c(problems, sprintf(...))
fmt  <- function(x, d = 4) formatC(x, format = "f", digits = d)
ld   <- function(f) { e <- new.env(); load(f, envir = e); e }
hr   <- function(t) cat(sprintf("\n%s\n%s\n", t, strrep("-", nchar(t))))
sfx  <- function(eps) if (isTRUE(all.equal(eps, NICU_EPS_MAIN))) "" else paste0("-", eps_tag(eps))
lab  <- function(eps) sprintf("eps %.2f%s", eps, if (nzchar(sfx(eps))) " (appendix)" else " (main text)")

if (!dir.exists(root)) { cat(sprintf("No %s/ -- nothing to preview.\n", root)); quit(status = 1L) }
bad <- list.files(root, pattern = "pa_data_overall\\.csv", recursive = TRUE, full.names = TRUE)
if (length(bad)) { cat("*** STOP -- confidential data present:\n"); cat(paste0("    ", bad, collapse="\n"), "\n"); quit(status = 1L) }

cat(sprintf("PREVIEW of %s\n", root))

## ---- 1. bandwidth cross-validation ------------------------------------------
hr("1. BANDWIDTH CROSS-VALIDATION (optional supporting analysis)")
cat(sprintf("%-22s %-8s %-6s %10s %13s   %s\n", "", "method", "var", "selected h", "risk", "position"))
for (eps in NICU_EPS_GRID) for (m in c("local", "sm")) for (v in c("y", "a")) {
  f <- file.path(root, sprintf("nicu-liv-cv-%s-%s-%s.RData", v, m, eps_tag(eps)))
  if (!file.exists(f)) { note("missing %s", basename(f)); next }
  o <- get(ls(ld(f))[1], envir = ld(f))
  k <- which.min(o$risks)
  pos <- if (k == 1L) "grid floor" else if (k == length(o$hs)) "grid ceiling" else "interior"
  cat(sprintf("%-22s %-8s %-6s %10s %13s   %s of %d\n", lab(eps), m, v,
              formatC(o$hs[k], format="g"), formatC(o$risks[k], format="e", digits=2), pos, length(o$hs)))
}

## ---- 2. the two LIV curves ---------------------------------------------------
hr("2. LIV CURVES")
for (eps in NICU_EPS_GRID) {
  for (nm in c("lp", "sm")) {
    f <- file.path(root, sprintf(if (nm=="lp") "nicu-liv-output-lp%s.RData" else "nicu-liv-output-sm-se%s.RData", sfx(eps)))
    if (!file.exists(f)) { note("missing %s", basename(f)); next }
    e <- ld(f); o <- if (nm == "lp") e$out.nicu.lp else e$out.nicu.sm
    if (is.null(o)) { note("%s: expected object not found", basename(f)); next }
    cat(sprintf("%-22s %-16s h = %-9s LIV [%8s, %8s]  mean se %s  |z.out| = %d\n",
                lab(eps), if (nm=="lp") "local poly" else "smoothing",
                if (nm=="lp") formatC(o$h[1], format="g") else sprintf("(%g, %g)", o$h[1], o$h[2]),
                fmt(min(o$liv)), fmt(max(o$liv)), fmt(mean(o$sd_error)), length(o$z.out)))
    if (any(!is.finite(o$liv)))     note("%s has non-finite LIV values", basename(f))
    if (any(!is.finite(o$sd_error))) note("%s has non-finite standard errors", basename(f))
  }
}

## ---- 3. maximal complier class ----------------------------------------------
hr("3. MAXIMAL COMPLIER CLASS")
for (eps in NICU_EPS_GRID) {
  f <- file.path(root, sprintf("complier-class-out%s.RData", sfx(eps)))
  if (!file.exists(f)) { note("missing %s", basename(f)); next }
  r <- ld(f)$res_complier
  cat(sprintf("\n%-22s proportion %7.3f (se %.3f)   effect %8.2f per 1,000 (se %.2f)\n",
              lab(eps), r[1,1], r[2,1], 1000*r[1,2], 1000*r[2,2]))
  cat(sprintf("%-22s 95%% CI  proportion [%.3f, %.3f]   effect [%.2f, %.2f]\n", "",
              r[1,1]-1.96*r[2,1], r[1,1]+1.96*r[2,1],
              1000*(r[1,2]-1.96*r[2,2]), 1000*(r[1,2]+1.96*r[2,2])))
  if (abs(r[1,1]) > 1) note("complier proportion at %s is %.1f%% -- outside [0,100]", lab(eps), 100*r[1,1])
}

## ---- 4. auxiliary results the applications/nicu/main/ scripts also need ----------------------
hr("4. BOUNDS, DENSITIES AND THRESHOLD")
for (f in c("Bounds-Est.RData", "cdenz.RData", "mdenz.RData")) {
  p <- file.path(root, f)
  if (!file.exists(p)) note("missing %s (produced by estimation/other/)", f)
  else cat(sprintf("  %-22s present (%s)\n", f, format(structure(file.info(p)$size, class="object_size"), units="auto")))
}
p <- file.path(root, "cdf-threshold.rds")
if (!file.exists(p)) {
  note("missing cdf-threshold.rds (produced by estimation/nicu-threshold.R)")
} else {
  o <- readRDS(p)
  F30 <- o$result["est","right"]; se30 <- o$result["se","right"]
  cat(sprintf("  %-22s F_T(30) = %.4f (se %.4f);  P(T > 30) = %.4f   n = %s\n",
              "cdf-threshold.rds", F30, se30, 1-F30, format(o$n, big.mark=",")))
  if (F30 < 0 || F30 > 1) note("F_T(30) = %.4f is outside [0, 1]", F30)
  if (!isTRUE(all.equal(o$n, 192078))) note("cdf-threshold.rds has n = %s, not the full sample", format(o$n, big.mark=","))
}

hr("VERDICT")
if (!length(problems)) { cat("No problems found. Everything expected is present and finite.\n"); quit(status = 0L) }
cat(sprintf("%d thing%s to look at:\n\n", length(problems), if (length(problems)==1L) "" else "s"))
cat(paste0("  - ", problems, collapse = "\n"), "\n")
quit(status = 1L)

