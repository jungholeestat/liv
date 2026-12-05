source("utils/project_paths.R")

## common.R -- shared configuration and data prep for the NICU LIV analysis.
## Sourced by nicu-cv.R, nicu-est.R, nicu-comp-class.R and the combine-*.R scripts.
## Does NOT source applications/nicu/functions/ -- the drivers must set NICU_EPS first.

## The two density-truncation values estimated.
NICU_EPS_GRID <- c(0.05, 0.02)
## The value reported in the main text.  Its outputs are written under the plain
## filenames that applications/nicu/main/ loads; the other value is suffixed and goes to the
## appendix scripts.
NICU_EPS_MAIN <- as.numeric(Sys.getenv("NICU_EPS_MAIN", "0.02"))
stopifnot(NICU_EPS_MAIN %in% NICU_EPS_GRID)
## Bandwidth grid swept by cv(), in MINUTES of travel-time difference (the units
## of z).  The 10-90 trimmed support is 39.2 minutes wide, so h = 12 smooths over
## roughly 31% of it and h = 30 over 77%.
##
## The grid is dense at the low end, where the smoothing chain's risk minimum
## lies, and extends to 30 so that the local-polynomial chain's behaviour at
## large h is visible rather than truncated by the ceiling.
## Override with NICU_HS="6,10" for a quick pilot.
NICU_HS <- {
  v <- Sys.getenv("NICU_HS", "")
  if (nzchar(v)) as.numeric(strsplit(v, "[ ,]+")[[1]])
  else c(0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4,
         5, 6, 7, 8, 9, 10, 11, 12,
         15, 20, 25, 30)
}
stopifnot(length(NICU_HS) >= 1, !any(is.na(NICU_HS)))

## The grid is swept in CONTIGUOUS CHUNKS: one array element per
## (epsilon, variable, chunk), with cv() called once per chunk over that chunk's
## bandwidths.  cv() restores the RNG state at the top of every bandwidth
## iteration, so the risks do not depend on how the grid is partitioned.
## Chunking is therefore a pure scheduling knob: it trades nuisance refits (three
## SuperLearner fits per split, the dominant cost of the CV stage, paid once per
## chunk) against array width.
##   NICU_HCHUNKS = length(NICU_HS)  -> the old one-bandwidth-per-element layout
##   NICU_HCHUNKS = 1                -> one element per (epsilon, variable)
NICU_HCHUNKS <- {
  v <- suppressWarnings(as.integer(Sys.getenv("NICU_HCHUNKS", "")))
  if (is.na(v)) min(4L, length(NICU_HS)) else v
}
stopifnot(NICU_HCHUNKS >= 1L, NICU_HCHUNKS <= length(NICU_HS))
## Contiguous, near-equal split of NICU_HS; chunk k is element k of the list.
## (Not cut(): cut(x, breaks = 1) errors with "invalid number of intervals",
## which would break the NICU_HCHUNKS = 1 case.)
NICU_H_CHUNKS <- unname(split(NICU_HS,
  ceiling(seq_along(NICU_HS) * NICU_HCHUNKS / length(NICU_HS))))
stopifnot(length(NICU_H_CHUNKS) == NICU_HCHUNKS,
          identical(unlist(NICU_H_CHUNKS, use.names = FALSE), as.numeric(NICU_HS)))
NICU_CV_N <- 2L * 2L * NICU_HCHUNKS


eps_tag <- function(e) paste0("eps", formatC(e, format = "f", digits = 2))
## Bandwidth tag for part-file names.  Fixed width so the files sort in grid
## order, and "p" for the decimal point so non-integer bandwidths are usable
## (the low end of the grid needs half-steps).
h_tag   <- function(h) gsub("[.]", "p", sprintf("%05.2f", h))
## ---- stage 2, local-polynomial chain -----------------------------------------
## The local-polynomial bandwidth is fixed rather than cross-validated.  Its
## cross-validation risk has no interior minimum over the grid swept in stage 1
## (see results/applications/nicu/routput/nicu-liv-cv-*-local-*.RData), so the criterion returns whichever
## ceiling the grid offers rather than an optimum.  h is therefore set on
## substantive grounds, in minutes of differential travel time.
NICU_H_LP <- as.numeric(Sys.getenv("NICU_H_LP", "12"))
stopifnot(length(NICU_H_LP) == 1L, is.finite(NICU_H_LP), NICU_H_LP > 0)

NICU_EST_LP_N <- 2L * 2L    # eps x {numer, denom}
NICU_CC_N     <- 2L * 2L    # eps x {numer, denom}

nicu_cfg <- function() {
  idx <- suppressWarnings(as.integer(Sys.getenv("LSB_JOBINDEX", "1")))
  if (is.na(idx) || idx < 1L) idx <- 1L
  list(
    data    = Sys.getenv("NICU_DATA", liv_path("applications", "nicu", "data", "pa_data_overall.csv")),
    nsub    = as.integer(Sys.getenv("NICU_NSUB", "0")),
    seed    = as.integer(Sys.getenv("NICU_SEED", "234343")),
    outdir  = Sys.getenv("NICU_OUTDIR", liv_results("applications", "nicu", "routput")),
    partdir = Sys.getenv("NICU_PARTDIR", liv_results("applications", "nicu", "parts")),
    method  = Sys.getenv("NICU_METHOD", "lp"),
    idx     = idx,
    ## max(1L, NA_integer_) is NA, not 1 -- guard the NA before taking the max.
    threads = { .t <- suppressWarnings(as.integer(Sys.getenv("LSB_DJOB_NUMPROC", "1")))
                if (is.na(.t) || .t < 1L) 1L else .t }
  )
}

nicu_banner <- function(cfg, ...) {
  dir.create(cfg$outdir,  showWarnings = FALSE, recursive = TRUE)
  dir.create(cfg$partdir, showWarnings = FALSE, recursive = TRUE)
  cat(sprintf("[%s] START  %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
              paste(..., collapse = "  ")))
  cat(sprintf("        data=%s  n_sub=%s  seed=%d  threads=%d  chunk=%s  ablock=%s\n",
              cfg$data, if (cfg$nsub > 0) cfg$nsub else "FULL", cfg$seed, cfg$threads,
              Sys.getenv("NICU_CHUNK", "4000"), Sys.getenv("NICU_ABLOCK", "2000")))
  flush.console()
}

nicu_done <- function(t0, file) {
  cat(sprintf("[%s] DONE   %.1f min  ->  %s\n", format(Sys.time(), "%H:%M:%S"),
              as.numeric(difftime(Sys.time(), t0, units = "mins")), file))
}

## Data prep block shared by every estimation script.
##   a_positive = TRUE  the treatment is high.level.NICU.overall (NOT negated),
##                      as the complier-class step requires.  Every other step
##                      uses a = !high.level.NICU.overall.
##   ztop       = 50 in the main analysis (30 only for the ivmte bounds).
##   sort_z     = TRUE orders the data by z, as the complier-class step requires.
prep_nicu <- function(cfg, a_positive = FALSE, ztop = 50, thre = 0.1, sort_z = FALSE) {
  if (!file.exists(cfg$data))
    stop(sprintf("NICU data not found at '%s' (resolved from cwd '%s'). Set NICU_DATA to the CSV's absolute path.",
                 cfg$data, getwd()))
  data <- read.csv(cfg$data)
  if (cfg$nsub > 0) {
    set.seed(cfg$seed)          # identical subsample in every array element
    data <- data[sample(seq_len(nrow(data)), cfg$nsub, replace = FALSE), ]
  }

  y <- data$death + data$death_fetal
  a <- if (a_positive) as.numeric(data$high.level.NICU.overall)
       else            as.numeric(!data$high.level.NICU.overall)
  z <- data$dif.travel.time.overall
  z[z > ztop] <- ztop           # topcode the largest IV values

  z.out <- z
  lb <- quantile(z.out, thre); ub <- quantile(z.out, 1 - thre)
  z.out <- z.out[z.out >= lb & z.out <= ub]
  z.out <- unique(z.out[order(z.out)])

  x <- data[, c(4:7, 45, 86, 13:17, 23, 64, 26, 67, 18:22, 8:12,
                58, 99, 63, 104, 59, 100, 60, 101, 61, 102, 62, 103)]
  x$gestage       <- log(x$gestage)
  x$below_poverty <- log(x$below_poverty + 0.1)
  x$home_value    <- log(x$home_value + 1)
  x <- x[, (1:dim(x)[2])[!((1:dim(x)[2]) %in% grep("mis", colnames(x)))]]
  x <- as.matrix(x); colnames(x) <- NULL
  colnames(x) <- paste0("x", seq_len(ncol(x)))

  if (sort_z) {
    o <- order(z); z <- z[o]; y <- y[o]; a <- a[o]; x <- x[o, ]
  }

  cat(sprintf("        data: n=%d  p=%d  mean(y)=%.4f  mean(a)=%.4f  |z.out|=%d  z in [%.1f, %.1f]\n",
              nrow(data), ncol(x), mean(y), mean(a), length(z.out), min(z), max(z)))
  list(y = y, a = a, z = z, x = x, z.out = z.out, n = nrow(data))
}

