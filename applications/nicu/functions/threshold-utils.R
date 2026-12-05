## threshold-utils.R -- F_T(z) under the latent threshold model.
## Source AFTER applications/nicu/functions/complier-class-utils.R, which defines drc().

#' Estimate F_T(z) = P(T <= z) at two instrument values.
#'
#' Under the latent threshold model A_z = 1(T <= z), F_T(z) = E{E(A | X, Z = z)},
#' which is exactly what drc() estimates.  The integration-grid size and the
#' prediction chunk size are the drc() defaults (500 and NICU_CHUNK).
#'
#' Returns a 2 x 2 matrix: rows est / se, columns left / right, where "right" is
#' the value of interest and "left" is a boundary companion (see the driver).
cdf_threshold <- function(a, x, z, z.out, family.a = "binomial") {
  if (length(z.out) != 2) stop("z.out must contain exactly two values: c(left, right).")
  if (length(a) != length(z)) stop("a and z must have the same length.")

  denom <- drc(a, z, x, z.out, ifs = TRUE, family = family.a)

  n   <- length(a)
  res <- matrix(NA_real_, nrow = 2, ncol = 2,
                dimnames = list(c("est", "se"), c("left", "right")))
  res["est", "left"]  <- denom$est[1]
  res["se",  "left"]  <- sd(denom$ifs[, 1]) / sqrt(n)
  res["est", "right"] <- denom$est[2]
  res["se",  "right"] <- sd(denom$ifs[, 2]) / sqrt(n)
  res
}

