################################################################################
## make_synthetic_data.R
##
## Generates a fully-synthetic stand-in for the confidential Pennsylvania
## birth-records file (applications/nicu/data/pa_data_overall.csv) used by the NICU application
## in Zeng, Levis, Lee, Kennedy, and Keele, "Nonparametric Estimation of Local
## Treatment Effects with Continuous Instruments" (JRSSB-R1).
##
## The real data is governed by a data use agreement and cannot be
## redistributed. This script is run ONCE locally against the real file; it
## learns marginal distributions and the causal skeleton (X -> Z, {Z,X} -> A,
## {A,X} -> Y), then emits a new file in which EVERY column is synthetic and no
## real record survives. Only the synthetic output is released.
##
##   * Dependency-free: base R only (no synthpop, no external packages).
##   * Schema-faithful: identical 121 columns, names, order, and types, so the
##     estimation scripts' positional column selection still lines up.
##   * Utility-preserving: calibrated so the synthetic data reproduces the
##     paper's qualitative findings (downward LIV curve, large complier class,
##     protective effect of high-level NICU), NOT the exact estimates.
##
## Output: applications/nicu/data/pa_data_overall_synthetic.csv
##
## To use the synthetic file with the estimation scripts, set NICU_DATA to
## applications/nicu/data/pa_data_overall_synthetic.csv. This script never
## overwrites the real file.
################################################################################

source("utils/project_paths.R")

set.seed(20240610)

## Run from the repository root; paths are resolved through utils/project_paths.R.
## Both the estimation pipeline and this generator default to the confidential
## CSV at applications/nicu/data/pa_data_overall.csv. Override the generator
## input using NICU_REAL_CSV; estimation uses NICU_DATA.
in_path  <- Sys.getenv("NICU_REAL_CSV", liv_path("applications", "nicu", "data", "pa_data_overall.csv"))
out_path <- liv_path("applications", "nicu", "data", "pa_data_overall_synthetic.csv")

## Refuse to write over the input under any circumstances.  The real file is
## confidential and irreplaceable; a mistyped path must fail, not overwrite.
if (normalizePath(dirname(out_path), mustWork = FALSE) ==
    normalizePath(dirname(in_path),  mustWork = FALSE) &&
    basename(out_path) == basename(in_path))
  stop("out_path is the same file as in_path -- refusing to overwrite the real data")

real <- read.csv(in_path, check.names = FALSE)
n    <- nrow(real)
orig_names <- names(real)
stopifnot(ncol(real) == 121)

## ---------------------------------------------------------------------------
## Column roles
## ---------------------------------------------------------------------------
## The 23 covariates actually entered into the estimators (after the scripts
## drop the ".mis" indicator columns), in the order they appear as x1..x23.
cont_vars <- c("bthwght", "gestage", "precare", "parity", "ageM", "medu",
               "income", "below_poverty", "home_value", "highschool",
               "college", "rent")                       # continuous / ordinal
race_vars <- c("white", "black", "asian", "race.other") # one-hot (may be all 0)
ins_vars  <- c("ins.feeforservice", "ins.hmo", "ins.fedstate",
               "ins.other", "ins.uninsured")            # one-hot (may be all 0)
bin_vars  <- c("singlebirth", "Gestational_DiabetesM")  # binary

modeled_cov <- c(cont_vars, race_vars, ins_vars, bin_vars)
stopifnot(length(modeled_cov) == 23, all(modeled_cov %in% orig_names))

treat_var <- "high.level.NICU.overall"
iv_var    <- "dif.travel.time.overall"
out_vars  <- c("death", "death_fetal")

## Integer-valued covariates that must stay integer after synthesis.
int_cont  <- c("gestage", "parity", "ageM", "medu")

## ---------------------------------------------------------------------------
## Step 1: Synthesize the continuous/ordinal covariate block via a Gaussian
## copula (base R). Preserves each marginal AND the pairwise rank-correlation
## structure (e.g. birthweight <-> gestational age), which is what drives the
## outcome and treatment models. Values are interpolated quantiles, not copied
## records.
## ---------------------------------------------------------------------------
Xc <- as.matrix(real[, cont_vars])

## Normal scores of the real data -> latent correlation.
norm_scores <- apply(Xc, 2, function(col)
  qnorm(rank(col, ties.method = "average") / (n + 1)))
R <- cor(norm_scores)

## Cholesky factor (ridge-stabilized if not positive definite).
L <- tryCatch(chol(R),
              error = function(e) chol(R + diag(1e-6, ncol(R))))

## Draw correlated latent normals, map back through the empirical quantiles.
G <- matrix(rnorm(n * ncol(R)), n) %*% L
syn_cont <- sapply(seq_along(cont_vars), function(j) {
  u <- pnorm(G[, j])
  quantile(Xc[, j], probs = u, type = 8, names = FALSE)
})
colnames(syn_cont) <- cont_vars
syn_cont <- as.data.frame(syn_cont)

## Respect hard constraints: integer counts, non-negativity, medu domain.
for (v in int_cont) syn_cont[[v]] <- round(syn_cont[[v]])
syn_cont$parity <- pmax(0, syn_cont$parity)
syn_cont$medu   <- pmin(pmax(round(syn_cont$medu),
                             min(real$medu)), max(real$medu))
syn_cont$gestage <- pmax(min(real$gestage), syn_cont$gestage)
syn_cont$bthwght <- pmax(1, syn_cont$bthwght)

## ---------------------------------------------------------------------------
## Step 2: Categorical one-hot blocks (race, insurance) and plain binaries.
## Resampling whole-block patterns reproduces the empirical category mix exactly
## and guarantees a valid one-hot encoding (including the all-zero "missing"
## category). Each block is drawn independently.
## ---------------------------------------------------------------------------
syn_race <- real[sample.int(n, n, replace = TRUE), race_vars, drop = FALSE]
syn_ins  <- real[sample.int(n, n, replace = TRUE), ins_vars,  drop = FALSE]
rownames(syn_race) <- rownames(syn_ins) <- NULL

syn_bin <- as.data.frame(lapply(bin_vars, function(v)
  rbinom(n, 1, mean(real[[v]]))))
names(syn_bin) <- bin_vars

## Assemble the synthetic modeled-covariate frame (same names as in real).
Xsyn <- cbind(syn_cont, syn_race, syn_ins, syn_bin)[, modeled_cov]
Xreal <- real[, modeled_cov]

## ---------------------------------------------------------------------------
## Step 3: Generate the instrument, treatment, and outcome from models fit on
## the real data, so instrument relevance (Z->A), confounding (X->A, X->Y), and
## the treatment effect (A->Y) all carry over.
## ---------------------------------------------------------------------------
## Z | X : linear predictor + bootstrapped residuals keeps the skewed marginal
## and full support of excess travel time, with mild covariate dependence.
zr   <- real[[iv_var]]
fitz <- lm(zr ~ ., data = Xreal)
syn_z <- as.numeric(predict(fitz, newdata = Xsyn)) +
         sample(residuals(fitz), n, replace = TRUE)

## A | Z, X : first stage. Preserves how the instrument shifts treatment, but
## the slope on Z is deliberately SOFTENED. With the full real Z->A coefficient
## the model-implied treatment swing across the instrument's central range is
## near-complete (|P(A|z90) - P(A|z10)| ~ 1), which pushes the synthetic
## complier-class proportion past 100%. We keep a fraction `fs_shrink` of the
## real Z slope (its sign and the covariate/confounding structure are unchanged)
## and recalibrate the intercept so the marginal treatment rate is preserved.
## Lower `fs_shrink` => weaker instrument; 1.0 => original strength. See the
## "implied treatment swing" line in the verification block to tune it.
fs_shrink <- 0.6
ar   <- real[[treat_var]]
fita <- glm(A ~ ., data = data.frame(A = ar, Z = zr, Xreal),
            family = binomial)
ba_full   <- coef(fita)
ba_shrunk <- ba_full
ba_shrunk["Z"] <- ba_shrunk["Z"] * fs_shrink

## Recalibrate the intercept (uniroot, mirroring the Y model) so the softened
## first stage still reproduces the marginal P(treated).
mmA_real <- model.matrix(fita)[, names(ba_shrunk)]
lpA_real <- as.numeric(mmA_real %*% ba_shrunk)
deltaA   <- uniroot(function(d) mean(plogis(lpA_real + d)) - mean(ar),
                    c(-10, 10))$root
ba_shrunk["(Intercept)"] <- ba_shrunk["(Intercept)"] + deltaA

mmA_syn <- model.matrix(~ Z + ., data = data.frame(Z = syn_z, Xsyn))[, names(ba_shrunk)]
pA      <- plogis(as.numeric(mmA_syn %*% ba_shrunk))
syn_A   <- rbinom(n, 1, pA)

## Y | A, X : outcome model. Covariate effects are taken from the real fit, but
## the effect of the treatment (low-level NICU, = 1 - high-level) is set to the
## paper's CAUSAL finding rather than the naive regression coefficient. In the
## raw data sicker babies are routed to high-level NICUs, so the unadjusted
## association makes low-level care look protective; the paper's instrumented
## estimate reverses this -- high-level care is protective, i.e. low-level care
## raises mortality (~15 excess deaths per 1,000 within the complier class).
## We encode that sign here so the synthetic LIV curve matches the paper. By
## construction Y depends on Z only through A, so the exclusion restriction
## holds and the instrument is valid in the synthetic world.
yr    <- real$death + real$death_fetal
low_r <- 1 - ar
fity  <- glm(Y ~ ., data = data.frame(Y = yr, low = low_r, Xreal),
             family = binomial)
b <- coef(fity)
b["low"] <- 0.6                 # positive logit effect ~ +15 deaths/1,000 at baseline

## Recalibrate the intercept so the marginal death rate is preserved despite
## the flipped treatment effect.
mm_real <- model.matrix(fity)[, names(b)]
lp_real <- as.numeric(mm_real %*% b)
delta   <- uniroot(function(d) mean(plogis(lp_real + d)) - mean(yr),
                   c(-5, 5))$root
b["(Intercept)"] <- b["(Intercept)"] + delta

syn_low <- 1 - syn_A
mm_syn  <- model.matrix(~ low + ., data = data.frame(low = syn_low, Xsyn))[, names(b)]
pY      <- plogis(as.numeric(mm_syn %*% b))
syn_Y   <- rbinom(n, 1, pY)

## Split the combined event back into infant vs fetal death (mutually
## exclusive in the real data) at the observed ratio.
p_infant   <- mean(real$death) / mean(yr)
is_infant  <- rbinom(n, 1, p_infant)
syn_death       <- syn_Y * is_infant
syn_death_fetal <- syn_Y * (1 - is_infant)

## ---------------------------------------------------------------------------
## Step 4: Assemble the full 121-column frame. Start from a copy of `real` (to
## inherit exact column order and types), then OVERWRITE every column so that
## no real record persists. Unused structural columns are filled by independent
## per-column resampling (preserves marginals; carries no cross-column linkage).
## ---------------------------------------------------------------------------
out <- real

## Generated, meaningful columns.
for (v in modeled_cov) out[[v]] <- Xsyn[[v]]
out[[iv_var]]    <- syn_z
out[[treat_var]] <- syn_A
out$death        <- as.integer(syn_death)
out$death_fetal  <- as.integer(syn_death_fetal)

## Structural / unused columns -> independent resampling from real marginals.
year_vars <- grep("^year\\.", orig_names, value = TRUE)
generated <- c(modeled_cov, iv_var, treat_var, out_vars)
placeholder <- setdiff(orig_names, c(generated, "childno", year_vars))
for (v in placeholder) out[[v]] <- sample(real[[v]], n, replace = TRUE)

## Keep the year one-hot block internally coherent (resample as a unit).
out[, year_vars] <- real[sample.int(n, n, replace = TRUE), year_vars, drop = FALSE]

## Fresh sequential record id.
out$childno <- seq_len(n)

## Restore exact original column order.
out <- out[, orig_names]

## ---------------------------------------------------------------------------
## Step 5: Verify (privacy + schema + utility), then write.
## ---------------------------------------------------------------------------
cat("\n================ VERIFICATION ================\n")

## Schema --------------------------------------------------------------------
stopifnot(identical(names(out), orig_names), ncol(out) == 121, nrow(out) == n)
sel <- c(4:7, 45, 86, 13:17, 23, 64, 26, 67, 18:22, 8:12,
         58, 99, 63, 104, 59, 100, 60, 101, 61, 102, 62, 103)
cat("Positional covariate selection still resolves to (first 8):\n  ",
    paste(names(out)[sel][1:8], collapse = ", "), "...\n", sep = "")
stopifnot(all(c("bthwght", "gestage", "Gestational_DiabetesM") %in% names(out)[sel]))

## Privacy: no synthetic row equals any real row -----------------------------
key_real <- do.call(paste, c(real, sep = "\r"))
key_syn  <- do.call(paste, c(out,  sep = "\r"))
n_match  <- sum(key_syn %in% key_real)
cat("Exact real-row matches among synthetic rows:", n_match, "\n")
stopifnot(n_match == 0)

## Utility: marginals of the core variables ----------------------------------
fmt <- function(x) formatC(x, format = "f", digits = 4)
cmp <- function(label, r, s)
  cat(sprintf("  %-22s real=%s  syn=%s\n", label, fmt(r), fmt(s)))
cat("Marginal comparison (real vs synthetic):\n")
cmp("y rate",            mean(yr),                    mean(syn_Y))
cmp("death rate",        mean(real$death),            mean(out$death))
cmp("death_fetal rate",  mean(real$death_fetal),      mean(out$death_fetal))
cmp("treated (highNICU)",mean(ar),                    mean(out[[treat_var]]))
cmp("Z mean",            mean(zr),                    mean(out[[iv_var]]))
cmp("Z sd",              sd(zr),                      sd(out[[iv_var]]))
cmp("bthwght mean",      mean(real$bthwght),          mean(out$bthwght))
cmp("gestage mean",      mean(real$gestage),          mean(out$gestage))
cmp("white rate",        mean(real$white),            mean(out$white))

## Utility: causal skeleton preserved (signs should match real) --------------
cat("Causal-skeleton checks (synthetic):\n")
fs_syn <- coef(glm(out[[treat_var]] ~ out[[iv_var]], family = binomial))[2]
fs_real <- coef(glm(ar ~ zr, family = binomial))[2]
cat(sprintf("  first stage d(highNICU)/dZ coef:  real=%.4f  syn=%.4f\n",
            fs_real, fs_syn))
## Model-implied adjusted treatment swing across the instrument's central range
## = the DGP-true value of the comp_class "proportion" estimand (a cheap proxy
## that avoids the ~2h estimator). Softening pulls |swing| below 1.
z_lo <- as.numeric(quantile(syn_z, 0.10)); z_hi <- as.numeric(quantile(syn_z, 0.90))
implied_swing <- function(cf) {
  lo <- model.matrix(~ Z + ., data = data.frame(Z = z_lo, Xsyn))[, names(cf)]
  hi <- model.matrix(~ Z + ., data = data.frame(Z = z_hi, Xsyn))[, names(cf)]
  mean(plogis(hi %*% cf)) - mean(plogis(lo %*% cf))
}
cat(sprintf("  implied treatment swing P(A|z90)-P(A|z10):  full=%+.3f  softened=%+.3f\n",
            implied_swing(ba_full), implied_swing(ba_shrunk)))
cat(sprintf("  (fs_shrink=%.2f; target |swing| ~ 0.85 to match the paper's complier share)\n",
            fs_shrink))
## Synthetic outcome is built with a positive structural low-level effect
## (high-level NICU protective), matching the paper's instrumented finding and
## intentionally opposite to the confounded raw association.
te_syn  <- coef(glm((out$death + out$death_fetal) ~ I(1 - out[[treat_var]]),
                    family = binomial))[2]
te_real <- coef(glm(yr ~ low_r, family = binomial))[2]
cat(sprintf("  low-level -> death (naive assoc): real=%+.4f (confounded)  syn=%+.4f\n",
            te_real, te_syn))
cat(sprintf("  structural low-level effect set to +0.6 logit (high-level protective)\n"))

## Write ---------------------------------------------------------------------
write.csv(out, out_path, row.names = FALSE)
cat("\nWrote", out_path, "(", nrow(out), "rows x", ncol(out), "cols )\n")
cat("==============================================\n")

