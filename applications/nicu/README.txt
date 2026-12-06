================================================================================
REPLICATION FILES: NICU APPLICATION
================================================================================


REPOSITORY PATHS
All commands below run from the repository root. Application source is under
applications/nicu/. Cached and generated outputs are under
results/applications/nicu/{routput,figures,parts,log}/. The shared helper
utils/project_paths.R resolves these paths; statistical calculations are unchanged.

IMPORT STATUS
The supplied synthetic CSV and Bounds-Est.RData cache are still pending import.
Their intended paths are applications/nicu/data/pa_data_overall_synthetic.csv and
results/applications/nicu/routput/Bounds-Est.RData. The synthetic generator itself
requires confidential input data, so it cannot replace distribution of the CSV.

This application contains the code and cached output used to reproduce the
empirical application in Zeng, Levis, Lee, Kennedy, and Keele, "Nonparametric
Estimation of Local Treatment Effects with Continuous Instruments". The
application uses excess travel time as a continuous instrumental variable for
delivery at a low-level NICU and estimates effects on fetal mortality among
~192,000 Pennsylvania births (1995-2006).

The scripts produce:

  - Figure 2, main text: LIV curves from the local polynomial estimator
    (panel a) and the smoothing approximation estimator (panel b), at
    epsilon = 0.02.
  - Figure 2, appendix: the same two panels at epsilon = 0.05.
  - In-text numbers: the size of the maximal complier class, the treatment
    effect within that class, the ivmte-based bounds on the ATE, and the
    threshold diagnostic P(T > 30).
  - Figure S4, supplement: the conditional density pi(z | X) and the marginal
    density of Z.

--------------------------------------------------------------------------------
TWO TRUNCATION VALUES
--------------------------------------------------------------------------------

The estimators floor the estimated conditional density pi(a | x), which sits in
the denominator of the pseudo-outcome, at a value epsilon. Results are reported
at two values: epsilon = 0.02 in the main text and epsilon = 0.05 in the
appendix. Everything is estimated at both.

The convention throughout is that the MAIN-TEXT value is written under the plain
filename and the appendix value carries a suffix:

    results/applications/nicu/routput/nicu-liv-output-lp.RData            epsilon = 0.02   (main text)
    results/applications/nicu/routput/nicu-liv-output-lp-eps0.05.RData    epsilon = 0.05   (appendix)

which value is the main-text one is set once, by NICU_EPS_MAIN in applications/nicu/estimation/common.R.

--------------------------------------------------------------------------------
DATA
--------------------------------------------------------------------------------

The confidential pa_data_overall.csv is NOT redistributed here. Estimation
defaults to applications/nicu/data/pa_data_overall.csv; override with NICU_DATA. The dataset is from Lorch et al. (2012) and
is governed by the Pennsylvania birth-records data use agreement.

The fully SYNTHETIC stand-in, applications/nicu/data/pa_data_overall_synthetic.csv,
is pending import. Once supplied, it can exercise the pipeline without the
confidential data. It is produced
by applications/nicu/data/make_synthetic_data.R (base R, no extra packages), run once locally
against the real file. It shares the exact 121-column schema, names, order and
types, so the position-based covariate selection is unchanged; the generator
asserts this before writing. Continuous covariates are drawn from a Gaussian
copula preserving marginals and rank correlations; the instrument, treatment and
outcome are simulated from models fit to the real data, so instrument relevance,
confounding and the treatment effect carry over.

The synthetic outcome is built from the paper's INSTRUMENTED finding rather than
the confounded raw association, so results computed on it match the paper
QUALITATIVELY ONLY. They are illustrative and are not the reported estimates.

To use the synthetic file, set NICU_DATA=applications/nicu/data/pa_data_overall_synthetic.csv.
All estimation scripts, including bounds and density estimation, honor NICU_DATA.
The synthetic generator reads the original file from applications/nicu/data/pa_data_overall.csv
(override with NICU_REAL_CSV) and refuses to overwrite its input.

ON DISCLOSURE RISK. The generator verifies that no synthetic row is an exact
copy of a real row. That is a useful check but it is NOT a disclosure-risk
assessment: because values are resampled and simulated rather than copied
wholesale, zero exact-row matches does not by itself establish that individual
records cannot be re-identified or that attributes cannot be inferred. Any public
release of this file should go through the institutional review the data use
agreement requires, together with appropriate attribute- and membership-inference
checks.

All scripts assume the working directory is the repository root.
Source paths are root-qualified, e.g. source("utils/utils.R"),
and cache paths resolve under results/applications/nicu/routput/.


================================================================================
LAYOUT
================================================================================

    README.txt              This file

    utils/utils.R                            Active utilities shared with the simulations
    applications/nicu/functions/              Original utility copies, retained as references
    applications/nicu/estimation/             The estimation pipeline
        common.R                Shared configuration and data preparation
        nicu-cv.R               One element of the bandwidth cross-validation
        nicu-est.R              One element of the LIV estimation
        nicu-comp-class.R       One element of the maximal complier class
        nicu-threshold.R        The threshold diagnostic (single job)
        combine-*.R             Assemble the per-element parts into results
        *.sh                    LSF submit scripts for each stage
        preview-results.R       Read back and check a completed set of results
        other/                  Bounds and density estimation
    applications/nicu/main/                   Main-text figures and in-text numbers
    applications/nicu/appendix/               Appendix figures
    applications/nicu/data/                   Synthetic data and its generator
    results/applications/nicu/routput/  Cached output; stored outside the source folder

Every script is run FROM THE REPOSITORY ROOT, not from the directory it lives
in: paths inside them are resolved from the repository root.


================================================================================
utils/utils.R  --  active shared estimation code
================================================================================

The four estimation drivers load the repository's central utility file and select
its preserved application implementation:

    source(liv_path("utils", "utils.R"))
    use_liv_utils("application")

NICU_EPS is set before this selection, as in the original drivers. NICU_SL_LIB,
NICU_CHUNK and NICU_ABLOCK retain their original environment-variable defaults.
The selected functions retain the original application numerical calculations,
folds, bandwidths and return values:

    smooth_est, dctseff       Derivative estimators
    cv                       Cross-validated bandwidth selection
    npliv_lp, npliv_smooth    LIV ratio convenience wrappers
    drc, comp_class           Dose response and maximal complier class
    cdf_threshold             F_T(z) under the latent threshold model

The three files in applications/nicu/functions/ are retained unchanged as
historical references. Active drivers do not source them. The central selection
uses the main application's correct derivative and the identical active drc()
used by the original complier-class and threshold analyses; it omits the unused,
erroneous duplicate derivative from complier-class-utils.R.

The drivers call the estimators directly rather than through npliv_lp and
npliv_smooth, so that the numerator and denominator can run as separate jobs;
combine-est.R then forms the ratio and the influence-function standard errors,
which is what those wrappers do in a single call.


================================================================================
THE ESTIMATION PIPELINE
================================================================================

Before the first LSF submission, create the log/output directories from the repository root:

    mkdir -p results/applications/nicu/log results/applications/nicu/parts results/applications/nicu/routput

Each stage is an array of independent elements. LSB_JOBINDEX selects the
element, and defaults to 1, so every driver also runs standalone without a
scheduler:

    LSB_JOBINDEX=3 NICU_METHOD=lp Rscript applications/nicu/estimation/nicu-est.R

Configuration is by environment variable. The submit scripts set them; the
defaults in common.R are the values used for the reported results.

    NICU_DATA     path to the CSV                        (applications/nicu/data/pa_data_overall.csv)
    NICU_NSUB     subsample size, 0 = full data          (0)
    NICU_SEED     random seed                            (234343)
    NICU_OUTDIR   where combined results are written     (results/applications/nicu/routput)
    NICU_PARTDIR  where per-element parts are written    (results/applications/nicu/parts)
    NICU_FIGDIR   where figures are written             (results/applications/nicu/figures)
    NICU_CHUNK    rows per prediction block              (4000)
    NICU_ABLOCK   a.out columns held at once             (2000)

--------------------------------------------------------------------------------
Stage 1: bandwidth cross-validation -- OPTIONAL
--------------------------------------------------------------------------------

    bsub < applications/nicu/estimation/cv-local.sh          32 elements
    bsub < applications/nicu/estimation/cv-smooth.sh         32 elements
    Rscript applications/nicu/estimation/combine-cv.R

Sweeps 21 bandwidths spanning 0.1 to 30 minutes for each of two variables, two
truncation values and two estimators. Writes eight risk curves to results/applications/nicu/routput/.

This stage is SUPPORTING ANALYSIS and is not required to reproduce any reported
figure or number. Both reported bandwidths are fixed rather than selected: see
"Bandwidths" below. Its cached output is included so the bandwidth behaviour can
be examined without re-running it.

--------------------------------------------------------------------------------
Stage 2: LIV estimation
--------------------------------------------------------------------------------

    bsub < applications/nicu/estimation/est-local.sh         4 elements: 2 epsilon x {numerator, denominator}
    bsub < applications/nicu/estimation/est-smooth.sh        4 elements
    Rscript applications/nicu/estimation/combine-est.R

Writes nicu-liv-output-lp*.RData and nicu-liv-output-sm-se*.RData.

--------------------------------------------------------------------------------
Stage 3: maximal complier class
--------------------------------------------------------------------------------

    bsub < applications/nicu/estimation/comp-class.sh        4 elements
    Rscript applications/nicu/estimation/combine-comp-class.R

Writes complier-class-out*.RData.

--------------------------------------------------------------------------------
Threshold diagnostic
--------------------------------------------------------------------------------

    bsub < applications/nicu/estimation/threshold.sh         single job, roughly 80-90 minutes

Writes results/applications/nicu/routput/cdf-threshold.rds. Independent of the three stages above: it does
not read their output and they do not read its.

The estimator is a single drc() call at the two evaluation points c(min(z), 30),
using the same integration grid (500 points) and prediction chunk size as the
complier-class stage. At the full sample size it took 80 minutes on 8 threads.

--------------------------------------------------------------------------------
Checking a completed run
--------------------------------------------------------------------------------

    Rscript applications/nicu/estimation/preview-results.R

Reads everything in results/applications/nicu/routput/ and reports the bandwidth selections, both LIV
curves and the complier class, exiting non-zero if anything is missing,
non-finite or outside its logical range. The combine scripts likewise exit
non-zero if any element is missing, so a partial run cannot be mistaken for a
complete one.

--------------------------------------------------------------------------------
Bandwidths
--------------------------------------------------------------------------------

Both reported bandwidths are fixed, not cross-validated.

  Local polynomial: h = 12 minutes, set by NICU_H_LP in applications/nicu/estimation/common.R. The
  cross-validation risk for this estimator has no interior minimum over the grid
  swept in stage 1, so the criterion returns whichever ceiling the grid offers
  rather than an optimum. The bandwidth is therefore chosen on substantive
  grounds: the 10-90 trimmed support of the instrument is 39.2 minutes wide, so
  h = 12 smooths over roughly 31% of it.

  Smoothing approximation: h = (7, 6) for the outcome and treatment
  respectively, set in applications/nicu/estimation/nicu-est.R.


================================================================================
applications/nicu/estimation/other/  --  bounds and densities
================================================================================

Independent of the pipeline above; each honors NICU_DATA (default
applications/nicu/data/pa_data_overall.csv) and NICU_OUTDIR (default
results/applications/nicu/routput/).

  Bounds-Est.R
      ivmte-based bounds on the ATE, third-order spline MTE specification.
      Writes Bounds-Est.RData (~205 MB). Requires the ivmte package, a working
      Gurobi installation and a licence.

  Z-Density-Est.R
      Kernel estimates of the conditional density pi(z | X) and the marginal
      density of Z, for Figure S4. Writes cdenz.RData and mdenz.RData.


================================================================================
results/applications/nicu/routput/  --  cached output
================================================================================

The figure and in-text scripts read from here, so all reported results can be
reproduced without re-running the estimation.

  File                                Produced by                Used by
  ----------------------------------  -------------------------  ------------------------
  nicu-liv-cv-{y,a}-local-eps*.RData  applications/nicu/estimation/combine-cv.R    (supporting analysis)
  nicu-liv-cv-{y,a}-sm-eps*.RData     applications/nicu/estimation/combine-cv.R    (supporting analysis)
  nicu-liv-output-lp.RData            applications/nicu/estimation/combine-est.R              applications/nicu/main/Figure-2a.R
  nicu-liv-output-lp-eps0.05.RData    combine-est.R              applications/nicu/appendix/Figure-2a-eps0.05.R
  nicu-liv-output-sm-se.RData         applications/nicu/estimation/combine-est.R              applications/nicu/main/Figure-2b.R
  nicu-liv-output-sm-se-eps0.05.RData combine-est.R              applications/nicu/appendix/Figure-2b-eps0.05.R
  complier-class-out.RData            applications/nicu/estimation/combine-comp-class.R       applications/nicu/main/MCC-Bounds-InText-Results.R
  complier-class-out-eps0.05.RData    combine-comp-class.R       (appendix)
  cdf-threshold.rds                   applications/nicu/estimation/nicu-threshold.R           applications/nicu/main/Summarize-Threshold.R
  Bounds-Est.RData                    applications/nicu/estimation/other/Bounds-Est.R      applications/nicu/main/MCC-Bounds-InText-Results.R
  cdenz.RData                         applications/nicu/estimation/other/Z-Density-Est.R   applications/nicu/main/Figure-S4.R
  mdenz.RData                         applications/nicu/estimation/other/Z-Density-Est.R   applications/nicu/main/Figure-S4.R

The LIV files each hold one estimate object (out.nicu.lp or out.nicu.sm) and a
top-level z.out. Each estimate object carries est1, est2, liv, sd_error, z.out,
h and n.


================================================================================
applications/nicu/main/  --  main-text figures and in-text numbers
================================================================================

These consume results/applications/nicu/routput/ only. Run from the repository root. Each figure script
writes a PDF into results/applications/nicu/figures/.

  Figure-2a.R
      Figure 2(a): LIV curve from the local polynomial estimator with a
      pointwise 95% band, epsilon = 0.02. Plotted over z < 30.

  Figure-2b.R
      Figure 2(b): the same for the smoothing approximation estimator.

  Figure-S4.R
      Figure S4: the conditional density pi(z | X) as a histogram of fitted
      values, and the marginal density of Z. Writes two PDFs.

  MCC-Bounds-InText-Results.R
      Maximal complier class size and within-class effect, and the ivmte bounds.
      At epsilon = 0.02 it reports a class size of 42.89% (se 0.70,
      95% CI 41.52 to 44.27), an effect of 8.85 fewer deaths per 1,000 births
      (se 2.48, 95% CI 4.00 to 13.71), and ATE bounds of (-0.1654, 0.2026) for
      high-level delivery, which is (-0.2026, 0.1654) for low-level delivery.

      Sign conventions: the complier-class step codes the treatment as
      high-level NICU delivery and orders the evaluation points from the smallest
      to the largest differential travel time, so the raw estimates are negative;
      the script multiplies them by -1 to report them as in the paper.
      Bounds-Est.R also codes the treatment as high-level delivery. The paper's
      treatment is low-level delivery, so it reports the negated bound,
      [-0.20, 0.17]; the script prints both.

  Summarize-Threshold.R
      P(T > 30), the share of the population whose latent threshold exceeds an
      excess travel time of 30 minutes. Reports 0.3242 (se 0.0039, 95% CI 0.3166
      to 0.3318), from F_T(30) = 0.6758. Prints the estimate and its interval and
      writes results/applications/nicu/routput/cdf-threshold-summary.csv.

      Usage: Rscript applications/nicu/main/Summarize-Threshold.R [path/to/cdf-threshold.rds]


================================================================================
applications/nicu/appendix/  --  appendix figures
================================================================================

  Figure-2a-eps0.05.R, Figure-2b-eps0.05.R
      The two Figure 2 panels at epsilon = 0.05. Identical to the main-text
      scripts apart from the file they read and the file they write.

  MCC-InText-Results-eps0.05.R
      The maximal complier class at epsilon = 0.05: size 42.74% (se 0.70,
      95% CI 41.36 to 44.12) and an effect of 8.72 fewer deaths per 1,000
      births (se 1.97, 95% CI 4.86 to 12.59). Same sign convention as the
      main-text script.

      The ivmte bounds are not repeated: they do not depend on epsilon, so the
      value reported by applications/nicu/main/MCC-Bounds-InText-Results.R applies to both.


================================================================================
END-TO-END REPRODUCTION ORDER
================================================================================

If you only want the reported figures and numbers, skip to step 3: the cached
objects in results/applications/nicu/routput/ are sufficient.

1. Run commands from the repository root. Place the confidential CSV at
   applications/nicu/data/pa_data_overall.csv or set NICU_DATA to its path.
   (Or use the synthetic stand-in; see DATA above.)

2. (Slow) Re-run the estimation:

     a. Stage 2:  bsub < applications/nicu/estimation/est-local.sh ; bsub < applications/nicu/estimation/est-smooth.sh
                  then Rscript applications/nicu/estimation/combine-est.R
     b. Stage 3:  bsub < applications/nicu/estimation/comp-class.sh
                  then Rscript applications/nicu/estimation/combine-comp-class.R
     c. Threshold: bsub < applications/nicu/estimation/threshold.sh
     d. Bounds:   Rscript applications/nicu/estimation/other/Bounds-Est.R      (requires Gurobi)
     e. Densities: Rscript applications/nicu/estimation/other/Z-Density-Est.R

   Stage 1 (cross-validation) is optional and feeds none of the above.

   Wait for each stage to finish before running its combine script: the combine
   scripts exit non-zero rather than assemble a partial result.

   Then: Rscript applications/nicu/estimation/preview-results.R

3. Reproduce the reported output:

     Rscript applications/nicu/main/Figure-2a.R
     Rscript applications/nicu/main/Figure-2b.R
     Rscript applications/nicu/main/Figure-S4.R
     Rscript applications/nicu/main/MCC-Bounds-InText-Results.R
     Rscript applications/nicu/main/Summarize-Threshold.R
     Rscript applications/nicu/appendix/Figure-2a-eps0.05.R
     Rscript applications/nicu/appendix/Figure-2b-eps0.05.R
     Rscript applications/nicu/appendix/MCC-InText-Results-eps0.05.R

   Figures are written to results/applications/nicu/figures/.


================================================================================
R PACKAGE DEPENDENCIES
================================================================================

  SuperLearner, ranger, mvtnorm, lokern, KernSmooth, numDeriv,
  foreach, doParallel, np, ivmte, gurobi, ggplot2, dplyr, foreign.

The bounds step additionally requires a working Gurobi installation and licence.

