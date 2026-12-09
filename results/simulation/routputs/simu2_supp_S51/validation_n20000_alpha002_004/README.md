# Targeted S5.1 rerun at n = 20000

The fresh LP results reproduce the supplied `rmse20000(1).csv`, now imported unchanged as `../rmse_n20000.csv`. They do not reproduce the first three LP points in the supplied historical `../../../figures/FigS1_n20000.pdf`.

| Alpha | Fresh LP RMSE | Original CSV | Historical PDF (approximate) |
|---|---|---|---|
| 0.02 | 0.0347083164639330 | 0.0347083164636396 | 0.076323 |
| 0.03 | 0.0379699760863234 | 0.0379699760863557 | 0.064463 |
| 0.04 | 0.0426426367494019 | 0.0426426367493768 | 0.055820 |

The maximum LP difference from the CSV is 2.94e-13. The Plug-in control values at the same alphas agree within 3.34e-13. Differences from the PDF are approximately 0.041615, 0.026493 and 0.013177, far above drawing-coordinate rounding. The PDF has been retained as a historical source; its three LP points need correction for a figure that reproduces the script.

## Execution and scope

The rerun used the S5.1 driver and utilities at repository commit `ab2cb2dd2ce4f271a37a2e42df0764795408c31d`. The utility blob is `3f805420f21d49ed67bfa59842b8cdae841b0eb1`; the driver blob is `4f44e7a74831223a1593dd4a250e9f4307b2c17f`. All eight active S5.1 function bodies and formals are identical to the original imported utility at commit `41832c7ea8dab3cbb2c99e13f251b3ae90870cd4`. A paired run of replication 1 at alpha = 0.02 gave identical 400-point Plug-in and LP estimates, and identical RNG states, under both utility versions.

Settings match the production script:

- n = 20000 and 100 Monte Carlo replications per alpha.
- Replication seeds `sim * 2024`, for sim = 1 through 100.
- Evaluation data generated with seed 521 and size 500; keep its central 80%, giving 400 sorted evaluation points.
- The original beta vectors, nuisance-error multiplier of 5, conditional-density floor of 0.01, LP integration grid of 100 points, and 100 candidate bandwidths from 0.02 through 3.
- The original pointwise-then-grid-average RMSE, with no trimming or censoring of squared errors.
- R 4.3.2, MASS 7.3-60.0.1, KernSmooth 2.23-22 and numDeriv 2016.8-1.1. See `sessionInfo.txt` for the recorded session.

R's lazy argument evaluation matters for these seeds. The outcome perturbation is first evaluated during Plug-in estimation. The propensity-mean perturbation is first evaluated only after LP has sampled its two-fold split. The harness preserves the original function calls and this RNG order. Six workers were used for the Monte Carlo work; each replication sets its own seed, so the worker count does not change its input draws. Saved checkpoints allow aggregation without repeating estimation.

Only LP and its Plug-in control were freshly rerun. Smooth is evaluated after LP in the original loop and does not affect these estimates; the next replication resets its seed. The existing Smooth values and the remaining alpha values were not freshly regenerated.

No LP squared error exceeded 10 among the 120,000 values. Their maxima were 0.225573, 0.562788 and 2.461120 at the three alphas, respectively. Applying the main simulation's cutoff of 10 would therefore leave these cells unchanged.

## Files and reproduction

| File | Contents |
|---|---|
| `rmse_rerun.csv` | Six fresh RMSE summaries: Plug-in and LP at the three alphas |
| `comparison.csv` | LP and Plug-in comparisons with the imported CSV, approximate historical PDF LP values, and counts of squared LP errors above 10 |
| `replications.rds` | Settings, 400 evaluation points and truths, 100-by-400 LP and Plug-in matrices for each alpha, replication seeds, nuisance perturbations, selected-bandwidth output, source MD5 hashes and RMSE summaries |
| `sessionInfo.txt` | R, package and numerical-library versions |

From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript simulations/validation/simu2_n20000_alpha002_004.R 6
```

The harness creates or resumes local checkpoints in this directory. Checkpoints and logs are not tracked; the consolidated replication results are retained above. The production driver and estimator functions were not changed. The three LP cells are numerically resolved in favor of the CSV; the historical reason for the PDF discrepancy is not established.
