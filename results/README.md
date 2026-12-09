# Results

Generated simulation outputs go under `results/simulation/routputs/<simulation-name>/`. Figures from all drivers go directly under `results/simulation/figures/`.

## Imported simulation reference results

| Directory | Files | Saved object |
|---|---|---|
| `routputs/simu1_main_S7/` | `rmse_n5000.rds`, `rmse_n20000.rds` | Numeric 3-by-30 RMSE matrix, with method row names and alpha column names |
| `routputs/simu2_supp_S51/` | `rmse_n2000.csv`, `rmse_n20000.csv` | Original RMSE tables; rows Plug-in, LP, Smooth; alpha = 0.02 through 0.28 (n = 2000) or 0.30 (n = 20000), in steps of 0.01 |
| `routputs/simu3_supp_S521/` | `results_n500.rds` through `results_n5000.rds`, in steps of 500 | Original Simu3 result lists, including raw estimates, standard errors, bandwidth pilots, and summaries |
| `routputs/simu4_supp_S522/` | `results_n500.rds` through `results_n5000.rds`, in steps of 500 | Original Simu4 result lists, including raw ratio components, standard errors, bandwidth pilots, and summaries |

The two main-paper matrices were converted from `simu6rmse5000.csv` and `simu6rmse20000.csv`. Historical Simu6 is now `simu1_main_S7`. Numeric values and row/column names are preserved exactly on CSV-to-RDS readback. These files contain aggregate RMSEs, not replication-level estimates. The original RMSE calculation excludes individual squared errors above 10 and then averages pointwise RMSEs over the evaluation grid. All 57 uploaded values at n=5,000 and alpha=0.01 through 0.19 match the complete earlier original/unified runs at CSV precision; the other 123 values have not been independently regenerated.

The twenty supplementary files are byte-for-byte copies of the uploaded `simu3_results_N.rds` and `simu4_results_N.rds` files, renamed to the drivers' `results_nN.rds` convention. Each contains 500 replications at 80 grid points for LP and Smooth. All saved raw metrics and untrimmed summaries were checked by recomputation; this does not constitute a fresh rerun of every replication. No values or metadata were rewritten during import.

**Simu4 reporting:** its uploaded `summary` and `results[[method]]$metrics` contain untrimmed interval-length means. The current Simu4 driver excludes Smooth interval lengths above Q3 + 3*IQR when reporting the average length, pooling the 500-by-80 lengths separately at each sample size. That rule leaves coverage and raw results unchanged; LP is not trimmed. The imported files intentionally retain their original untrimmed summaries and do not contain the newer `length_trim` metadata. Reconstruct the current reporting rule from the saved standard errors when plotting against the current driver; do not assume the saved mean lengths already apply it.

For example, from the repository root:

```r
rmse_main <- readRDS("results/simulation/routputs/simu1_main_S7/rmse_n5000.rds")
simu3 <- readRDS("results/simulation/routputs/simu3_supp_S521/results_n500.rds")
simu4 <- readRDS("results/simulation/routputs/simu4_supp_S522/results_n500.rds")
```

The drivers still perform estimation rather than loading these reference files. Main-paper runs currently write CSV summaries; their imported RDS counterparts are supplied separately. Keep experimental runs separate from the imported results to avoid overwriting reference files. Other generated simulation outputs remain ignored by Git; the reference RDS files and the specific imported PDFs and CSV below are allowed.

## Imported simulation figures

All seven PDFs are byte-for-byte copies of the supplied files, renamed to the current study and output conventions. Figure S1 retains separate sample-size panels; Figure S2 and S3 retain separate coverage and interval-length panels. No combined `FigS1.pdf`, `FigS2.pdf`, or `FigS3.pdf` was constructed during import.

**Figure S1 at n = 20000:** a subsequent rerun reproduces the CSV's first three LP values, which disagree with this historical PDF. See the S5.1 validation below. The PDF remains an unchanged record of the supplied paper panel; those three points need correction for a figure that reproduces the current script.

| Supplied filename | Path under `results/simulation/` | Paper figure |
|---|---|---|
| `simu6_rmse(2).pdf` | `figures/Fig1.pdf` | Figure 1, both sample sizes |
| `simu1_n2000(1).pdf` | `figures/FigS1_n2000.pdf` | Figure S1, n = 2000 |
| `simu1_n20000(1).pdf` | `figures/FigS1_n20000.pdf` | Figure S1, n = 20000 |
| `simu3_avg_cover(2).pdf` | `figures/simu3_supp_S521_average_coverage.pdf` | Figure S2, coverage |
| `simu3_avg_length(2).pdf` | `figures/simu3_supp_S521_average_interval_length.pdf` | Figure S2, interval length |
| `simu4_avg_cover(1).pdf` | `figures/simu4_supp_S522_average_coverage.pdf` | Figure S3, coverage |
| `simu4_avg_length(2).pdf` | `figures/simu4_supp_S522_average_interval_length.pdf` | Figure S3, interval length |

Validation compared the PDFs' vector line coordinates, method colors and labels, and sample-size/alpha grids with the reference results. All 180 main-paper RMSE points agree with the two saved matrices. All 80 Simu3/Simu4 coverage and interval-length points agree with values recomputed from the twenty saved replication-level caches, using the current Smooth-only trimming rule for Simu4 length. The largest fitted-coordinate discrepancy is below 0.007 PDF points, consistent with the PDFs' coordinate rounding. All seven files were also rendered and visually inspected. This checks consistency with saved results, not a fresh Monte Carlo rerun.

The repository does not contain the current manuscript. Both historical Simu1 PDFs match the panels embedded in Figure 3, page 33, of [arXiv:2504.03063v2](https://arxiv.org/pdf/2504.03063v2); that older paper version uses different section and figure numbering. The Figure 1/S1/S2/S3 mapping above follows the current repository's simulation drivers.

### Supplement S5.1 CSV validation

`rmse_n2000.csv` is an unchanged copy of `rmse2000(1).csv`. Its generic `result.1` through `result.27` headers do not encode alpha or method names. The row order is Plug-in, LP, Smooth, and alpha runs from 0.02 to 0.28 in steps of 0.01, as established by the matching Figure S1 panel. All 81 values match the plotted points within PDF coordinate precision (maximum absolute difference below 0.000007). This historical grid is shorter than the current driver's 0.02 through 0.30 grid; no missing columns were fabricated.

`rmse_n20000.csv` is an unchanged copy of `rmse20000(1).csv`, imported after independently rerunning the three disputed LP cells. It has 29 columns corresponding to alpha = 0.02 through 0.30. At n = 20000, 100 replications for each alpha below reproduce the CSV's LP values to within 3e-13, and reproduce the Plug-in control values to within 3.4e-13. The historical PDF and the panel embedded in the older paper have different first three LP values:

| Alpha | Fresh LP RMSE | Supplied CSV, LP row | PDF, approximate RMSE |
|---|---|---|---|
| 0.02 | 0.0347083164639330 | 0.0347083164636396 | 0.076323 |
| 0.03 | 0.0379699760863234 | 0.0379699760863557 | 0.064463 |
| 0.04 | 0.0426426367494019 | 0.0426426367493768 | 0.055820 |

The rerun used R 4.3.2, the unchanged S5.1 functions, the original seeds, the 400-point evaluation grid and the original RMSE rule. It applied no error trimming. None of the 120,000 LP squared errors exceeded 10, so that cutoff would not affect these cells. R's lazy evaluation of the nuisance perturbations was preserved: the propensity-mean perturbation is first drawn after LP samples its split. A paired replication also gave identical estimates and RNG states under the original and current utility files.

The other 84 CSV values agree with the historical PDF within its coordinate precision. This targeted rerun covers Plug-in and LP at alpha = 0.02, 0.03 and 0.04; Smooth and the remaining alpha values were not freshly rerun. The PDF discrepancy is resolved in favor of the CSV for the three LP cells, while its historical cause remains unknown. The original plotting script saved `rmses` but plotted a separate `rmse20000` object without showing a file-loading step.

The [rerun record](simulation/routputs/simu2_supp_S51/validation_n20000_alpha002_004/README.md) documents settings, comparison tables, raw replication estimates and the R session. Reproduce it with `Rscript simulations/validation/simu2_n20000_alpha002_004.R 6` from the repository root. The production simulation driver and estimators were not modified.

## Application reference results

Imported application reference files retain their original filenames under:

- `results/application/routput/`: cached LIV, complier-class, threshold, density, and bandwidth results.
- `results/application/figures/`: the supplied figure PDFs and newly generated application figures.
- `results/application/parts/`: intermediate estimation jobs, created when needed.

All application files currently in the repository were preserved during reorganization. The original import still lacks `data/pa_data_overall_synthetic.csv` and `routput/Bounds-Est.RData`; moving the files did not supply these missing assets. Their intended locations are `application/data/pa_data_overall_synthetic.csv` and `results/application/routput/Bounds-Est.RData`.

Use `NICU_OUTDIR`, `NICU_PARTDIR`, and `NICU_FIGDIR` to direct an application run to separate output directories. Keep synthetic or experimental runs separate from the imported reference results.
