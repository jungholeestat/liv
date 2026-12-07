# Results

Generated simulation outputs go under `results/simulations/<simulation-name>/`. Each driver creates its own directory.

## Imported simulation reference results

| Directory | Files | Saved object |
|---|---|---|
| `simulations/simu1_main_S7/` | `rmse_n5000.rds`, `rmse_n20000.rds` | Numeric 3-by-30 RMSE matrix, with method row names and alpha column names |
| `simulations/simu3_supp_S521/` | `results_n500.rds` through `results_n5000.rds`, in steps of 500 | Original Simu3 result lists, including raw estimates, standard errors, bandwidth pilots, and summaries |
| `simulations/simu4_supp_S522/` | `results_n500.rds` through `results_n5000.rds`, in steps of 500 | Original Simu4 result lists, including raw ratio components, standard errors, bandwidth pilots, and summaries |

The two main-paper matrices were converted from `simu6rmse5000.csv` and `simu6rmse20000.csv`. Historical Simu6 is now `simu1_main_S7`. Numeric values and row/column names are preserved exactly on CSV-to-RDS readback. These files contain aggregate RMSEs, not replication-level estimates. The original RMSE calculation excludes individual squared errors above 10 and then averages pointwise RMSEs over the evaluation grid. All 57 uploaded values at n=5,000 and alpha=0.01 through 0.19 match the complete earlier original/unified runs at CSV precision; the other 123 values have not been independently regenerated.

The twenty supplementary files are byte-for-byte copies of the uploaded `simu3_results_N.rds` and `simu4_results_N.rds` files, renamed to the drivers' `results_nN.rds` convention. Each contains 500 replications at 80 grid points for LP and Smooth. All saved raw metrics and untrimmed summaries were checked by recomputation; this does not constitute a fresh rerun of every replication. No values or metadata were rewritten during import.

**Simu4 reporting:** its uploaded `summary` and `results[[method]]$metrics` contain untrimmed interval-length means. The current Simu4 driver excludes Smooth interval lengths above Q3 + 3*IQR when reporting the average length, pooling the 500-by-80 lengths separately at each sample size. That rule leaves coverage and raw results unchanged; LP is not trimmed. The imported files intentionally retain their original untrimmed summaries and do not contain the newer `length_trim` metadata. Reconstruct the current reporting rule from the saved standard errors when plotting against the current driver; do not assume the saved mean lengths already apply it.

For example, from the repository root:

```r
rmse_main <- readRDS("results/simulations/simu1_main_S7/rmse_n5000.rds")
simu3 <- readRDS("results/simulations/simu3_supp_S521/results_n500.rds")
simu4 <- readRDS("results/simulations/simu4_supp_S522/results_n500.rds")
```

The drivers still perform estimation rather than loading these reference files. Main-paper runs currently write CSV summaries; their imported RDS counterparts are supplied separately. No reference results have yet been supplied for `simu2_supp_S51`. Keep experimental runs separate from the imported results to avoid overwriting reference files. Other generated simulation outputs remain ignored by Git; RDS files in the three reference directories are allowed.

## Application reference results

Imported application reference files retain their original filenames under:

- `results/applications/nicu/routput/`: cached LIV, complier-class, threshold, density, and bandwidth results.
- `results/applications/nicu/figures/`: the supplied figure PDFs and newly generated application figures.
- `results/applications/nicu/parts/`: intermediate estimation jobs, created when needed.

All application files currently in the repository were preserved during reorganization. The original import still lacks `data/pa_data_overall_synthetic.csv` and `routput/Bounds-Est.RData`; moving the files did not supply these missing assets. Their intended locations are `application/data/pa_data_overall_synthetic.csv` and `results/applications/nicu/routput/Bounds-Est.RData`.

Use `NICU_OUTDIR`, `NICU_PARTDIR`, and `NICU_FIGDIR` to direct an application run to separate output directories. Keep synthetic or experimental runs separate from the imported reference results.
