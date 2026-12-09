# Nonparametric LIV replication

Code for *Nonparametric Estimation of Local Treatment Effects with Continuous Instruments*.

## Repository layout

| Directory | Contents |
|---|---|
| `utils/` | Shared estimators, dependency installation, filesystem paths, and reference scripts |
| `simulations/` | The four simulation entry points |
| `application/` | NICU estimation, reporting, configuration, and input-data instructions |
| `results/simulations/` | Imported simulation reference results, figure PDFs, and driver outputs |
| `results/applications/nicu/routput/` | Imported application reference caches and estimation outputs |
| `results/applications/nicu/figures/` | Application figures |

**Run all commands from the repository root**, the directory containing this README. The shared `utils/project_paths.R` helper resolves paths from that directory. `NICU_DATA`, `NICU_OUTDIR`, `NICU_PARTDIR`, and `NICU_FIGDIR` can override application defaults.

## Setup

Install R, then install the packages used by the active workflows:

```sh
Rscript utils/install_dependencies.R
```

Re-estimating the application bounds also requires the separately installed, licensed Gurobi R package. Reading the cached bounds does not require a new solver run. The installation script is not a package-version lockfile.

## Shared utilities

All four simulation drivers and the NICU estimation drivers load `utils/utils.R` and select their study with `use_liv_utils()`. The study selection preserves the original calculations and defaults. See [utils/README.md](utils/README.md) for the selectors and validation scope.

The superseded simulation and application utility copies have been removed. Their earlier versions remain available in Git history.

## Simulations

| Driver | Paper location | Experiment | Output directory |
|---|---|---|---|
| `simulations/simu1_main_S7.R` | Main Section 7, Figure 1 | LIV versus misspecified projection | `results/simulations/simu1_main_S7/` |
| `simulations/simu2_supp_S51.R` | Supplement S5.1, Figure S1 | Dose-response derivative: DR versus plug-in | `results/simulations/simu2_supp_S51/` |
| `simulations/simu3_supp_S521.R` | Supplement S5.2.1, Figure S2 | Derivative confidence intervals | `results/simulations/simu3_supp_S521/` |
| `simulations/simu4_supp_S522.R` | Supplement S5.2.2, Figure S3 | LIV confidence intervals | `results/simulations/simu4_supp_S522/` |

Run a driver, for example:

```sh
Rscript simulations/simu1_main_S7.R
```

Sample sizes, replication counts, bandwidth grids, and worker counts remain configured in the drivers. The supplementary S5.1 driver currently defaults to `n = 20000`; its Figure S1 output is the configured single-size plot, not an automated reconstruction of both manuscript panels. Its original FORK parallel backend requires a platform that supports it.

Saved reference results are available for the main-paper simulation (historically Simu6), supplementary S5.1 at n = 2000, and supplementary Simu3 and Simu4. The seven supplied simulation figure PDFs are also included in their corresponding result directories. See [results/README.md](results/README.md) for filenames, validation, the S5.1 alpha grids and rejected n = 20000 CSV, and the Simu4 interval-length reporting distinction. The main-paper RDS files contain RMSE summaries; the Simu3 and Simu4 RDS files retain the uploaded replication-level results.

The simulation drivers still run estimation when invoked. They do not automatically load these imported caches; running a driver can overwrite reference outputs with the same filename.

## NICU application

The application source is under `application/`. LIV estimation, maximal-complier-class estimation and the threshold diagnostic use the `application` selection in `utils/utils.R`. Application configuration and data preparation remain in `application/estimation/common.R`. See [application/README.txt](application/README.txt) for the full pipeline and environment settings.

To rebuild a figure from an imported reference cache:

```sh
Rscript application/main/Figure-2a.R
Rscript application/main/Figure-2b.R
```

To run an estimation job, supply the input and job settings, for example on a Unix-like shell:

```sh
NICU_DATA=/secure/path/pa_data_overall.csv NICU_METHOD=lp LSB_JOBINDEX=1 Rscript application/estimation/nicu-est.R
```

This launches one estimation element. Run the required elements before using the combine scripts; the application README describes the job counts and LSF wrappers. The wrappers retain the original cluster settings and may need adaptation for another cluster.

### Input and cache availability

The confidential application data are intentionally excluded. Two additional assets from the supplied archive have not yet been imported:

- `application/data/pa_data_overall_synthetic.csv`.
- `results/applications/nicu/routput/Bounds-Est.RData`.

The synthetic-data generator needs access to the confidential input, so it cannot replace distributing the synthetic CSV to readers. The combined MCC/bounds reporting script and the preview script still require the missing bounds cache. Existing reference caches support the other reporting scripts; synthetic estimates are illustrative and do not reproduce the paper's empirical numbers.

All previously tracked application files, including cached results and figure PDFs, are retained. The shared utility preserves the active statistical implementations, simulation settings, and existing metric rules. Full Monte Carlo validation remains incomplete, and the confidential-data application has not been re-estimated with the shared utility; see the validation scope in `utils/README.md`.
