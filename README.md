# Nonparametric LIV replication

Code for *Nonparametric Estimation of Local Treatment Effects with Continuous Instruments*.

## Repository layout

| Directory | Contents |
|---|---|
| `utils/` | Shared simulation/application utilities, filesystem paths, and retained reference scripts |
| `simulations/` | The four simulation entry points |
| `applications/nicu/` | NICU estimation, reporting, application-specific functions, and input-data instructions |
| `results/simulations/` | Simulation outputs, created by each driver |
| `results/applications/nicu/routput/` | Imported application reference caches and estimation outputs |
| `results/applications/nicu/figures/` | Application figures |
| `scripts/` | Dependency installation |

**Run all commands from the repository root**, the directory containing this README. The shared `utils/project_paths.R` helper resolves paths from that directory. `NICU_DATA`, `NICU_OUTDIR`, `NICU_PARTDIR`, and `NICU_FIGDIR` can override application defaults.

## Setup

Install R, then install the packages used by the active workflows:

```sh
Rscript scripts/install_dependencies.R
```

Re-estimating the application bounds also requires the separately installed, licensed Gurobi R package. Reading the cached bounds does not require a new solver run. The installation script is not a package-version lockfile.

## Shared utilities

All four simulation drivers and the NICU estimation drivers load `utils/utils.R` and select their study with `use_liv_utils()`. The study selection preserves the original calculations and defaults. See [utils/README.md](utils/README.md) for the selectors and validation scope.

The previous simulation utility files and the three files under `applications/nicu/functions/` are retained as references. The active drivers no longer source those copies.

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

## NICU application

The application source is under `applications/nicu/`. LIV estimation, maximal-complier-class estimation and the threshold diagnostic use the `application` selection in `utils/utils.R`. Application configuration and data preparation remain in `applications/nicu/estimation/common.R`. See [applications/nicu/README.txt](applications/nicu/README.txt) for the full pipeline and environment settings.

To rebuild a figure from an imported reference cache:

```sh
Rscript applications/nicu/main/Figure-2a.R
Rscript applications/nicu/main/Figure-2b.R
```

To run an estimation job, supply the input and job settings, for example on a Unix-like shell:

```sh
NICU_DATA=/secure/path/pa_data_overall.csv NICU_METHOD=lp LSB_JOBINDEX=1 Rscript applications/nicu/estimation/nicu-est.R
```

This launches one estimation element. Run the required elements before using the combine scripts; the application README describes the job counts and LSF wrappers. The wrappers retain the original cluster settings and may need adaptation for another cluster.

### Input and cache availability

The confidential application data are intentionally excluded. Two additional assets from the supplied archive have not yet been imported:

- `applications/nicu/data/pa_data_overall_synthetic.csv`.
- `results/applications/nicu/routput/Bounds-Est.RData`.

The synthetic-data generator needs access to the confidential input, so it cannot replace distributing the synthetic CSV to readers. The combined MCC/bounds reporting script and the preview script still require the missing bounds cache. Existing reference caches support the other reporting scripts; synthetic estimates are illustrative and do not reproduce the paper's empirical numbers.

All previously tracked application files, including cached results and figure PDFs, are retained. The shared utility preserves the active statistical implementations, simulation settings, and existing metric rules. Full Monte Carlo validation remains incomplete, and the confidential-data application has not been re-estimated with the shared utility; see the validation scope in `utils/README.md`.
