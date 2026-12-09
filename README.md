# Nonparametric LIV replication

Code for *Nonparametric Estimation of Local Treatment Effects with Continuous Instruments*.

## Repository layout

| Directory | Contents |
|---|---|
| `utils/` | Shared estimators, dependency installation, filesystem paths, and reference scripts |
| `simulations/` | Scripts for the four simulations |
| `application/` | NICU estimation, reporting, configuration, and input-data instructions |
| `results/simulation/figures/` | Imported and generated simulation figures |
| `results/simulation/routputs/` | Simulation-specific reference data and generated outputs |
| `results/application/routput/` | Imported application reference caches and estimation outputs |
| `results/application/figures/` | Application figures |

**Run all commands from the repository root**, the directory containing this README. The shared `utils/project_paths.R` helper resolves paths from that directory. 

## Setup

Install the packages:

```sh
Rscript utils/install_dependencies.R
```

## Shared utilities

All four simulation and the NICU estimation scripts load `utils/utils.R` and select their study with `use_liv_utils()`.

## Simulations

| Driver | Paper location | Experiment | Output directory |
|---|---|---|---|
| `simulations/simu1_main_S7.R` | Main Section 7, Figure 1 | LIV versus misspecified projection | `results/simulation/routputs/simu1_main_S7/` |
| `simulations/simu2_supp_S51.R` | Supplement S5.1, Figure S1 | Dose-response derivative: DR versus plug-in | `results/simulation/routputs/simu2_supp_S51/` |
| `simulations/simu3_supp_S521.R` | Supplement S5.2.1, Figure S2 | Derivative confidence intervals | `results/simulation/routputs/simu3_supp_S521/` |
| `simulations/simu4_supp_S522.R` | Supplement S5.2.2, Figure S3 | LIV confidence intervals | `results/simulation/routputs/simu4_supp_S522/` |

## NICU application

The application source is under `application/`. LIV estimation, maximal-complier-class estimation and the threshold diagnostic use the `application` selection in `utils/utils.R`. Application configuration and data preparation remain in `application/estimation/common.R`. See [application/README.txt](application/README.txt) for the full pipeline and environment settings.

To rebuild a figure from an imported reference cache:

```sh
Rscript application/main/Figure-2a.R
Rscript application/main/Figure-2b.R
```

To run an estimation job, supply the input and job settings:

```sh
NICU_DATA=/secure/path/pa_data_overall.csv NICU_METHOD=lp LSB_JOBINDEX=1 Rscript application/estimation/nicu-est.R
```
