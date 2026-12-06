# Utilities

`utils.R` is the shared utility used by the four simulation drivers and the NICU estimation drivers. It is self-contained and does not source the previous utility files.

Run from the repository root:

```r
source("utils/project_paths.R")
source(liv_path("utils", "utils.R"))
use_liv_utils("simu1_main_S7")
```

| Driver | Study selector |
|---|---|
| `simu1_main_S7.R` | `simu1_main_S7` |
| `simu2_supp_S51.R` | `simu2_supp_S51` |
| `simu3_supp_S521.R` | `simu3_supp_S521` |
| `simu4_supp_S522.R` | `simu4_supp_S522` |
| NICU CV, LIV, complier-class and threshold drivers | `application` |

The selection exports the original function names while retaining each study's numerical defaults. Select the same study on every PSOCK worker, as the drivers now do. Supplement S5.1 retains its original FORK backend and driver-defined `true.out`.

For the application, set `NICU_EPS` before calling `use_liv_utils("application")`. The existing drivers preserve that order. `NICU_SL_LIB`, prediction chunk sizes and thread settings retain their original behavior. Load the shared utility through `use_liv_utils()` in a fresh analysis session; sourcing a legacy utility afterwards can overwrite exported functions and prediction methods.

`liv_utils(study)` also returns a private environment for explicit calls such as `u$simulate_data(...)`. Existing legacy prediction methods in a session can still affect S3 dispatch; the active drivers use `use_liv_utils()` to install the shared prediction method.

## Other files

- `install_dependencies.R` installs the packages used by the active workflows. Run `Rscript utils/install_dependencies.R` from the repository root.
- `project_paths.R` remains the active repository/results path helper.
- `simu1_main_S7_utils.R`, `simu2_supp_S51_utils.R` and `simu34_utils.R` are retained original references; the active simulation drivers no longer source them.
- The three files under `applications/nicu/functions/` are retained original references; the active application drivers no longer source them. Their active `drc()`, `comp_class()` and `cdf_threshold()` calculations are included in the shared utility. The main application's derivative implementation is retained rather than the unused, incorrectly scaled complier-file derivative copy. The main application's `npliv_lp()` return format is retained; the unused alternate complier-file wrapper is not a separate API.
- `legacy/bandwidth.R` and `legacy/iv_bound_mte.R` preserve exploratory examples and are not active workflow dependencies. The bandwidth example references an unavailable `utils_updates.R`; the bounds template requires user-supplied data. The application's separate density and bounds analyses remain separate scripts.

## Validation scope

Original function definitions and paired numerical checks were compared against the repository at commit `ba3ec43804fb9df82d1979ef7ff9565a3acf2888`. Existing censoring, trimming, pilot bandwidth selection and RNG order are preserved. Before integration, a bounded full-setting comparison completed 2,152 paired evaluations plus 20 paired pilots, all with identical estimates and RNG states. Nineteen complete 100-replication main-simulation cells also had identical original-rule RMSE values. The full configured Monte Carlo suite was not completed.

Both implementations produced one identical handled `SL.gam` failure in a simulation 3 fit; SuperLearner assigned that learner zero weight and returned finite estimates and standard errors. All audited completed evaluation estimates were finite, with valid reported standard errors and Wald intervals.

Fresh source/driver integration checks cover the shared loading and worker setup. Application numerical checks use deterministic synthetic observations; the confidential-data empirical results have not been re-estimated with the shared utility. Retained application caches are not new validation outputs.
