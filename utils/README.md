# Utilities

| File | Used by |
|---|---|
| `project_paths.R` | Shared repository and results paths |
| `simu1_main_S7_utils.R` | Main Section 7 simulation |
| `simu2_supp_S51_utils.R` | Supplement S5.1 simulation |
| `simu34_utils.R` | Supplement S5.2.1 and S5.2.2 simulations |

Application-specific functions remain under `applications/nicu/functions/`. These implementations have not been consolidated or treated as interchangeable.

`legacy/bandwidth.R` and `legacy/iv_bound_mte.R` preserve the imported exploratory scripts. They are not dependencies of the active simulation or application workflows. The bandwidth example references an unavailable `utils_updates.R`; the bounds example begins with a template requiring user-supplied data. The application has its own bandwidth and bounds implementations.
