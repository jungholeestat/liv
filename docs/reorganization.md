# Reorganization notes

The pre-reorganization snapshot is commit `d97a8e5a409f08f4a18f5e7ed10dc7cb6c1abab5` of this repository.

| Previous location | New location |
|---|---|
| Four root simulation drivers | `simulations/`, with their manuscript-based filenames retained |
| `simu1_main_S7_utils.R` | `utils/simu1_main_S7_utils.R` |
| `simu2_supp_S51_utils.R` | `utils/simu2_supp_S51_utils.R` |
| `new_utils.R` | `utils/simu34_utils.R` |
| Root `bandwidth.R`, `iv_bound_mte.R` | `utils/legacy/` |
| `replication_file_v2/` source, data-generator, shell, and README files | `applications/nicu/`, preserving the internal source subdirectories |
| `replication_file_v2/routput/` | `results/applications/nicu/routput/` |
| `replication_file_v2/figures/` | `results/applications/nicu/figures/` |

Every previously tracked application file has a destination. Binary caches and supplied PDFs retain their Git blob identities; they were moved without reserialization. The two oversized/input assets that were absent before reorganization remain absent, as documented in the root README.

The statistical utility implementations remain separate. Application helpers have not been substituted for simulation helpers or merged. The legacy examples are retained for provenance and are not active dependencies.

All entry points now run from the repository root. PSOCK workers receive absolute utility paths. Application data and output defaults use the centralized paths, with environment overrides preserved. The auxiliary bounds and density scripts now honor `NICU_DATA` and `NICU_OUTDIR` too.

The supplementary S5.1 plotting block now uses the computed `rmses` object, loads `ggplot2`, and saves its plot under its simulation results directory. The original oracle perturbations, bandwidth selection, and estimator calculations are unchanged. Simulation numeric IDs 3 and 4 still select their original DGPs; only their reported figure filenames follow the latest manuscript numbering.
