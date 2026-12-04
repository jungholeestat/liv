# LIV simulations

Simulation code for the R2 version of *Nonparametric Estimation of Local Treatment Effects with Continuous Instruments*.

| Driver | Paper location | Experiment | Original driver |
|---|---|---|---|
| `simu1_main_S7.R` | Main Section 7, Figure 1 | LIV estimation versus a misspecified projection | `simu6_optimized.R` |
| `simu2_supp_S51.R` | Supplement S5.1, Figure S1 | Dose-response derivative: doubly robust methods versus plug-in | `simu1.R` |
| `simu3_supp_S521.R` | Supplement S5.2.1, Figure S2 | Dose-response derivative confidence intervals | `simu3_new.R` |
| `simu4_supp_S522.R` | Supplement S5.2.2, Figure S3 | LIV confidence intervals | `simu4_new.R` |

## Utilities

- `simu1_main_S7_utils.R` supports the main-text simulation.
- `simu2_supp_S51_utils.R` supports the supplementary double-robustness simulation.
- `new_utils.R` is shared by the two confidence-interval simulations.

Keep the utility files in the repository root and run each driver from that directory, for example:

```sh
Rscript simu1_main_S7.R
```

## Initial import

The main simulation, both confidence-interval simulations, and their utilities come from the supplied R2 scripts. The double-robustness simulation and its utility come from [Continuous-IV at commit f3f21bfb3740a8a9cf28d0c97341b7a955152ec8](https://github.com/Tiger-ZhenghaoZeng/Continuous-IV/tree/f3f21bfb3740a8a9cf28d0c97341b7a955152ec8).

This initial import renames the driver files and their dedicated utilities and updates the corresponding `source()` references, including worker references. Statistical calculations, settings, and output filenames are retained from the sources. Utility consolidation and further corrections are separate steps.
