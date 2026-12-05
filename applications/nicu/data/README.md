# Application inputs

The confidential `pa_data_overall.csv` is not distributed. Supply its path using `NICU_DATA`; the default location is this directory.

The original bundle also contained `pa_data_overall_synthetic.csv`, but that asset has not yet been imported into GitHub. The included `make_synthetic_data.R` derives a synthetic dataset from the confidential input and cannot generate the supplied stand-in without that input. `NICU_REAL_CSV` selects the generator's input.

Synthetic-data results are execution examples, not reproductions of the paper's empirical estimates. See the application README for the generator's limitations.
