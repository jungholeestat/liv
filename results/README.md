# Results

Generated simulation outputs go under `results/simulations/<simulation-name>/`. Each driver creates its own directory.

Imported application reference files retain their original filenames under:

- `results/applications/nicu/routput/`: cached LIV, complier-class, threshold, density, and bandwidth results.
- `results/applications/nicu/figures/`: the supplied figure PDFs and newly generated application figures.
- `results/applications/nicu/parts/`: intermediate estimation jobs, created when needed.

All application files currently in the repository were preserved during reorganization. The original import still lacks `data/pa_data_overall_synthetic.csv` and `routput/Bounds-Est.RData`; moving the files did not supply these missing assets. Their intended locations are `applications/nicu/data/pa_data_overall_synthetic.csv` and `results/applications/nicu/routput/Bounds-Est.RData`.

Use `NICU_OUTDIR`, `NICU_PARTDIR`, and `NICU_FIGDIR` to direct an application run to separate output directories. Keep synthetic or experimental runs separate from the imported reference results.
