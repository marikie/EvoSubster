`../pca_2d.R` remains the CLI and sourceable entry point. It loads these modules
into the caller's environment; invoke the entry point rather than sourcing
individual modules.

- `config.R`: dependencies, constants, and CLI parsing.
- `input.R`: run discovery, manifest/TSV loading, and ordered sample collection.
- `taxonomy.R`: metadata and taxonomy labels.
- `identity.R`: the shared Python identity-filter bridge.
- `compute.R`: observed/logratio features, scaling, PCA, and cluster selection.
- `diagnostics.R`: full-PC variance, rotation, scores, sample quality and contributions.
- `palette.R`: historical hue colors in category encounter order and color-map records.
- `plot.R`: standard scatter plots, boundaries, and metric plots.
- `output.R`: result tables, loadings, and run/filter audit persistence.
- `pipeline.R`: execution order and coordination of the modules.

Sample collection updates a shared audit environment as it proceeds. The entry
point's `main()` registers an exit handler before collecting inputs, preserving
completed trio decisions even when a later input fails. Computation and plot
calls retain their original order, including random seeds.

CLI execution writes nine files under `<output_dir>/diagnostics/`: four CSVs
(`pca_variance`, `pca_loadings`, `pca_scores`, `pca_sample_metrics`) for each of
`logratio` and `observed`, plus `pca_diagnostics_settings.json`. All PCs are kept,
including numerically zero components. Loadings are rotation coefficients.
Sample tables retain input-order indices, paths, datasets, accessions, and short
names, so identical basenames from different runs remain distinguishable.

Cos-squared uses each sample's squared scores across all retained PCs as its
denominator; contributions sum to 100 percent across samples for each nonzero
PC. Zero-distance samples have `NA` cos-squared values, and numerically zero
PCs have `NA` contributions. The settings file records formulas, the eigenvalue
threshold, effective ranks, variance targets, and actual centering/scaling values
in feature order. CSVs retain round-trip numeric precision. Constant features
use scale 1 as before; globally constant and nonfinite inputs fail explicitly.

`compute_pca_diagnostics()` consumes the existing projection without changing
signs or recomputing PCA. `write_pca_diagnostics()` is an explicit export step;
calling `process_variant()` or `run_pca_for_indices()` directly still writes only
the historical plot/loadings/clustering files. Historical thesis diagnostics
are stored separately in `results/giw2026_phdThesis/pca_diagnostics/`, with hash
and coordinate verification in its settings provenance.
