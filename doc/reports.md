# Reports and comparative analyses

[Back to EvoSubster](../README.md) · Run commands from the repository root.

## Generating Reports

Figure exports use transparent backgrounds while preserving data fills. PDF
previews in reports additionally require `pdftocairo` (Poppler) to preserve
transparency; a missing renderer produces an explicit preview diagnostic.
The rendered transparency regression (`test/test_transparent_figures.py`) also
uses Python `Pillow`, plus the spectrum-shape R dependencies listed below.


`src/report/` aggregates the TSV/statistics outputs of one or more pipeline
runs into a single rendered report (Word, PDF, or HTML).

### Report a single lineage or trio

```bash
./src/report/run_report.sh <input_dir> [--idt-threshold FLOAT] [--json PATH] [--use-filtered] [-o OUTPUT] [-f FORMAT] [--collect-only]
```

`input_dir` is a lineage root (`results/<lineage>`) or a single trio root
(`results/<readable-trio>` or an existing `results/<trio-key>`). This runs `collect_run_summary.py`, which
gathers run metadata into a JSON summary (default:
`<input_dir>/<name>_summary.json`), then `render_report.sh`, which renders it
via R Markdown.

The species overview includes **Coding Region (%)** when the metric is
available; missing annotations and older runs display `—`. To include newly
calculated metrics, run `run_report.sh` again to refresh the JSON summary.

- `--idt-threshold` filters trios by percent identity (default: `80.0`).
- `--use-filtered` renders from the identity-filtered JSON
  (`_filtered.json`) instead of the full summary.
- `-f, --format` sets the rmarkdown output format (default: `word_document`;
  also accepts `pdf_document`, `html_document`).
- `-o, --report-output` sets the rendered report's filename.
- `--collect-only` runs only `collect_run_summary.py` and skips rendering.

To re-render a document from an existing JSON summary without recollecting:

```bash
./src/report/render_report.sh -j <summary.json> [-o OUTPUT] [-f FORMAT]
```

### Aggregate trios from multiple lineage roots first

```bash
./src/report/link_trio_dirs.sh --output-dir OUTPUT_DIR INPUT_DIR [INPUT_DIR...]
```

The utility supports both completed v2 analyses and legacy trio directories.
For v2, the link points to the latest completed run selected by recorded
`trio_key` and `created_at`, with normal manifest/content validation.
For legacy inputs, each lineage root's immediate trio directories must match
`<name>1_<name>2_<name>3` (a trio directory can also be passed directly).
The latest numeric 8- or 14-digit dated run supplies its relative metadata and
penultimate LAST identities (with complete final parameter blocks), while the link points to the **trio
directory**. `bench_*`, `archive`, `tmp`, and `pca_*` directories are not legacy
trio candidates. Stale absolute paths in legacy metadata are ignored.
Unsupported explicit manifest schemas and ambiguous training files fail clearly.
Legacy support here does not change the manifest requirements of other tools.

All identity conditions are optional and disabled unless specified:

| Option | Required condition |
| --- | --- |
| `--idt-threshold N` | Common absolute identity lower bound for ingroup and outgroup pairs. |
| `--ingroup-idt-threshold N` | Ingroup identity strictly greater than N. |
| `--outgroup-idt-threshold N` | Both outgroup–ingroup identities strictly greater than N. |
| `--min-idt-gap-between-out-in N` | Ingroup identity minus each outgroup–ingroup identity strictly greater than N percentage points. |

Individual bounds override the common bound regardless of argument order.
All values must be finite and in [0,100]; equality fails. As with PCA, the gap
condition alone is waived for same-genus ingroups with a different-genus
outgroup. Absolute lower bounds remain mandatory. Missing genus information
prevents the waiver, and missing/invalid identities required by an active
condition exclude the trio with a recorded reason.

To start a new collection containing only trios that pass these conditions:

```bash
./src/report/link_trio_dirs.sh \
  --output-dir results/giw2026_idt90_80_gap3 \
  --ingroup-idt-threshold 90 --outgroup-idt-threshold 80 \
  --min-idt-gap-between-out-in 3 \
  results/cnidaria results/fungi results/oomycota results/phaeophyceae \
  results/porifera results/arthropoda results/apicomplexa
```

Thresholds control which new links are added. Existing correct included links
are reused. Existing correct links excluded by the current conditions, and links
outside this invocation's input set (including dangling links), are retained
unchanged. The output may therefore contain links from earlier runs that do not
pass the current conditions. A fresh output directory is optional if an exact
selection is desired. Links are never removed or replaced.

Before any writes, the command still rejects conflicting source names and
same-name destination entries pointing to another source, including dangling
links, files, and directories. These errors leave the whole destination
unchanged. The output cannot also be an input and is excluded from discovery
when nested inside an input. Duplicate identical inputs are safe. An invocation
where all input candidates are excluded is valid, including with existing links.

After successful preflight, `link_run_settings.json` records requested/effective
thresholds, disabled conditions, strict comparison and percentage units, genus
waiver rule, roots, timestamp and created/reused/excluded counts.
`preserved_existing` counts existing links retained because they are excluded or
outside the input set, counting each link once and excluding qualifying reused
links; this count is also printed to stdout.
`link_trio_filter.csv` records each candidate's layout, selected run, link target,
identities, gaps, genera, per-condition statuses, waiver, inclusion and reason.
`included` means the input candidate passes this invocation's conditions, even
if an excluded link already exists. `link_action` records `created`, `reused`,
`kept_existing` (excluded existing link), or `skipped` (excluded absent link).
Outside-input links have no CSV rows. These fresh records overwrite the previous
records and are also written when all candidates are excluded.

## Compare substitution spectra

### Spectrum shape clustering and taxonomy

`src/visualize/spectrum_shape.R` generates a dendrogram heatmap, UMAP plots colored
by taxonomy and cluster, and representative 96-channel spectra with median/IQR.
It requires R packages `argparse`, `jsonlite`, `cluster`, `ggplot2`, `uwot`,
`ComplexHeatmap` (Bioconductor), and `circlize`.

```bash
Rscript src/visualize/spectrum_shape.R results/all \
  --taxonomy-levels phylum,class,order --clusters auto --random-state 42
```

The default v2 input mode requires completed manifests with verified artifacts.
Use `--input-mode legacy` for existing result folders without v2 manifests.
In v2 mode, latest completed runs are selected by the shared manifest helper. Noncoding channels are the default; pass
`--tsv-pattern '*.tsv'` for genomic channels. Taxonomy is annotation only and missing
labels become Unknown, without downloads. Each ingroup/run remains a separate sample.
No genus/identity filter is applied.

The log2 ratio matches the existing bar plot: rate divided by the arithmetic mean
of positive rates, then log2. Samples with any zero, invalid, missing, or duplicate
channel are excluded without pseudocounts; inspect `exclusions.csv` and
`taxonomy_counts.csv` for resulting sample loss. The 96 columns retain the six
substitution classes and 16 contexts, without column standardization.

Default clustering uses Euclidean distance and Ward D2; `--method correlation`
uses 1-Pearson correlation and average linkage. Auto selects the best mean
silhouette across 2 through min(10,n-1); change the cap with `--max-clusters` or
choose `--clusters N`. Two samples or all-zero distances default to one cluster.
UMAP is skipped below four samples; its coordinates never determine clusters.
Fixed seed and single-threaded UMAP permit repeatable comparisons within an environment.

Output defaults to `<INPUT_DIR>/spectrum_shape`; use `--output-dir` to select a
fresh empty directory for each run. PDF/PNG figures share scales, accompanied by
CSV matrices, assignments, distances, scores, medoids, summaries, taxonomy
composition, and UMAP coordinates. Settings and package versions are recorded.
The dendrogram represents spectral similarity, not evolutionary ancestry.
Existing PCA and bar-plot scripts are unchanged.

If dependencies are installed in the project-local R library, invoke with
`R_LIBS="$PWD/.venv/spectrum-shape-r-library" Rscript src/visualize/spectrum_shape.R ...`.
On R 4.1, compatible versions include ComplexHeatmap 2.10.0, GlobalOptions 0.1.2,
circlize 0.4.16, and GetoptLong 1.0.5; newer releases can require a newer R version.

Legacy results can be read directly without v2 manifests. For the benchmark runs
linked under `results/all`, choose the region explicitly:

```bash
env R_LIBS="$PWD/.venv/spectrum-shape-r-library" \
  Rscript src/visualize/spectrum_shape.R results/all --input-mode legacy \
  --run-pattern "bench_*" --region whole \
  --output-dir results/all/spectrum_shape_bench_whole
```

Use `--region noncoding` and a different output directory for noncoding spectra.
The default region is noncoding in both modes. The older `--tsv-pattern` option
remains an alias (`*.tsv`: whole; `*_ncds.tsv`: noncoding); conflicting explicit
region and pattern selections are rejected. There is no fallback across regions.
Legacy mode follows trio links once, selects the newest matching run by its
8-digit date, and reads only direct files in `statistics/singlenuc/`. A filename
containing `ncds` means noncoding; `_maflinked` does not influence selection.
Metadata identifies ingroups, including `cds_from_<short_name>` filenames.
Missing and ambiguous TSVs, invalid run dates and tied latest dates are audited.
Local metadata replaces stale absolute paths, missing taxonomy becomes Unknown,
and no downloads occur. `run_decisions.csv` records run selection; sample records
include input and metadata SHA256 hashes. Legacy inputs do not receive v2
completion/provenance verification. Existing v2 validation remains the default.

For a cohort containing legacy runs and newer validated v2 runs, use
`--input-mode mixed --run-pattern "bench_*"`. Matching run names may include
an optional `_HHMMSS` after the date; only the newest timestamp per trio is used.
A selection symlink can point to an unmodified v2 run. Its alias, resolved run
path and logical trio are exported separately. Selected v2 runs must validate and
have complete status; validation failure does not fall back to legacy. Missing
regions never fall back to an older run. Ordered accessions are checked against
older cohort metadata when a v2 run replaces a legacy result.

Spectrum heatmap channel labels use the standard monospace family `mono`.
Annotation colors are allocated jointly across taxonomy levels and clusters, with
known phylum colors reserved. Heatmaps and UMAPs share the mapping exported in
`annotation_colors.csv` (`level`, `label`, `color`, `identifier`); distinct level/label
pairs, including Unknown at different levels, receive distinct RGB colors. Starting
from the joint palette, deterministic replacements and swaps first reduce adjacent
annotation pairs with CIELCh hue gaps below 60 degrees, then maximize the minimum
adjacent and overall CIELab distances. Chroma below 5 is treated as achromatic and
excluded from hue comparisons. Adjacency follows the displayed taxonomy-column order
and observed category pairs; input row order does not affect the mapping. This is a
local optimization, and colors alone do not guarantee every category is distinguishable.
Heatmaps use 8 mm taxonomy strips with 2 mm gaps on a 15-inch canvas. Each contiguous
taxonomy band in clustered row order carries its identifier once at its center, using
black or white text for contrast. Clusters are shown by aligned grey `]` brackets to
the right of the full species labels, with black `Cluster 1` labels rotated 90 degrees
counterclockwise and centered on each displayed run. Labels start at 8 pt and shrink
to at least 6 pt; the canvas grows vertically when a short run needs more room.
The heatmap has no cluster color strip or cluster legend. Sorted phylum/class/order categories use P/C/O identifiers;
clusters retain their numbers with a K prefix, and other ranks use their rank name.
Taxonomy heatmap legends and all UMAP legends show `identifier: category`, without
changing analytical category names or sample IDs. The full palette, including cluster
colors, remains in `annotation_colors.csv` and the cluster UMAP.

### PCA with optional identity thresholds

PCA accepts completed v2 runs and local legacy trio collections such as
`results/all_phdThesis`. Legacy discovery uses immediate trio directories or
symlinks and their latest 8- or 14-digit numeric dated run. Analysis directories
(`pca*`, `archive`, `tmp`, and the `spectrum_shape_bench_*` outputs) and
`bench_*` runs are excluded. Legacy manifests are
normalized in memory; source data and manifests are not modified, and v2
manifest/content validation remains required.

Legacy metadata and taxonomy JSON are resolved under the selected run's local
`metadata/` directory by short name/accession, ignoring stale absolute paths.
Canonical TSVs are selected from `statistics/<short_name>/singlenuc/` or the run
root; multiple matches fail clearly. `--tsv-pattern '*.tsv'` means genomic
single-base tables named `<accession>_<short_name>_<date>.tsv`, excluding
`_maflinked`, dinucleotide and `_ncds` derived tables. The default
`'*_ncds.tsv'` selects only the corresponding noncoding canonical tables.
Identity estimates use the penultimate marker in each pair's local LAST training
file; complete final alignment parameter blocks remain mandatory. Missing or unusable selected sample inputs remain visible in
`pca_trio_filter.csv` with reasons and usable sample counts; missing local
taxonomy is reported without downloading replacements.


Each CLI run also writes full-PC numeric diagnostics under
`<output_dir>/diagnostics/`: variance/eigenvalues, rotation loadings, sample scores,
and sample cos-squared/contribution tables for both variants. Sample paths and
input-order indices preserve identity across duplicate basenames. The JSON
settings record formulas, numerical-zero handling, variance targets, and actual
preprocessing values. See [the PCA module documentation](../src/visualize/pca/README.md)
for table conventions and the separate historical thesis backfill.

`pca_2d.R` produces one logratio and one observed-frequency analysis, using the
usual output names. It no longer generates a separate `_filtered` analysis.
With no identity options, no trios are excluded by identity or genus.

All taxonomy ranks and cluster plots use the historical `scales::hue_pal()`
colors, assigned in category encounter order. Unknown uses the same palette as
other categories. Both analyses share taxonomy mappings from their common sample
order; each analysis assigns its cluster colors independently. Changing the
category count or encounter order can change colors. Exported backgrounds remain
transparent. `pca_run_settings.json` records `plot_style` with the hue method,
version, `scales` version, and actual taxonomy/cluster color mappings. Palette
assignment does not consume random numbers or change PCA or clustering.

```bash
Rscript src/visualize/pca_2d.R results/giw2026 \
  --ingroup-idt-threshold 90 --outgroup-idt-threshold 80 \
  --min-idt-gap-between-out-in 3 \
  --output-dir results/giw2026/pca_idt90_80_gap3
```

Each optional threshold uses strict `>` (equality fails). `--idt-threshold N`
sets a common absolute identity lower bound; `--ingroup-idt-threshold N` and
`--outgroup-idt-threshold N` override their respective bounds regardless of
argument order. The latter applies to both outgroup–ingroup pairs. Unspecified
conditions stay disabled. Values must be finite numbers in [0,100].
`--min-idt-gap-between-out-in N` requires both ingroup identity minus
outgroup–ingroup identity differences to exceed N percentage points.
When both ingroups share a genus and the outgroup belongs to a different genus,
only the gap condition is waived; absolute identity bounds still apply.
Missing genus information prevents that waiver. Missing or invalid identities
needed by an active condition exclude the trio. Filtering applies to both ingroup
samples together, before reading substitution TSVs.

Every run writes `pca_run_settings.json` with requested/effective thresholds,
disabled conditions, comparison rules, inputs, PCA options, timestamps, counts,
and completion status. `pca_trio_filter.csv` records each trio's identities, gaps,
genera, condition statuses (`disabled`, `waived`, `passed`, `failed`, or
`missing_identity`), inclusion decision, reason, and usable sample count.
These records are also saved if fewer than two usable TSV samples remain and
PCA exits with an error. Existing `_filtered` artifacts are retained with a
warning; use a new output directory to keep results from different runs separate.
