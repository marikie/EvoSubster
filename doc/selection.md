# Newick trio selection

[Back to EvoSubster](../README.md) · Run commands from the repository root.

## Prepare the tree

Tree leaves must contain accession-free complete NCBI taxon names, with spaces
encoded as underscores. Keep subspecies, strain, and informal identifiers; for example,
`Chaunax_sp._Z400` is read as `Chaunax sp. Z400`. A terminal assembly accession
is not accepted by Stage 0.

Convert a legacy tree whose leaves end in a versioned GCA/GCF accession before
running the pipeline:

```bash
python3 src/select/strip_newick_accessions.py \
  --input path/to/legacy-tree.nwk \
  --output path/to/accession-free-tree.nwk
```

The converter removes only a terminal `_GCA_...version` or
`_GCF_...version` suffix from leaf labels. Leaves that are already
accession-free are retained and reported as warnings. Existing output files are
not overwritten unless `--force` is supplied, and the input file itself is
never overwritten.

```bash
./src/sbst_fromDwl.sh \
  --tree path/to/accession-free-tree.nwk \
  20260801
```

## Choose one assembly per taxon

Stage 0 queries each complete leaf taxon with exact NCBI taxon matching, so a
subspecies or strain is not silently merged into its parent species. It
discovers all current non-MAG NCBI assemblies for every taxon on the tree and
records the versioned `GCA_...version` or `GCF_...version` accession.
It then uses a two-phase selection:

1. Exclude non-current, NCBI-atypical, ANI-Failed, unsupported hybrid/alternate
   haplotype/unresolved-diploid, and optional relative-contig-N50 gate failures.
2. Rank eligible assemblies by NCBI metadata. For eukaryotes, the order is
   annotated NCBI Reference, unannotated NCBI Reference, annotated RefSeq,
   other annotated assemblies, then the metadata fallback. For the other
   profiles, the first phase retains up to three candidates per species,
   prioritizing eligible NCBI References. The prokaryote profile then ranks
   them by ANI status, CheckM completeness, CheckM contamination, and
   assembly metrics.

NCBI annotation BUSCO values and paired GCA/GCF accessions are recorded in
the candidate audit.

Selection uses NCBI metadata only. External assembly QC tables and manual
QC overrides are no longer supported. To filter by assembly contiguity, set
`--min-rel-contig-n50` to the minimum ratio of contig N50 to total ungapped
length. The default of 0 disables this filter.

## Select trios by identity

The default `--ingroup-pairing matching` pairs the closest sisters first,
using each ingroup at most once. Use `--ingroup-pairing all` to consider
every pair. `--max-outgroup-tries` defaults to 5 per pair.

Identity comes from the second-to-last `# substitution percent identity:`
entry in each LAST training file. See [LAST settings](alignment.md) for
validation and migration of older results.

Identity conditions can be configured independently:

| Option | Default | Requirement |
| --- | --- | --- |
| `--ingroup-idt-threshold N` | 80 | Ingroup–ingroup identity must be greater than N. |
| `--outgroup-idt-threshold N` | 80 | Each outgroup–ingroup identity must be greater than N. |
| `--min-idt-gap-between-out-in N` | 0 | Each ingroup identity minus outgroup–ingroup identity must be greater than N percentage points. |

With outgroup O and ingroups I1/I2, the two gaps are
`identity(I1,I2) - identity(O,I1)` and `identity(I1,I2) - identity(O,I2)`.
For example, 95% minus 90% is a gap of 5 percentage points; it fails a gap
threshold of 5 because the comparison is strictly `>`, as are both absolute
identity comparisons. If I1 and I2 share a genus distinct from O's genus, the
gap requirement is exempt, preserving the existing genus rule; both absolute
identity thresholds still apply. An outgroup sharing a genus with exactly one
ingroup is still excluded.

All thresholds accept finite numbers in `[0, 100]`. The existing
`--idt-threshold N` sets the common fallback for both absolute thresholds;
an explicitly specified individual threshold takes precedence regardless of
argument order. These options also work with the standalone R selector and
Python filter CLI. For example:

```bash
./src/sbst_fromDwl.sh --tree path/to/tree.nwk \
  --ingroup-idt-threshold 90 \
  --outgroup-idt-threshold 80 \
  --min-idt-gap-between-out-in 3
```

`selected_trios.tsv` records the resolved thresholds in
`ingroup_idt_threshold_value`, `outgroup_idt_threshold_value`, and
`min_idt_gap_between_out_in_value`; `idt_gap_12` and `idt_gap_13` record the two
gaps (slot 1 is the outgroup). `idt_gap_condition` records whether both gaps
strictly pass, and `idt_gap_exempt` records the genus exemption. Existing
`identity_condition_met` now evaluates the configured gap (equivalent to the
original strict ordering at default 0); `idt_threshold_condition` evaluates
both resolved absolute thresholds. The legacy `idt_threshold_value` column
continues to record the common fallback. Report commands retain their existing
common threshold and zero-gap behavior; their CLI is unchanged.

## Inspect selection outputs

Stage 0 writes the following audit files under
`<out-dir>/trio_selection/`:

- `assembly_metadata.tsv`: raw NCBI candidate metadata.
- `assembly_candidates_audit.tsv`: every candidate with its exclusion reason,
  selection profile, final rank where applicable, and selection basis.
- `selected_assemblies.tsv`: the one assembly passed to Stage 1 for each species.

Tree outputs are written in the same directory:

- `pruned_tree.nwk`: the Stage 0 tree with one assembly per species and tip
  labels in `<tip>_<accession>` format, such as
  `Takifugu_rubripes_GCA_901000725.3`.
- `pruned_tree.pdf`: the Stage 0 tree plotted with the same accession labels.
- `selected_trios.nwk`: the Stage 0 tree with `_trio<k>_<role>` appended to each
  trio member's accession label, where `k` is the 1-based selected-trio row
  number and `role` is `out`, `in1`, or `in2`. Shared tips concatenate suffixes
  in trio order, such as `_trio1_out_trio2_out`; other tips keep their base labels.
- `selected_trios.pdf`: the tree with colored stars marking trio members,
  open circles marking outgroups, and a species legend. Outgroup labels show
  `T<k>` followed by outgroup–in1, outgroup–in2, and in1–in2 sequence percent
  identities, in that order, rounded to the nearest integer with .5 rounded up
  (for example, `T1 81% 82% 92%`). The stored identity values retain their precision.
  Ingroup labels are `T<k>.1` for in1 (genome2) and `T<k>.2` for in2 (genome3).
  A key below the title illustrates the circled star for outgroups and plain star
  for ingroups, and explains the three identity values and their rounding.
  The title reports the selected trio count. Below it, **Command** records the
  actual `Rscript` invocation, followed by all effective CLI settings (including
  defaults), grouped as **Effective selection settings**, **Runtime**, and
  **Paths**. The command includes only the supplied arguments, with shell quoting
  where needed; pipeline tree mode records its underlying R invocation.
  Values are marked `[specified]`, `[default]`, `[from --idt-threshold]`, or
  `[derived from --out-dir]`. Supplying a value equal to its default still marks
  it as specified. The run date and automatic train-cache path show their actual
  resolved values. Selection conditions use strict `>` and give the gap in
  percentage points; the genus exemption is stated explicitly. False flags show
  `off`. The listed values come from the R CLI.
  Long commands and paths wrap to the page width, and the page height/top margin
  grow to fit the settings without reducing the tree area. Direct calls to the
  plotting helper without execution metadata display `not recorded`.
  Existing PDFs are unchanged until regenerated. The TSV threshold records and
  selection rules are unchanged, and threshold records are not required to plot.
  Shared tips display each trio's annotation in order, and the page widens to
  accommodate the annotations. Tips outside every trio are gray.

Both PDFs are written with `cairo_pdf()`, so the font is embedded and the text
stays crisp when zoomed in any viewer (a plain `pdf()` leaves Helvetica
non-embedded, and some viewers substitute a blurry fallback). This requires an
R build with cairo support (`capabilities("cairo")` must be `TRUE`).

The Stage 0 tree files are also written by `trio_selection.R --dry-run`.
The Stage 1 tree files are written only for non-dry-run selections containing
at least one trio. Once the Stage 0 outputs have been written, any Stage 1 tree
files left by a previous run in the same directory are removed, so a `--dry-run`
or a run selecting zero trios never leaves stale `selected_trios.nwk`/`.pdf`
behind.

## Keep or remove unused data

After `selected_trios.tsv` is finalized, tree mode removes only genome artifacts,
train files, and LAST database directories that were created by the current
selection run and belong to accessions absent from every selected trio.
Pre-existing data, selected-accession data, and
selection audit tables are retained. Cleanup decisions are recorded in
`<out-dir>/trio_selection/cleanup_unused_species.tsv`.

Use `--keep-unused-species-data` to disable current-run artifact tracking and
cleanup for debugging. Cleanup is enabled by default in both direct
`trio_selection.R` runs and wrapper tree mode. Any unsafe path or incomplete
deletion makes trio selection fail before downstream `sbst.sh` runs begin.

## Run previously selected trios

Pass a selection table directly to run its trios through alignment, substitution
counting, and graph generation, without repeating tree selection:

```bash
bash src/sbst_fromDwl.sh \
  --trios results/example/trio_selection/selected_trios.tsv
```

Successful tree selections now save `selection_run.json` beside the TSV. This
also works when running `src/select/trio_selection.R` directly. The record stores
the date, absolute genome/output/cache paths, thread count, all four LAST option
strings, and the effective defaults for `LASTDB_ALIGNMENT_SEED`,
`LASTAL_QUERY_BATCH_SIZE`, and `LASTAL_SPLIT_MEMORY`. For a standalone selector,
the pipeline output root is the parent of its selection output directory.
Failed selection or cleanup, and `--dry-run`, leave no resume record from that
attempt or a previous attempt.

`--trios` automatically loads `selection_run.json` from the TSV's directory.
Explicit CLI arguments override saved settings; saved settings override the
current environment and ordinary defaults. The resolved paths, date, thread
count, and configuration source are printed at startup. `--force` and
`--idt-only` are never restored automatically; request them explicitly if needed.

The table requires the named columns `out_acc`, `in1_acc`, and `in2_acc`, in any
order, containing versioned GCA/GCF accessions. Other columns are ignored, so both
the full selection report and a hand-written three-column TSV work. Detailed
identity and decision columns remain in the selection report for inspection;
they do not trigger re-selection. Each row must contain three distinct accessions.
All rows are checked before running any trio. Blank lines are ignored, and an
empty table finishes successfully without running analysis.

For an older TSV without saved settings, specify a run date and paths (use the
original date to resume existing pipeline outputs):

```bash
bash src/sbst_fromDwl.sh --trios path/to/selected_trios.tsv 20260818 \
  --genome-dir genomes --out-dir results/example \
  --train-cache-dir results/example/trio_selection/train_cache --thread 8
```

The date is required without saved settings to choose the pipeline output run.
Training caches use date-free accession-pair names and can be reused across dates.
Supply any original custom LAST options as well. Missing or direction-incompatible
training caches are recomputed by the existing pipeline.

To use a moved configuration or override settings explicitly:

```bash
bash src/sbst_fromDwl.sh --trios path/to/subset.tsv \
  --selection-config results/example/trio_selection/selection_run.json \
  --out-dir results/new-run
```

Saved paths remain absolute when a TSV/configuration is moved; override directory
options if the data have moved too. Malformed configuration files are errors.
Existing LAST compatibility checks still apply: changing thread counts or LAST
settings may require separate output and training-cache directories.
Trio runs execute sequentially and continue after a failure. The final summary
lists each trio as `OK` or `FAILED`; any failed trio makes the command exit nonzero.
Graphs are written under `<out-dir>/<trio>/<DATE>-<run-key-prefix>/figs/`. Multi-trio aggregate
reports remain a separate command. `--trios` cannot be combined with `--tree` or
the three positional accessions; `--selection-config` requires `--trios`.
