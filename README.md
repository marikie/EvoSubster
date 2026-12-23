![logo](./doc/figures/EvoSubsterLOGO_1_rect.png)

# Let's investigate evolutionary substitution trends across diverse taxonomic groups ─=≡Σ((( つ•̀ω•́)つ !

## Introduction

EvoSubster analyzes single-base and dinucleotide substitution trends across diverse organisms while accounting for neighboring bases. Provide three closely related genomes (we recommend >80% sequence identity): species A as the outgroup and species B and C as the ingroups. The pipeline downloads their genomic FASTA files and, when available, gene annotations.

Pairwise alignments are generated between _Species A_ vs _Species B_ and _Species A_ vs _Species C_ with LAST, merged into a three-way alignment, and examined under a parsimony model. The downstream Python and R utilities summarize substitution patterns and render publication-ready plots.

Single-base substitution rates are computed in trinucleotide context, requiring that the two flanking bases are conserved across all three genomes while only the central base changes. Double-base substitutions are analyzed in tetranucleotide context, requiring that the two outer bases are conserved while both inner bases change.

## Prerequisites

Use Linux or WSL2 with Bash and Python 3.9 or later. Install the following
command-line tools before running the pipeline:

- [jq](https://jqlang.org) for JSON parsing
- `curl` for downloading genomes from NCBI Datasets API
- [LAST](https://gitlab.com/mcfrith/last) for alignment, built for your local CPU architecture
- [yq](https://github.com/mikefarah/yq) (Mike Farah’s v4+) for reading YAML
- [unzip](https://linux.die.net/man/1/unzip) for extracting downloaded archives
- [python3](https://www.python.org/) (3.9 or later) with the standard library
- [R](https://www.r-project.org/) (≥4.0) with packages: `stringr`, `RColorBrewer`, `showtext`, `jsonlite`, `curl`, `dplyr`, `ggplot2`, `rlang`, `sysfonts`
- For Newick tree selection only: the R package `ape` and an R build
  with cairo support (`capabilities("cairo")` must return `TRUE`).

Make sure the executables are discoverable in your `PATH`. A local LAST install
is sufficient; the core pipeline does not require a cluster scheduler or a fixed
LAST release. Scheduler scripts under `.codex/scripts/` are optional site-specific
helpers. GNU `time` is optional: when it is unavailable, staged alignments still
run and their timing records mark maximum RSS as unavailable.

## Repository Setup

```bash
git clone https://github.com/marikie/EvoSubster.git
cd EvoSubster
```

All commands below are run from the repository root. Pipeline entry points live under `src/`, alignment helpers under `src/align/`, counting scripts under `src/count/`, and R visualizations under `src/visualize/`.

## Running the Pipeline

### Start from genome downloads

Run the [cichlid example](doc/examples.md) with the outgroup first, followed
by the two ingroups. Replace `20260418` with your own run label.

```bash
./src/sbst_fromDwl.sh 20260418 GCF_007364275.1 GCA_013435755.1 GCA_015108585.1
```

The wrapper downloads genomes and available annotations from NCBI into
`./genomes`. Use `--genome-dir` to change this location or `--force` to
download the genomes again.

### Select trios from a Newick tree

Use complete NCBI taxon names as leaf labels. Replace spaces with underscores
(e.g. `Chaunax_sp._Z400`).

```bash
./src/sbst_fromDwl.sh --tree tree.nwk 20260418 \
  --out-dir results/cichlid_example
```

EvoSubster selects assemblies from NCBI metadata, downloads genomes as needed,
and runs each selected trio. By default, the ingroup identity must exceed 90%,
and both outgroup–ingroup identities must exceed 85%. The ingroup identity
must also exceed each outgroup–ingroup identity by more than 1 percentage
point, unless the ingroups share a genus distinct from the outgroup’s.

Review the selection decisions in
`results/cichlid_example/trio_selection/selected_trios.tsv`.
The [selection guide](doc/selection.md) covers legacy tree conversion,
assembly ranking, identity thresholds, and cleanup of unused downloads.

### Run previously selected trios

```bash
./src/sbst_fromDwl.sh \
  --trios results/cichlid_example/trio_selection/selected_trios.tsv
```

This skips selection and reads `selection_run.json` beside the TSV. Without
saved settings, append a run date. A custom TSV needs three columns named
`out_acc`, `in1_acc`, and `in2_acc` with versioned accessions.
[See how to override saved settings](doc/selection.md#run-previously-selected-trios).

### Use FASTA files of your choice

```bash
./src/sbst.sh 20260418 A.fa B.fa C.fa A.gff
```

`A.fa` is the outgroup genome. Its annotation file, `A.gff`, lets EvoSubster
exclude coding regions to generate non-coding spectra. If no annotation is
available, replace `A.gff` with `NO_GFF_FILE`. See [FASTA inputs](doc/pipeline.md)
for ingroup annotations and cache reuse.

Both entry points accept `--thread N` (default 8), `--out-dir PATH`
(default `./results`), and `--idt-only` to stop after identity checks.
Run either script with `--help` for all options.

## Outputs

Open `<out-dir>/<trio>/<DATE>-<run-key-prefix>/` for each run.
`figs/` contains plots for both ingroups, `statistics/` contains tables,
and `intermediateFiles/` contains alignments and LAST training files.
Browse the [example plots](doc/examples.md) or the [output file guide](doc/pipeline.md#outputs).

## Further reading

- [Configure LAST and resume alignments](doc/alignment.md)
- [Generate reports and aggregate trios](doc/reports.md)
- [Cluster spectra by shape](doc/reports.md#spectrum-shape-clustering-and-taxonomy)
- [Run PCA with identity filters](doc/reports.md#pca-with-optional-identity-thresholds)
- [Run pipeline regression checks](doc/checks.md)
