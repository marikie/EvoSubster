# FASTA inputs and pipeline outputs

[Back to EvoSubster](../README.md) · Run commands from the repository root.

## Use FASTA files of your choice

```bash
./src/sbst.sh <DATE> <ORG1_FASTA> <ORG2_FASTA> <ORG3_FASTA> <ORG1_GFF|NO_GFF_FILE> [--org2-gff PATH] [--org3-gff PATH] [--out-dir PATH] [--train-cache-dir PATH] [--accession-ids ACC1 ACC2 ACC3] [--thread N] [--idt-only]
```

- Provide paths to the FASTA files.
- When reusing `last-train` cache files with custom FASTA names, provide the
  exact versioned NCBI accessions through `--accession-ids`; otherwise cache
  reuse is enabled only when all three filenames begin with a versioned
  `GCA_...` or `GCF_...` accession.
- Supply the outgroup GFF path or use `NO_GFF_FILE`.
- Ingroup annotations default to `NO_GFF_FILE`. Supply annotation paths explicitly with
  `--org2-gff PATH` / `--org3-gff PATH` to specify another file, or
  `NO_GFF_FILE` as the option value to skip that species explicitly.
- `--out-dir`, `--thread`, and `--idt-only` behave the same as in the download wrapper.

This script:

- Computes GC content for all three genomes.
- Computes coding region percentage for each genome with a GFF annotation:
  the union length of CDS regions divided by the whole FASTA length (including
  N and unannotated contigs), multiplied by 100. Overlapping annotations,
  including alternative isoforms and opposite strands, count each position once.
  FASTA IDs (the first whitespace-delimited header token) must match GFF IDs;
  invalid CDS coordinates or missing IDs stop the pipeline.
  Results are written to
  `statistics/misc/{org_short}_codingRegionPercentage_{date}.out`, including
  in `--idt-only` mode. Non-empty results are reused on reruns; absent GFFs are
  skipped. This metric can also be run independently:
  `python3 src/metrics/coding_region_percentage.py genome.fna genomic.gff`.
- Runs `last_train.sh` on every pair of the three species to calculate their substitution percent identity.
- Produces paired `one2one` alignments for `org1` vs `org2` and `org1` vs `org3`.
- Builds a separate `RY128` LAST database for these close-genome alignments,
  following LAST's whole-genome recipe and reducing repeat-driven memory use.
  Set `LASTDB_ALIGNMENT_SEED=RY4` only when greater sensitivity for more distant
  genomes is needed and sufficient memory is available. `LASTAL_QUERY_BATCH_SIZE`
  (default `1M`) and `LASTAL_SPLIT_MEMORY` (default `8T`) are also configurable;
  the pipeline fails instead of accepting an alignment if LAST reports that a
  sequence was skipped because the split-memory limit was too low.
- Joins the MAFs into a three-way alignment.
- Calls Python utilities to count DNA-base substitutions and create TSV summaries.
- Uses the outgroup GFF, when available, to cut CDS regions, count DNA-base substitutions and generate non-coding TSV summaries.
- Invokes `generate_graphs.sh` to render R visualizations.

## Outputs

Results reside under:

```
<out_dir>/<name1>_<ACC1>__<name2>_<ACC2>__<name3>_<ACC3>/<DATE>-<run-key-prefix>/
├── intermediateFiles/       # MAF and LAST training files
├── figs/
│   ├── <ORG2>/singlenuc/{ratio,log-ratio,count}/
│   ├── <ORG2>/dinuc/
│   ├── <ORG3>/singlenuc/{ratio,log-ratio,count}/
│   └── <ORG3>/dinuc/
└── statistics/
    ├── <ORG2>/{singlenuc,dinuc}/
    ├── <ORG3>/{singlenuc,dinuc}/
    └── misc/
```

The three names follow outgroup, ingroup 1, ingroup 2 order, using existing full
organism metadata or the local FASTA parent directory. Names are made safe for
ASCII filenames; complete versioned accessions are retained. Without an accession,
`local-<first 12 FASTA SHA256 characters>` identifies the input in the directory
name. Long names are shortened equally to fit the filesystem component limit
(at most 255 bytes); accession tokens and the run label are never shortened.
The run-key prefix starts at 12 characters and grows if an occupied run has a
different full key. Full content and settings hashes remain in the manifest.

Existing saved results stay in place. A matching full run key and exact DATE label
resumes its existing directory, including the previous hashed layout, even when
display names or FASTA paths change. Multiple physical matches are an error.
Changed input contents, annotations, or effective settings create distinct runs;
one readable trio directory can therefore contain several full trio identities.

Representative outputs include:

**`intermediateFiles/`**

- `*.train`: substitution percent identity estimates from `LAST` (see [last-train](https://gitlab.com/mcfrith/last/-/blob/main/doc/last-train.rst?ref_type=heads))

**`statistics/misc/`**

- `*_gcContent_*.out`: whole-genome GC content for each FASTA
- `*_sbstRatio*.out`: single-base substitution percentages without considering neighboring bases (see `src/metrics/subRatio.py`)

**`statistics/<ORG>/singlenuc/`**

- `*.tsv`: single-base substitution counts
- `*_ncds.tsv`: non-coding-region variant of the above (only when a GFF is provided)

**`statistics/<ORG>/dinuc/`**

- `*_dinuc.tsv`: dinucleotide substitution counts
- `*_dinuc_ncds.tsv`: non-coding-region variant of the above (only when a GFF is provided)

**`figs/<ORG>/singlenuc/ratio/`** and **`figs/<ORG>/singlenuc/log-ratio/`**

- `*_norm.pdf`: single-base substitutions normalized by original trinucleotide counts
- `*_logRatio.pdf`: log₂ enrichment of substitution rates relative to the overall mean of the substitution rates across all substitution types

**`figs/<ORG>/dinuc/`**

- `*_dinuc*.pdf`: normalized dinucleotide substitution counts by original tetranucleotide counts

Re-running the same command resumes verified completed stages. Output existence
alone is insufficient; the manifest and recorded hashes must validate.
