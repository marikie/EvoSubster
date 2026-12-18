# LAST settings and alignment reuse

[Back to EvoSubster](../README.md) · Run commands from the repository root.

## Configuring LAST

Both `sbst_fromDwl.sh` and `sbst.sh` accept quoted argument strings for LAST:

```bash
bash src/sbst_fromDwl.sh \
  20261028 GCA_907165135.1 GCA_004367875.1 GCA_004367855.1 \
  --thread 8 \
  --lastdb-options '-uRY4' \
  --lastal-options '-H2 -C1' \
  --last-train-options '--sample-number=1000' \
  --last-split-options '-m0.1'
```

Each `--*-options` may appear once; an empty string adds nothing. Values use
shell-style quoting, including quotes around a value containing spaces, but are
passed as argument arrays without shell expansion or evaluation. Additional
arguments naming files should use absolute paths, since pipeline stages run from
their output or database directories. Additional
settings override matching defaults and the existing `LASTDB_ALIGNMENT_SEED`,
`LASTAL_QUERY_BATCH_SIZE`, and `LASTAL_SPLIT_MEMORY` environment settings.
The defaults remain unchanged when no options are supplied. Boolean defaults
such as `last-train --revsym` remain enabled.

`--lastdb-options` applies to both training and alignment databases.
`--last-train-options` also applies during tree selection; all four option strings
are inherited by the selected trios. `--last-split-options` applies to the external
`last-split -r` step; lastal's embedded splitter is configured via `--lastal-options`.
`maf-sort`, `maf-join`, and `maf-linked` keep their existing settings.

`--thread` controls database construction and training, and supplies the default
`lastal` concurrency. Use `--lastal-threads N` to change only `lastal`. A conflicting
`-P` inside `--lastal-options` is rejected when an explicit lastal thread setting
is present. Options that replace pipeline inputs, the trained parameter-file
connection, required MAF output, or alignment direction are rejected before
downloads. The option parser checks supported LAST arguments; the installed LAST
commands validate their parameter values.

Effective settings, ordered input SHA256 hashes, assembly versions, stage completion,
and relative artifact paths are saved in `metadata/metadata_manifest.json` (schema 2).
Run and training cache keys include content, direction, effective LAST settings,
threads, and algorithm/tool versions. Different inputs or settings allocate different
keys automatically. Existing unverified outputs and legacy manifests are rejected;
rerun old analyses into a new output directory. Folder names are display/storage
choices, never assembly or artifact identities. FASTA record order is preserved.

Reports, PCA, and trio aggregation consume completed schema-2 manifests and recorded
artifact paths. Moving or renaming a whole run preserves its meaning. Training-only
runs record `identity_complete` and are excluded from complete-analysis reports.
Analytical identity always uses the **penultimate** occurrence of
`# substitution percent identity:` in each `.train` file. At least two markers
are required; an invalid penultimate value is rejected without falling back to
the final or earlier value. The final LAST parameter/score-matrix block is still
validated independently and used unchanged for alignment. New train artifact
records and selection/report/PCA/link audits identify this rule as
`identity_source: last-train-penultimate`.

Older v2 manifests stored the final identity. Normal readers do not silently
change those records; they fail with an explicit migration command. To migrate
one existing run (including an `identity_complete` run):

```bash
python3 src/lib/run_manifest.py migrate-identity /path/to/run
```

Migration takes the pipeline's `.run.lock` nonblockingly, validates the existing
status, all recorded hashes, training blocks, and (for completed runs) required
plots, then backs up the original manifest alongside it as
`metadata_manifest.json.before-penultimate-<sha256>.bak`. Only the train
`identity_percent` and `identity_source` metadata are atomically updated.
Re-running migration is a validated no-op. Raw `.train`, alignment/count
artifacts, options, status and historical selection provenance remain unchanged.
Migration does **not** reselect trios or regenerate PCA/report/link outputs;
rerun those analyses explicitly with the new analytical identities as needed.
No batch migration is performed automatically.

Plotting requires Courier Prime (weight 700) and Roboto (regular and bold).
Set `EVOSUBSTER_FONT_CACHE` to a writable reusable font directory; by default it is
`~/.cache/evo-subster/fonts`. Missing faces are downloaded from Google Fonts and
validated before plotting. An unavailable required font or failed plot makes the
pipeline fail. PDFs are generated privately and published after the full set succeeds.

Overall substitution ratios exclude columns containing gaps or ambiguous bases in
any of the three genomes. DBS tests use a categorical goodness-of-fit null with
nine original double substitutions equally probable, preserving reverse-complement
folding multiplicities. Low expected counts use multinomial Monte Carlo with
10,000 replicates and seed 1.

## Resuming and reusing alignments

Both pipeline entrypoints accept these controls. Each option may appear once;
value options accept either `--name VALUE` or `--name=VALUE`. Command-line values
override their environment equivalents.

| Option | Default | Environment equivalent |
| --- | --- | --- |
| `--lastal-threads N` | `--thread` | `LASTAL_THREADS` |
| `--alignment-mode streaming\|staged` | `streaming` | `LASTAL_PIPELINE_MODE` |
| `--reuse-from PATH` | Current output only | `EVOSUBSTER_REUSE_FROM` |
| `--reuse-last-version same\|allow-existing-pairs` | `same` | `EVOSUBSTER_REUSE_LAST_VERSION` |
| `--reuse-plan` | Run the pipeline | `EVOSUBSTER_REUSE_PLAN=1` |

For an interrupted run, repeat its original command with the same label, inputs,
settings, and output root. For example, run this command again after interruption:

```bash
./src/sbst.sh run1 genomes/outgroup.fa genomes/ingroup1.fa genomes/ingroup2.fa \
  NO_GFF_FILE --out-dir results --thread 8
```

Verified completed pair alignments and sealed staged checkpoints can be reused.
Incomplete files are not completion evidence. Input contents, directed pair order,
effective alignment settings, and recorded hashes determine eligibility; labels,
display names, and directory names do not establish identity.

Use `--reuse-from` to look for compatible results outside the destination. The
source must already exist and can be a result root, an individual date/run
directory, or a run directory that has been moved or renamed. For example:

```bash
./src/sbst.sh run2 genomes/outgroup.fa genomes/ingroup1.fa genomes/ingroup2.fa \
  NO_GFF_FILE --out-dir results-new --reuse-from results

# Narrow discovery to one old run, including a moved or renamed directory.
./src/sbst.sh run2 genomes/outgroup.fa genomes/ingroup1.fa genomes/ingroup2.fa \
  NO_GFF_FILE --out-dir results-new --reuse-from /data/renamed-run
```

The default `--reuse-last-version same` requires the recorded LAST version to
match the installed tools. To permit verified completed pair alignments and
training profiles from another LAST version, explicitly select
`--reuse-last-version allow-existing-pairs`. Imported outputs retain their source
provenance. Old LAST databases are never imported, and unfinished alignment stages
cannot cross LAST versions. All newly computed work uses the installed tools.

Preview reuse decisions before starting a new run:

```bash
./src/sbst.sh run2 genomes/outgroup.fa genomes/ingroup1.fa genomes/ingroup2.fa \
  NO_GFF_FILE --out-dir results-new --reuse-from /data/old-results/trio/run1 \
  --reuse-last-version allow-existing-pairs --reuse-plan
```

`--reuse-plan` reports candidate reuse and reasons for rejection without creating
output, downloading genomes, or running alignment/counting/plotting work. For the
download wrapper, genomes must already be available locally for a full preview.
Remove `--reuse-plan` to execute the reviewed command. Reuse validates the source
again at execution time.

`--alignment-mode staged` writes and seals the embedded-split MAF before running
the reverse splitter, then records later completed stages separately. This reduces
overlap between processes and lets a later attempt resume verified checkpoints.
It needs extra disk space for intermediate MAFs. `--lastal-threads 1` can further
limit concurrency while keeping database/training threads at `--thread`:

```bash
./src/sbst.sh run2 genomes/outgroup.fa genomes/ingroup1.fa genomes/ingroup2.fa \
  NO_GFF_FILE --out-dir results-new --thread 8 --lastal-threads 1 \
  --alignment-mode staged --reuse-from results
```

Neither staged execution nor fewer threads guarantees that a large query fits in
memory. Per-stage timing and maximum RSS are diagnostic records; RSS is marked
unavailable when GNU `time` cannot be used.

Tree-mode reuse previews do not run selection or assume that old selection output
matches the current tree. Use `--trios path/to/selected_trios.tsv --reuse-plan`
to preview an explicitly selected set of trios without downloading inputs.
