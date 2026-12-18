# Pipeline regression checks

[Back to EvoSubster](../README.md) · Run commands from the repository root.

Run the LAST-option, resume CLI, counting, and check-runner unit tests from `test/`:

```bash
rtk proxy bash -c 'source .venv/bin/activate && cd test && python3 -m unittest test_last_options test_resume_cli test_codex_checks test_single_sbst_2TSVs test_single_sbst_2TSVs_errprob test_subRatio'
```

Queue a full pipeline regression run, then inspect its status:

```bash
rtk proxy bash -c 'source .venv/bin/activate && python3 .codex/scripts/codex_checks.py --queue-pipeline'
rtk proxy bash -c 'source .venv/bin/activate && python3 .codex/scripts/codex_checks.py --status'
```

Each run verifies the frozen local inputs for GCA_907165135.1 (outgroup),
GCA_004367875.1, and GCA_004367855.1 under `test_genomes/regression-20261031/`
against the manifest in `test/fixtures/pipeline_counts/20261031101732/`, including
all four input SHA256 hashes and FASTA record order. Missing or modified inputs
fail verification. The worker runs `sbst.sh` directly with the outgroup GFF,
eight threads, and explicit `--lastdb-options '-uRY4'`, using isolated results,
databases, and training caches under `tmp/codex-checks/`. It has a 600-second
pipeline timeout. Success requires
both a zero pipeline exit code and byte-for-byte equality of all eight counting
TSVs against the frozen October 31, 2026 results in
`test/fixtures/pipeline_counts/20261031101732/`, covering single-base and
dinucleotide counts for both ingroups, for all regions and non-CDS regions. A missing GFF prevents the required non-CDS results from passing.
Only the date in output filenames is mapped to the baseline date; file contents,
row order, and line endings must match exactly.

`queued` and `running` indicate pending validation. Completed results include
`pipeline_exit_code`, the combined `exit_code`, and `counting_comparison` in the
status output and per-run `result.json`. The pipeline log contains file-level
results and unified diffs for mismatches. Pipeline failures and timeouts fail the
check and skip comparison. Historical expectations are never updated automatically;
changes from those results are reported as failures.

The supplied `.codex/hooks.json` queues these checks after relevant edits when
trusted and enabled in Codex. Manual invocation works without enabling hooks.
