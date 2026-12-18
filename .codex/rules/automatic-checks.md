# Codex Automatic Checks

Project hooks are in `.codex/hooks.json`; after restarting Codex, review and trust
them with `/hooks`. Until trusted, Codex skips these hooks. Their helper is
`.codex/scripts/codex_checks.py`, using Python's standard library and Linux `flock`.

After `apply_patch` (including its Edit/Write aliases):

- Existing changed `.sh` files receive `bash -n` checks.
- Python changes under `src/count/`, `src/statistics/`, or `src/metrics/` run
  `test_single_sbst_2TSVs`, `test_single_sbst_2TSVs_errprob`, and `test_subRatio`
  from `test/`. Failures return test output and log paths to Codex. Fix these
  failures before claiming completion. The checks do not undo the edit.
- Changes under `config/`, `src/align/`, `src/count/`, `src/visualize/`, or shell
  scripts anywhere under `src/` queue a full pipeline run with a 600-second limit,
  using GCA_907165135.1, GCA_004367875.1, and GCA_004367855.1. Deleted paths also
  trigger applicable test suites; moved paths check both source and destination.

Codex must explicitly pass `--lastdb-options '-uRY4'` for every full pipeline
validation, whether started manually or by the automatic checks. The automatic
worker includes this option in its command. This overrides only the `-u` seed;
the default thread option (`-P8`) and soft masking (`-c`) remain enabled.
Normal analysis runs retain their existing default alignment seed (`RY128`).

Full pipeline regression checks use the frozen `20261031101732` baseline in
`test/fixtures/pipeline_counts/20261031101732/`, with its tracked manifest and
independent ignored inputs under `test_genomes/regression-20261031/`.
Activate `.venv` explicitly before starting checks. The worker verifies all four
input SHA256 hashes and FASTA record order, then runs `sbst.sh` directly with the
outgroup GFF, explicit `NO_GFF_FILE` ingroup sentinels, exact versioned accessions,
eight threads, and RY4. Missing or modified input must fail before execution;
never download replacement inputs, sort FASTA records, or auto-update expected
TSVs. The old 20260420 expectations and existing `test_genomes/` data stay intact.
See the active baseline's README and manifest for provenance and restoration.

Pipeline runs use separate results, database, and training-cache directories under
`tmp/codex-checks/pipeline-*/`. Existing `test_genomes/` data is never removed.
Only one pipeline worker runs per repository. Edits during a run request one
subsequent run of the latest files; continued edits can request further runs.
Logs and per-run `result.json` files are retained for inspection and are untracked.

Before declaring a relevant change validated, inspect the background result with:

```bash
rtk proxy python3 .codex/scripts/codex_checks.py --status
```

`queued` or `running` means validation is pending, not successful. Read the `log`
path on failure (exit 124 means timeout). If a worker was externally killed, a
later request can restart it; stale `running` status alone is not success.
To explicitly retry or validate edits made through shell commands or other tools:

```bash
rtk proxy python3 .codex/scripts/codex_checks.py --queue-pipeline
```

The edit hook observes patch tools, not arbitrary writes by shell commands or
MCP tools. For those edits, run the applicable syntax/unit checks explicitly too.
Pipeline dependencies and the frozen local input snapshot must be available to
the worker. Input verification, alignment, and counting regression use the frozen
local inputs without genome downloads or network access; missing or modified
inputs are recorded as failed checks without download fallback. Full figure
generation currently requires Google Fonts network access: `sbmut.R` and
`logRatioPlot.R` call `font_add_google`. The entire full pipeline is therefore
not guaranteed to run offline; inspect plotting logs as well as counting results.

`.codex/rules/safety.rules` forbids the six destructive command prefixes migrated
from Claude, including direct, `rtk`, and `rtk proxy` invocations. These are exact
prefix rules, not a general shell security filter: reordered flags, scripts, and
other wrappers are not comprehensively inspected. Existing sandbox restrictions
still apply. Restart Codex to load rule changes.
