# Repository Guidelines

## Project Structure & Module Organization

EvoSubster compares an outgroup and two ingroup genomes to measure substitution patterns. Bash entry points are `src/sbst_fromDwl.sh` (downloads/tree selection) and `src/sbst.sh` (existing FASTA files). Helpers live in `src/select/`, `src/align/`, `src/count/`, `src/metrics/`, and `src/lib/`; analysis and reporting live in `src/statistics/`, `src/visualize/`, and `src/report/`.

Use `test/` for tests, `test/fixtures/` for fixtures, `config/` for YAML defaults, and `drivers/` and `.codex/scripts/` for run wrappers. Documentation assets are in `doc/figures/`, and example outputs in `doc/eg_results/`.

## Codex Artifact Locations

Use the following paths relative to the repository root. Keep generated
development and research artifacts local.

| Artifact | Directory |
| --- | --- |
| Implementation plans and designs | `.codex/development/designs/` |
| Code walkthroughs and development notes | `.codex/development/notes/` |
| Code review reports | `.codex/development/reviews/` |
| Conductor outputs | `.codex/development/conductor/` |
| Superpowers outputs | `.codex/development/superpowers/` |
| Research investigations | `.codex/research/investigation/` |
| Literature searches and collections | `.codex/research/corpus/` |
| Manuscripts and theses | `.codex/research/manuscripts/` |
| Conference materials | `.codex/research/conference/<conference-and-year>/` |
| Automated research projects | `.codex/research/automatic_research_by_ai/` |

## Build, Test, and Development Commands

There is no build step. Install dependencies listed in `README.md`, including LAST, Python, R, jq, and Mike Farah's yq v4. Tree selection additionally requires `ape`, `dplyr`, and R cairo support.

Run from the repository root:

```bash
# Inspect download and tree-selection options.
rtk proxy bash src/sbst_fromDwl.sh --help
# Check identities using existing genomes; A is the outgroup.
rtk proxy bash src/sbst.sh 20260914 /abs/A.fa /abs/B.fa /abs/C.fa NO_GFF_FILE --idt-only
# Run Python tests from their required working directory.
rtk proxy bash -c 'cd test && python3 -m unittest discover -p "test_*.py"'
# Run individual R and shell regression suites.
rtk proxy Rscript test/test_trio_selection_helpers.R
rtk proxy bash test/test_train_cache.sh
```

## Coding Style

Before writing, editing, or reviewing code, read and follow the [Coding Style Guide](.codex/rules/coding-style.md).

## Testing Guidelines

Python uses `unittest`; R and Bash tests are standalone assertion scripts. Name regressions `test/test_<behavior>.py`, `.R`, or `.sh`. Use temporary fixtures and mock downloads/external tools. Run affected suites; cover failure handling and cache reuse when changing pipeline behavior. No numeric coverage threshold is configured.

## Commit & Pull Request Guidelines

History uses imperative subjects, often prefixed `fix:`, `feat:`, `refactor:`, `docs:`, or `test:`. Keep commits focused. PRs should explain behavior changes, link relevant issues, list validation commands/results, and include example output for report or plot changes.

## Configuration & Agent Instructions

Keep genomes, generated results, MAFs, and training caches untracked. Prefer CLI path overrides to machine-specific YAML edits. Read and follow the common rules in `/home/mrk/.codex/RTK.md`.

## LAST Training Identity Convention

Always use the **second-to-last occurrence** of
`# substitution percent identity:` in each `.train` file as the percent identity
for trio selection, threshold filtering, symlink selection, PCA, reports, and
stored identity metadata. This means the penultimate matching identity entry,
not the penultimate physical line. Never substitute the final identity entry.
If fewer than two entries exist, or the penultimate value is invalid, reject the
identity with an explicit diagnostic instead of falling back to another entry.

Keep validation of the complete final LAST parameter/score-matrix block separate
from selection of the analysis identity; using the penultimate identity must not
weaken completion checks or change the alignment parameters. Use the shared
parser consistently. Existing manifests and derived outputs containing final-entry
identities need explicit recomputation or migration before being used under this
convention. Record which identity entry is used, and test with distinct
penultimate and final values to prevent a silent change of convention.

## Codex Temporary Files

Create agent-managed scratch files under the project root's `tmp/codex/`, using a
separate directory for each task (`mktemp` or Python `TemporaryDirectory` with an
explicit parent directory). Project-local Codex configuration sets `TMPDIR`,
`TMP`, and `TEMP` to this location; OS `/tmp` remains available for tool compatibility.

Delete only the current task's known disposable scratch files after success.
Retain debugging files from failed tasks for about seven days before considering
cleanup; first confirm that the task is inactive and the files are no longer needed.
This is an agent cleanup policy, not a scheduled automatic deletion job.
Store durable outputs and reusable caches in dedicated locations outside disposable
scratch directories. Never delete other tasks' data or `tmp/codex-checks/` logs and
results; those remain governed by the Codex Automatic Checks instructions below.

## Codex Code Review Reports

When the user requests a Codex code review, finish the review by saving a
Markdown report under `.codex/development/reviews/`, relative to the repository
root. Create the directory if needed and use a distinct filename to preserve
existing reports. Return the findings and saved report path in the chat.

## Codex Conductor Outputs

For this repository, override the conductor skill's default output location
with `.codex/development/conductor/`, relative to the repository root. Store all
conductor outputs there, including context packets, task cards, handoffs, and
decisions.
Pass this project-specific output path explicitly to delegated workers and
helper scripts when using the conductor skill.

## Codex Superpowers Outputs

For this repository, store project-generated persistent Superpowers documents
under `.codex/development/superpowers/`, relative to the repository root. Use
`plans/` for implementation plans and `specs/` for designs. Pass these paths
explicitly to workers and helper scripts. This project rule overrides skill
default output paths and plugin instructions to commit these local documents
by path. Follow explicit user authorization and repository Git rules for any
staging, commits, or pushes. Follow the Codex Temporary Files policy for
scratch files and ephemeral diagnostics.

## Codex Implementation Delegation

After the user approves an implementation plan and the session leaves Plan mode,
delegate its implementation to the project agent `implementer`, defined in
`.codex/agents/implementer.toml` (GPT-6.2 Sol, medium reasoning effort).
This approval also authorizes that delegation; do not ask again just to spawn it.
Keep planning and final review in the parent, without changing the parent's model.

Provide the approved plan, assigned scope, acceptance criteria, working directory,
relevant existing changes, and expected validation commands. The parent must avoid
editing the implementer's assigned files while it runs. Use one implementation
writer at a time; parallel editing tasks require separate, explicitly assigned
worktrees. Spawning a subagent does not automatically isolate working files.

Review the resulting diff and validation evidence before reporting completion.
If the agent cannot load or its configured model is unavailable, report the problem
instead of silently substituting a model or implementing in the parent. This is
instruction-driven delegation, not a model-switch hook on the plan approval popup.
Restart or reload Codex after adding or changing the custom agent so a new session
can discover it.

## Codex Automatic Checks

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


<claude-mem-context>
# Memory Context

# [evo-subster] recent context, 2026-12-16 6:30am UTC

Legend: 🎯session 🔴bugfix 🟣feature 🔄refactor ✅change 🔵discovery ⚖️decision
Format: ID TIME TYPE TITLE
Fetch details: get_observations([IDs]) | Search: mem-search skill

Stats: 50 obs (20,276t read) | 804,113t work | 97% savings

### Jul 22, 2026
747 10:47p ✅ Stop-gate ALLOW: previous turn was status-only (code-review result)
748 10:48p 🔵 Stop-gate code review: train cache direction check and name-keying verified correct in sbst.sh
754 " 🔵 species_from_label edge case: bare accession label returns empty string, caught by nzchar guard
755 " 🔵 Stop-gate code review: sbst_fromDwl.sh single-trio path does NOT forward --train-cache-dir when TRAIN_CACHE_DIR_OVERRIDE is empty
757 10:51p 🔴 evo-subster: --train-cache-dir now wired to trio_selection.R selector in tree mode
756 " 🔵 All R and Python tests pass after accession-keyed train cache changes
758 10:52p 🔴 evo-subster: --train-cache-dir wired to trio_selection.R selector in tree mode
759 " 🔴 evo-subster: --train-cache-dir wired to trio_selection.R selector in tree mode
760 10:54p 🔴 evo-subster: --train-cache-dir now wired to trio_selection.R selector (cache writer)
761 10:55p ✅ Stop-gate ALLOW: stop-gate review issued for status-only completion message
762 10:56p 🟣 evo-subster: --train-cache-dir wired through full pipeline stack
766 10:58p 🔴 evo-subster: --train-cache-dir relative path normalization in sbst_fromDwl.sh
767 " 🔴 evo-subster: TRAIN_CACHE_DIR_OVERRIDE normalized to absolute path in sbst_fromDwl.sh
### Jul 23, 2026
771 2:14a ✅ Stop-gate ALLOW: status-only push summary turn
### Aug 23, 2026
777 9:40a 🔵 pca_2d.R: input directory structure and file discovery logic confirmed
779 9:45a 🔵 pca_2d.R: input directory structure and file discovery logic confirmed
781 9:46a 🔵 pca_2d.R: actual eupercaria run directory structure and TSV file layout confirmed
782 9:48a ⚖️ pca_2d.R TSV discovery strategy: known structure + legacy fallback (no recursive search)
786 9:50a 🟣 pca_2d.R: TDD red step — test added for substitution_tsv_search_locations() diagnostic function
787 " 🟣 pca_2d.R: discover_dataset_dirs() and substitution_tsv_search_locations() added via TDD
790 9:52a 🟣 pca_2d.R: all 16 tests pass and real-data verification confirms 58 TSVs across 29 datasets
793 9:53a 🔵 pca_2d.R changes are on feature/newick-input branch, uncommitted
794 " 🔵 evo-subster full test suite green after pca_2d.R refactoring
797 10:00a 🔵 pca_2d.R: input directory structure inquiry re-opened
799 10:02a 🔵 evo-subster results directory structure and TSV aggregation for pca_2d.R confirmed
800 10:04a ⚖️ link_trios.sh: design decisions for multi-lineage trio directory aggregator
802 10:13a 🟣 link_trios.sh: new script planned to symlink trio dirs into results/all/
803 " ⚖️ link_trios.sh: trio detection and symlink style design decisions
806 10:18a ⚖️ link_trio_dirs.sh: CLI設計・衝突ポリシー・フィルタリング方針を決定
808 10:20a 🟣 evo-subster: link_trio_dirs.sh 実装・全テスト通過
809 10:23a 🔵 evo-subster: link_trio_dirs.sh実装後の全テストスイート通過確認
812 10:42a 🔵 link_trio_dirs.sh: -h usage output and script structure confirmed
813 11:45a 🔵 pca_2d.R: Apicomplexa と Arthropoda の色が近似で視認困難
815 " 🔵 pca_2d.R: palette は scales::hue_pal() で生成されており隣接色が類似しやすい
816 11:47a 🔵 pca_2d.R: Apicomplexa と Arthropoda に割り当てられた実際の色を確認
### Sep 10, 2026
818 12:53a 🔵 Acasch1_Elemac2_Notros3 ディレクトリの出所確認
820 12:54a 🔵 Acasch1_Elemac2_Notros3/ は sbst_fromDwl.sh が生成したパイプライン実行結果
821 12:57a 🔵 リポジトリルートの Acasch1_Elemac2_Notros3/ は results/eupercaria/ 配下とは別の実ディレクトリ
827 1:23a ✅ evo-subster README.md: "Generating Reports" section added
842 1:39a ✅ Stop-gate ALLOW: evo-subster 5-commit push to feature/newick-input
846 1:40a 🟣 link_trio_dirs.sh: aggregate trios from multiple lineage roots via collision-safe relative symlinks
847 " 🟣 pca_2d.R: fixed phylum color palette and TSV search diagnostic logging
848 " 🟣 New test coverage for collect_run_summary.py and report CLI scripts
849 1:42a 🔵 Stop-gate test execution failed due to sandbox read-only /tmp, not code defects
857 1:45a ✅ Stop-gate ALLOW: git untrack files and update .gitignore
859 1:47a 🔵 Stop-gate verification: untracked files confirmed clean in evo-subster
892 2:45a ✅ Stop-gate review of trio_selection.R tree output implementation — ALLOW
893 2:46a 🔵 Stop-gate review confirmed tree output code; R tests blocked by read-only tmpdir in review environment
899 3:01a 🟣 trio_selection.R: stale Stage 1 tree cleanup on zero-trio rerun
900 3:02a 🔵 Stop-gate review confirmed trio_selection.R tree output implementation

Access 804k tokens of past work via get_observations([IDs]) or mem-search skill.
</claude-mem-context>
