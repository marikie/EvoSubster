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

Read and follow the [automatic check procedures](.codex/rules/automatic-checks.md)
when validating changes. Review and trust project hooks with `/hooks`.
After patch edits (including Edit/Write aliases):

- Changed existing `.sh` files require `bash -n`.
- Python changes under `src/count/`, `src/statistics/`, or `src/metrics/` require
  `test_single_sbst_2TSVs`, `test_single_sbst_2TSVs_errprob`, and `test_subRatio`.
- Changes under `config/`, `src/align/`, `src/count/`, `src/visualize/`, and shell
  scripts under `src/` require a full pipeline check (600-second limit). Apply
  relevant checks to deletions and both paths of moves. For non-patch edits, run
  the applicable checks explicitly.
- Activate `.venv` before pipeline checks. Always pass `--lastdb-options '-uRY4'`
  and use the frozen `20261031101732` baseline. Missing or altered inputs must
  fail before execution. Never download replacements, reorder FASTAs, change
  expected TSVs, or delete existing genome data.
- Confirm success via `rtk proxy python3 .codex/scripts/codex_checks.py --status`
  before claiming validation. Resolve failures and wait out queued/running checks.
- Follow the destructive command restrictions in `.codex/rules/safety.rules`.
