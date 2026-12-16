# EvoSubster Coding Style Guide

## General

- Prioritize correctness first, simplicity and clarity second, and efficiency
  third.
- Add a comment or docstring explaining the intent of every nontrivial
  function.
- Split large functions and files into smaller units. Simplify complex logic
  and conditions. Prefer simple, clear code.
- Keep every line of code at or below 80 columns in all languages.
- Document test cases and test code so readers can understand the purpose,
  inputs, and expected results.
- Keep code written in different languages in separate files. Mix languages in
  one file only when necessary or when it improves efficiency.
- Catch specific exceptions you can handle where they occur.
- When reporting invalid input, include the relevant file name and the
  problematic value.
- Limit changes to the requested scope. Change existing CLI arguments, output
  formats, or output order only when necessary to fulfill the request.
- Use names that convey meaning and units. For example, use `length_bp` for a
  length in base pairs, `fraction` for a proportion from 0 to 1, and `percent`
  for a percentage.
- Support both `-h` and `--help` in every standalone executable file,
  including tests and internal scripts. Help text must describe the purpose,
  required inputs, and example invocations.

## EvoSubster-Specific Rules

- For ratios and normalized values, state the denominator in the variable name
  or docstring and document how a zero denominator is handled.
- When a function handles genome coordinates, document whether they are 0-based
  or 1-based and whether the interval end is inclusive. Convert between
  coordinate systems at input or output boundaries.

## Python

- Follow the project's formatter configuration when one exists. Otherwise,
  follow PEP 8.
- Use `snake_case` for function and variable names and `PascalCase` for class
  names.
- Split functions into units with a single purpose that their names describe.
  Reuse existing functions where they fit. Avoid abstractions for speculative
  future use.
- Add type hints for arguments and return values of new or modified public
  functions.
- Use docstrings to explain assumptions, units, and return values where the
  types and names alone do not convey them.

## R

- Prefer `dplyr` and `tidyr` for data frame transformations. Use `%>%`
  consistently when chaining operations.
- Generally put each pipeline step on its own line. Place `%>%` at the end of
  the line and indent the next line by two spaces.
- Use `<-` for assignment and `=` for named arguments. Use `snake_case` for
  function and variable names.
- Group pipeline steps by purpose. Store intermediate results under
  descriptive names when reusing them, such as when plotting and writing the
  same summary to a file.
- Use `.groups = "drop"` in `summarise()` when subsequent operations do not
  need grouping.
- Load required packages at the top of analysis scripts.

## Bash

- Start new scripts with `#!/usr/bin/env bash` and use two-space indentation.
- Use descriptive `snake_case` for function and variable names, such as
  `input_fasta` and `output_dir`. Declare variables used only inside a function
  with `local`. Preserve existing public environment variable names for
  compatibility.
- Double-quote paths and arguments. Put multiple file names in an array and
  pass them as `"${input_files[@]}"`.
- Write long pipelines with one command per line and place `|` at the end of
  the line.
- Use `set -o pipefail` when every stage must succeed. Check the exit status
  and stop subsequent analysis if the pipeline fails.
- Write analysis results to standard output and progress and errors to standard
  error.
- Run ShellCheck after modifying a Bash script when ShellCheck is available.
