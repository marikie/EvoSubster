#!/usr/bin/env python3

"""
Apply the thesis (section 2.3) trio selection rule.

A trio is one outgroup plus two ingroup species, and the pipeline assumes the
topology ((org2, org3), org1) -- org1 is the outgroup, org2 and org3 are the
ingroup.  A trio is retained only when both the pairwise sequence identities and
the genus names are consistent with that topology:

  * the ingroup identity and both outgroup-ingroup identities must exceed their
    respective thresholds (defaults 90% and 85%);
  * if the genera form the target configuration (the outgroup differs from both
    ingroup species, which share a genus) the trio is always retained;
  * otherwise both idt_23 - idt_12 and idt_23 - idt_13 must strictly exceed
    min_idt_gap_between_out_in (default 1 percentage point), and the trio is
    still excluded when
    the genera split two-vs-one, i.e. the outgroup shares a genus with exactly
    one ingroup species -- taxonomy is then asserting a topology that
    contradicts the outgroup assignment.

This module is the single source of that rule.  src/report/collect_run_summary.py
imports it for per-run reporting; trio_selection.R shells out to the batch CLI
below to screen candidate trios enumerated from a phylogenetic tree.

Batch CLI:

    python3 src/select/trio_filter.py --trios trios.tsv --out verdict.tsv

Input TSV requires the columns idt_12, idt_13, idt_23 (percent identities) and
genus_1, genus_2, genus_3 (organism or genus names, slot 1 = outgroup).  Any
other columns are passed through untouched.  The output repeats the input
columns and appends every key of filter_details plus filter_issues.  Booleans are
written as TRUE/FALSE and unknowns as NA so that R reads them natively.
"""

import argparse
import csv
import math
import re
import sys
from decimal import Decimal
from typing import Dict, List, Optional, Tuple

# Slot 1 is the outgroup; slots 2 and 3 are the ingroup.  The thesis uses the
# opposite lettering (A = outgroup, B/C = ingroup), so its formulas cannot be
# transcribed literally.
# Keep reported identity semantics tied to the shared parser.
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lib'))
from train_identity import IDENTITY_SOURCE

SLOTS = ("org1", "org2", "org3")
IDENTITY_KEYS = ("idt_12", "idt_13", "idt_23")
GENUS_COLUMNS = ("genus_1", "genus_2", "genus_3")
DEFAULT_INGROUP_IDT_THRESHOLD = 90.0
DEFAULT_OUTGROUP_IDT_THRESHOLD = 85.0
DEFAULT_MIN_IDT_GAP = 1.0

FILTER_DETAIL_KEYS = (
    "identity_source",
    "genus_condition_met",
    "genus_pattern_same_all",
    "genus_pattern_all_different",
    "genus_pattern_two_vs_one",
    "identity_condition_met",
    "idt_threshold_condition",
    "idt_threshold_value",
    "filter_flag",
    "excluded",
    "ingroup_idt_threshold_value",
    "outgroup_idt_threshold_value",
    "min_idt_gap_between_out_in_value",
    "idt_gap_12",
    "idt_gap_13",
    "idt_gap_condition",
    "idt_gap_exempt",
)


def extract_genus_label(metadata_entry: dict) -> Optional[str]:
    candidates = [
        metadata_entry.get("raw_organism_name"),
        metadata_entry.get("ncbi_full_name"),
    ]
    for candidate in candidates:
        if not candidate:
            continue
        sanitized = candidate.replace("_", " ").strip()
        if not sanitized:
            continue
        token = sanitized.split()[0]
        if token:
            return token
    return None


def evaluate_genus_condition(slot_map: Dict[str, dict]) -> Tuple[Optional[bool], List[str]]:
    patterns, issues = evaluate_genus_patterns(slot_map)
    if patterns is None:
        return None, issues
    return patterns["pattern1"], issues


def evaluate_genus_patterns(
    slot_map: Dict[str, dict]
) -> Tuple[Optional[Dict[str, bool]], List[str]]:
    issues: List[str] = []
    required_slots = ("org1", "org2", "org3")
    genus_values: Dict[str, str] = {}

    for slot in required_slots:
        entry = slot_map.get(slot)
        if not entry:
            issues.append(f"{slot}: Missing metadata entry for genus evaluation.")
            return None, issues
        genus_label = extract_genus_label(entry)
        if not genus_label:
            issues.append(f"{slot}: Unable to derive genus from metadata.")
            return None, issues
        genus_values[slot] = genus_label.lower()

    pattern1 = (
        genus_values["org1"] != genus_values["org2"]
        and genus_values["org1"] != genus_values["org3"]
        and genus_values["org2"] == genus_values["org3"]
    )
    pattern3 = (
        genus_values["org1"] == genus_values["org2"]
        and genus_values["org2"] == genus_values["org3"]
    )
    pattern4 = (
        genus_values["org1"] != genus_values["org2"]
        and genus_values["org1"] != genus_values["org3"]
        and genus_values["org2"] != genus_values["org3"]
    )
    pattern5 = (
        (
            genus_values["org1"] != genus_values["org2"]
            and genus_values["org1"] == genus_values["org3"]
            and genus_values["org2"] != genus_values["org3"]
        )
        or (
            genus_values["org1"] == genus_values["org2"]
            and genus_values["org1"] != genus_values["org3"]
            and genus_values["org2"] != genus_values["org3"]
        )
    )

    patterns = {
        "pattern1": pattern1,
        "pattern3": pattern3,
        "pattern4": pattern4,
        "pattern5": pattern5,
    }
    return patterns, issues


def parse_identity_percentage(value: str) -> Optional[float]:
    if not value:
        return None
    sanitized = value.replace("%", " ")
    match = re.search(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", sanitized)
    if not match:
        return None
    try:
        value = float(match.group())
        return value if math.isfinite(value) else None
    except ValueError:
        return None


def identity_gaps(numeric_values: Dict[str, float]) -> Tuple[Decimal, Decimal]:
    # Subtract decimal percentages: binary floats can make an equal gap appear
    # slightly larger (e.g. 95 - 91.8 > 3.2). Keep the strict boundary exact.
    ingroup = Decimal(str(numeric_values["idt_23"]))
    return tuple(ingroup - Decimal(str(numeric_values[key])) for key in ("idt_12", "idt_13"))


def evaluate_identity_condition(
    identity_values: Dict[str, str],
    min_idt_gap_between_out_in: float = DEFAULT_MIN_IDT_GAP,
) -> Tuple[Optional[bool], List[str], Optional[Dict[str, float]]]:
    issues: List[str] = []
    numeric_values: Dict[str, float] = {}
    required_keys = ("idt_12", "idt_13", "idt_23")

    for key in required_keys:
        raw_value = identity_values.get(key)
        if raw_value is None:
            issues.append(f"{key}: Identity value missing; cannot evaluate condition.")
            return None, issues, None
        parsed = parse_identity_percentage(raw_value)
        if parsed is None:
            issues.append(f"{key}: Unable to parse numeric identity from '{raw_value}'.")
            return None, issues, None
        numeric_values[key] = parsed

    threshold = Decimal(str(min_idt_gap_between_out_in))
    condition_met = all(gap > threshold for gap in identity_gaps(numeric_values))
    return condition_met, issues, numeric_values


def validate_identity_threshold(value: float) -> float:
    """Validate identity thresholds and gaps in percentage points."""
    value = float(value)
    if not math.isfinite(value) or not 0 <= value <= 100:
        raise ValueError("must be a finite number in [0, 100]")
    return value


def resolve_identity_thresholds(
    idt_threshold: Optional[float],
    ingroup_idt_threshold: Optional[float],
    outgroup_idt_threshold: Optional[float],
) -> Tuple[Optional[float], float, float]:
    """Resolve common and individual identity thresholds in percent."""
    if idt_threshold is not None:
        idt_threshold = validate_identity_threshold(idt_threshold)
    if ingroup_idt_threshold is None:
        ingroup_idt_threshold = (
            DEFAULT_INGROUP_IDT_THRESHOLD if idt_threshold is None
            else idt_threshold
        )
    if outgroup_idt_threshold is None:
        outgroup_idt_threshold = (
            DEFAULT_OUTGROUP_IDT_THRESHOLD if idt_threshold is None
            else idt_threshold
        )
    return (
        idt_threshold,
        validate_identity_threshold(ingroup_idt_threshold),
        validate_identity_threshold(outgroup_idt_threshold),
    )


def evaluate_filter_status(
    slot_map: Dict[str, dict],
    identity_values: Dict[str, str],
    idt_threshold: Optional[float] = None,
    *,
    ingroup_idt_threshold: Optional[float] = None,
    outgroup_idt_threshold: Optional[float] = None,
    min_idt_gap_between_out_in: float = DEFAULT_MIN_IDT_GAP,
) -> Tuple[Dict[str, object], List[str]]:
    """Evaluate the trio with strict identity percentages and gap thresholds."""
    idt_threshold, ingroup_threshold, outgroup_threshold = (
        resolve_identity_thresholds(
            idt_threshold, ingroup_idt_threshold, outgroup_idt_threshold,
        )
    )
    gap_threshold = validate_identity_threshold(min_idt_gap_between_out_in)
    issues: List[str] = []
    genus_patterns, genus_issues = evaluate_genus_patterns(slot_map)
    identity_condition, identity_issues, numeric_identity_values = evaluate_identity_condition(
        identity_values, gap_threshold
    )
    issues.extend(genus_issues)
    issues.extend(identity_issues)

    genus_condition = genus_patterns["pattern1"] if genus_patterns else None
    genus_pattern_same_all = genus_patterns["pattern3"] if genus_patterns else None
    genus_pattern_all_different = genus_patterns["pattern4"] if genus_patterns else None
    genus_pattern_two_vs_one = genus_patterns["pattern5"] if genus_patterns else None

    threshold_condition: Optional[bool] = None
    gap_12 = gap_13 = None
    if numeric_identity_values is not None:
        threshold_condition = (
            numeric_identity_values["idt_23"] > ingroup_threshold
            and numeric_identity_values["idt_12"] > outgroup_threshold
            and numeric_identity_values["idt_13"] > outgroup_threshold
        )
        gap_12, gap_13 = (float(gap) for gap in identity_gaps(numeric_identity_values))

    filter_flag: Optional[bool] = None

    # Threshold gate: if below threshold, filter out before other rules
    if threshold_condition is False:
        filter_flag = True
    else:
        if genus_condition is True:
            filter_flag = False
        elif identity_condition is True:
            if genus_pattern_same_all is True:
                filter_flag = False
            elif genus_pattern_all_different is True:
                filter_flag = False
            elif genus_pattern_two_vs_one is True:
                filter_flag = True
        elif identity_condition is False:
            filter_flag = True

    excluded = filter_flag is True
    filter_details = {
        "identity_source": IDENTITY_SOURCE,
        "genus_condition_met": genus_condition,
        "genus_pattern_same_all": genus_pattern_same_all,
        "genus_pattern_all_different": genus_pattern_all_different,
        "genus_pattern_two_vs_one": genus_pattern_two_vs_one,
        "identity_condition_met": identity_condition,
        "idt_threshold_condition": threshold_condition,
        "idt_threshold_value": idt_threshold,
        "filter_flag": filter_flag,
        "excluded": excluded,
        "ingroup_idt_threshold_value": ingroup_threshold,
        "outgroup_idt_threshold_value": outgroup_threshold,
        "min_idt_gap_between_out_in_value": gap_threshold,
        "idt_gap_12": gap_12,
        "idt_gap_13": gap_13,
        "idt_gap_condition": identity_condition,
        "idt_gap_exempt": genus_condition,
    }
    return filter_details, issues


# --- batch CLI ---------------------------------------------------------------


def format_cell(value) -> str:
    """Render a filter_details value so that R reads it natively."""
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    return str(value)


def screen_row(
    row: Dict[str, str], idt_threshold: Optional[float] = None,
    **options,
) -> Dict[str, str]:
    """Apply the selection rule to a TSV row and format its verdict."""
    slot_map = {
        slot: {"raw_organism_name": row.get(column, "")}
        for slot, column in zip(SLOTS, GENUS_COLUMNS)
    }
    identity_values = {key: row.get(key) for key in IDENTITY_KEYS}

    filter_details, issues = evaluate_filter_status(slot_map, identity_values, idt_threshold, **options)

    verdict = {key: format_cell(filter_details[key]) for key in FILTER_DETAIL_KEYS}
    verdict["filter_issues"] = "; ".join(issues)
    return verdict


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Apply the thesis section 2.3 trio selection rule to a table of candidate trios."
    )
    parser.add_argument(
        "--trios",
        required=True,
        help=(
            "Input TSV. Requires columns idt_12, idt_13, idt_23, genus_1, genus_2, genus_3 "
            "(slot 1 = outgroup). Other columns are passed through."
        ),
    )
    parser.add_argument(
        "--idt-threshold",
        type=validate_identity_threshold,
        help="Optional common identity threshold. Individual thresholds "
             "take precedence.",
    )
    parser.add_argument(
        "--ingroup-idt-threshold", type=validate_identity_threshold,
        help="Ingroup identity must strictly exceed this (default: 90, "
             "or the supplied common threshold).",
    )
    parser.add_argument(
        "--outgroup-idt-threshold", type=validate_identity_threshold,
        help="Both outgroup-ingroup identities must strictly exceed this "
             "(default: 85, or the supplied common threshold).",
    )
    parser.add_argument(
        "--min-idt-gap-between-out-in", type=validate_identity_threshold,
        default=DEFAULT_MIN_IDT_GAP,
        help="Both ingroup minus outgroup-ingroup identity gaps must exceed "
             "this in percentage points (default: 1). Exempt when ingroups "
             "share a genus distinct from the outgroup.",
    )
    parser.add_argument(
        "--out",
        help="Output TSV path. Defaults to stdout.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()

    with open(args.trios, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            print(f"error: {args.trios} has no header row.", file=sys.stderr)
            return 1

        missing = [
            column
            for column in IDENTITY_KEYS + GENUS_COLUMNS
            if column not in reader.fieldnames
        ]
        if missing:
            print(
                f"error: {args.trios} is missing required column(s): {', '.join(missing)}",
                file=sys.stderr,
            )
            return 1

        rows = list(reader)

    out_columns = list(reader.fieldnames) + list(FILTER_DETAIL_KEYS) + ["filter_issues"]
    handle = open(args.out, "w", newline="", encoding="utf-8") if args.out else sys.stdout
    try:
        writer = csv.DictWriter(
            handle, fieldnames=out_columns, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            row.update(screen_row(
                row, args.idt_threshold,
                ingroup_idt_threshold=args.ingroup_idt_threshold,
                outgroup_idt_threshold=args.outgroup_idt_threshold,
                min_idt_gap_between_out_in=args.min_idt_gap_between_out_in,
            ))
            writer.writerow(row)
    finally:
        if args.out:
            handle.close()

    retained = sum(1 for row in rows if row["excluded"] == "FALSE")
    _, ingroup_threshold, outgroup_threshold = resolve_identity_thresholds(
        args.idt_threshold, args.ingroup_idt_threshold,
        args.outgroup_idt_threshold,
    )
    print(
        f"{len(rows)} trios screened at ingroup/outgroup thresholds "
        f"{ingroup_threshold}/{outgroup_threshold}, "
        f"out-in gap > {args.min_idt_gap_between_out_in}: "
        f"{retained} retained, {len(rows) - retained} excluded.",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
