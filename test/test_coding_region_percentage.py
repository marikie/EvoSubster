import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "src/metrics/coding_region_percentage.py"


def cds(
    seq: str, start: object, end: object, strand: str = "+"
) -> str:
    """Build a CDS row with 1-based inclusive coordinates or invalid values."""
    return f"{seq}\ttest\tCDS\t{start}\t{end}\t.\t{strand}\t0\tID=cds\n"


class CodingRegionPercentageTest(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory(prefix="coding region ")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.fasta = self.root / "genome.fa"
        self.gff = self.root / "genomic.gff"
        self.output = self.root / "percentage.out"

    def run_metric(self, fasta: str, gff: str) -> subprocess.CompletedProcess:
        """Run the CLI with temporary input files and capture its output."""
        self.fasta.write_text(fasta)
        self.gff.write_text(gff)
        return subprocess.run(
            [sys.executable, str(SCRIPT), str(self.fasta), str(self.gff),
             "--output", str(self.output)],
            capture_output=True, text=True,
        )

    def test_union_counts_overlaps_duplicates_and_unannotated_contigs(self):
        """Count both strands once and include all contig lengths."""
        result = self.run_metric(
            ">chr1 description\nACGTN\nNNNNN\n>chr2\nACGTN\n"
            ">unannotated\nNNNNN\n",
            "##gff-version 3\n" + cds("chr1", 2, 5) + cds("chr1", 4, 7, "-")
            + cds("chr1", 2, 5) + cds("chr2", 5, 5),
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            self.output.read_text(), "Coding region percentage: 35.00%\n"
        )

    def test_no_cds_is_zero_and_embedded_fasta_is_ignored(self):
        """A GFF with gene annotation but no CDS produces a valid zero."""
        result = self.run_metric(
            ">chr1\nACGT\n",
            "##gff-version 3\nchr1\ttest\tgene\t1\t4\t.\t+\t.\tID=gene\n"
            "##FASTA\n>chr1\nACGT\n",
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            self.output.read_text(), "Coding region percentage: 0.00%\n"
        )

    def test_gff_without_features_fails_without_output(self):
        """Empty annotation, including header-only GFF, must fail explicitly."""
        for annotation in (
            "", " \t\n\n", "# comment\n", "##gff-version 3\n###\n",
            "##gff-version 3\n##sequence-region chr1 1 4\n",
            "##gff-version 3\n##FASTA\n>chr1\nACGT\n",
        ):
            with self.subTest(annotation=annotation):
                result = self.run_metric(">chr1\nACGT\n", annotation)
                self.assertEqual(result.returncode, 1)
                self.assertIn(str(self.gff), result.stderr)
                self.assertIn("no GFF features", result.stderr)
                self.assertFalse(self.output.exists())

    def test_adjacent_cds_cover_entire_genome_with_inclusive_boundaries(self):
        """Adjacent CDS covering each FASTA base yield 100 percent."""
        result = self.run_metric(
            ">chr1\nACGT\n", cds("chr1", 1, 2) + cds("chr1", 3, 4)
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            self.output.read_text(), "Coding region percentage: 100.00%\n"
        )

    def test_invalid_cds_fails_without_output(self):
        """Reject malformed CDS rows, unknown IDs and invalid bounds."""
        for annotation in (cds("absent", 1, 2), cds("chr1", 0, 2),
                           cds("chr1", 3, 2), cds("chr1", 1, 5),
                           cds("chr1", "bad", 2), "chr1\ttest\tCDS\t1\n"):
            with self.subTest(annotation=annotation):
                result = self.run_metric(">chr1\nACGT\n", annotation)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Error:", result.stderr)
                self.assertIn(f"{self.gff}:1:", result.stderr)
                self.assertFalse(self.output.exists())

    def test_invalid_fasta_fails(self):
        """Empty and structurally malformed FASTA files fail."""
        for fasta in ("", ">chr1\n", "ACGT\n", ">chr1\nAC\n>chr1\nGT\n"):
            with self.subTest(fasta=fasta):
                result = self.run_metric(fasta, cds("chr1", 1, 2))
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Error:", result.stderr)
                self.assertFalse(self.output.exists())

    def test_iupac_dna_bases_are_counted_in_both_cases(self):
        """All 15 DNA symbols, including lower case, contribute to length."""
        result = self.run_metric(
            ">chr1\nACGTRYSW KMBDHVN\nacgtrysw\tkmbdhvn\n",
            cds("chr1", 1, 15),
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            self.output.read_text(), "Coding region percentage: 50.00%\n"
        )

    def test_invalid_dna_base_reports_location_and_character(self):
        """Invalid characters are reported with their exact line and value."""
        for base in ("1", "-", ".", "*", "U", "X", "K", "Ａ"):
            with self.subTest(base=base):
                result = self.run_metric(
                    f">chr1\nAC\nG{base}\n", cds("chr1", 1, 2)
                )
                self.assertEqual(result.returncode, 1)
                self.assertIn(f"{self.fasta}:3:", result.stderr)
                self.assertIn(f"invalid DNA base {base!r}", result.stderr)
                self.assertFalse(self.output.exists())

    def test_rejects_non_ascii_or_non_digit_coordinates(self):
        """Both CDS endpoints must consist solely of ASCII decimal digits."""
        for value in ("1_0", "+1", "-1", " 1", "1 ", "１", "1.0", ""):
            for start, end in ((value, "12"), ("1", value)):
                with self.subTest(start=start, end=end):
                    result = self.run_metric(
                        ">chr1\nACGTACGTACGT\n", cds("chr1", start, end)
                    )
                    self.assertEqual(result.returncode, 1)
                    self.assertIn(f"{self.gff}:1:", result.stderr)
                    self.assertIn(
                        f"start={start!r}, end={end!r}", result.stderr
                    )
                    self.assertFalse(self.output.exists())

    def test_out_of_bounds_cds_reports_coordinates(self):
        """Out-of-bounds coordinates identify both endpoints and the contig."""
        result = self.run_metric(">chr1\nACGT\n", cds("chr1", 1, 5))
        self.assertEqual(result.returncode, 1)
        self.assertIn(f"{self.gff}:1:", result.stderr)
        self.assertIn("start=1, end=5", result.stderr)
        self.assertIn("chr1", result.stderr)
        self.assertFalse(self.output.exists())

    def test_failed_recalculation_preserves_existing_output(self):
        """Validation failures preserve results and leave no staging files."""
        self.output.write_text("previous result\n")
        for fasta, gff in (
            (">chr1\nACGT\n", cds("chr1", 1, 5)),
            (">chr1\nACGT\n", "##gff-version 3\n"),
            (">chr1\nACG1\n", cds("chr1", 1, 2)),
            (">chr1\nACGT\n", cds("chr1", "+1", 2)),
        ):
            with self.subTest(fasta=fasta, gff=gff):
                result = self.run_metric(fasta, gff)
                self.assertEqual(result.returncode, 1)
                self.assertEqual(self.output.read_text(), "previous result\n")
                self.assertEqual(
                    sorted(p.name for p in self.root.iterdir()),
                    ["genome.fa", "genomic.gff", "percentage.out"],
                )

    def test_output_replace_failure_cleans_staging_file(self):
        """A failed atomic replacement removes the temporary output file."""
        from unittest.mock import patch

        spec = importlib.util.spec_from_file_location(
            "coding_region_percentage", SCRIPT
        )
        metric = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(metric)
        self.fasta.write_text(">chr1\nACGT\n")
        self.gff.write_text(cds("chr1", 1, 2))
        argv = [str(SCRIPT), str(self.fasta), str(self.gff),
                "--output", str(self.output)]
        with patch.object(sys, "argv", argv), patch.object(
            metric.os, "replace", side_effect=OSError("replace failed")
        ):
            self.assertEqual(metric.main(), 1)
        self.assertFalse(self.output.exists())
        self.assertEqual(len(list(self.root.iterdir())), 2)


if __name__ == "__main__":
    unittest.main()
