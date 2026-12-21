#!/usr/bin/env python3 
"""Regression tests for saved MetaRecruit organism summaries.""" 
import csv 
import unittest 
from pathlib import Path 
PROJECT_DIR = Path(__file__).resolve().parents[1] 
TEST_DIR = PROJECT_DIR / "tests" 
RESULTS_DIR = PROJECT_DIR / "results" 
def read_summary(file_path): 
    """Read a TSV summary and validate its basic structure.""" 
    with file_path.open("r", encoding="utf-8", newline="") as handle: 
        reader = csv.DictReader(handle, delimiter="\t") 
        expected_columns = [ 
            "Organism", 
            "Mapped_Alignments", 
            "Relative_Recruitment_Percent", 
            "Reference_Positions", 
            "Covered_Positions", 
            "Coverage_Breadth_Percent", 
            "Mean_Depth", 
            "Mean_Percent_Identity", 
            "Alignments_With_Identity", 
            "Alignments_Missing_Identity", 
        ] 
        if reader.fieldnames != expected_columns: 
            raise ValueError( 
                f"Unexpected columns in {file_path}: " 
                f"{reader.fieldnames}" 
            ) 
        rows = list(reader) 
        if not rows: 
            raise ValueError(f"Empty summary: {file_path}") 
        organisms = [row["Organism"] for row in rows] 
        if len(organisms) != len(set(organisms)): 
            raise ValueError( 
                f"Duplicate organisms in {file_path}" 
            ) 
        return rows 
class TestRegression(unittest.TestCase): 
    """Compare saved MetaRecruit results with validated baselines.""" 
    def compare_summaries(self, expected_file, actual_file): 
        """Compare every field for every organism.""" 
        if not expected_file.is_file(): 
            self.fail( 
                f"Expected baseline missing: {expected_file}" 
            ) 
        if not actual_file.is_file(): 
            self.skipTest( 
                f"Generated output unavailable: {actual_file}" 
            ) 
        expected_rows = read_summary(expected_file) 
        actual_rows = read_summary(actual_file) 
        expected = { 
            row["Organism"]: row 
            for row in expected_rows 
        } 
        actual = { 
            row["Organism"]: row 
            for row in actual_rows 
        } 
        self.assertEqual( 
            set(expected), 
            set(actual), 
            "Organism names differ between summaries." 
        ) 
        for organism in expected: 
            with self.subTest(organism=organism): 
                self.assertEqual( 
                    expected[organism], 
                    actual[organism], 
                    f"Regression mismatch for {organism}" 
                ) 
    def test_full_demo_summary(self): 
        """Compare the full demonstration BAM summary.""" 
        self.compare_summaries( 
            TEST_DIR / "demo_multigroup_expected.tsv", 
            RESULTS_DIR 
            / "full_comparison_test" 
            / "demo_alignments_organism_summary.tsv" 
        ) 
    def test_subset_summary(self): 
        """Compare the demonstration subset summary.""" 
        self.compare_summaries( 
            TEST_DIR / "demo_subset_expected.tsv", 
            RESULTS_DIR 
            / "full_comparison_test" 
            / "demo_subset_organism_summary.tsv" 
        ) 
    def test_module6_summary(self): 
        """Compare the original human gut sample summary.""" 
        candidates = [ 
            RESULTS_DIR 
            / "first_full_run" 
            / "SRS011452_sorted_organism_summary.tsv", 
            RESULTS_DIR 
            / "m06_validation" 
            / "SRS011452_sorted_organism_summary.tsv", 
        ] 
        actual_file = next( 
            (path for path in candidates if path.is_file()), 
            candidates[0] 
        ) 
        self.compare_summaries( 
            TEST_DIR / "M06_expected_organism_summary.tsv", 
            actual_file 
        ) 
if __name__ == "__main__": 
    unittest.main() 
 
