#!/usr/bin/env python3 
"""Automated input validation tests for MetaRecruit.""" 
import sys 
import tempfile 
import unittest 
from pathlib import Path 
# Import MetaRecruit validation functions 
PROJECT_DIR = Path(__file__).resolve().parents[1] 
sys.path.insert(0, str(PROJECT_DIR / "src")) 
from validation import validate_mapping, validate_bam 
class TestMappingValidation(unittest.TestCase): 
    """Test reference-to-organism mapping validation.""" 
    def setUp(self): 
        self.temp_dir = tempfile.TemporaryDirectory() 
        self.addCleanup(self.temp_dir.cleanup) 
        self.mapping_file = ( 
            Path(self.temp_dir.name) / "mapping.tsv" 
        ) 
    def write_mapping(self, content): 
        """Create a temporary mapping file.""" 
        self.mapping_file.write_text( 
            content, 
            encoding="utf-8" 
        ) 
        return str(self.mapping_file) 
    def test_valid_mapping(self): 
        """A valid mapping should return the correct dictionary.""" 
        path = self.write_mapping( 
            "ref1\tOrganism_A\n" 
            "ref2\tOrganism_B\n" 
        ) 
        result = validate_mapping(path) 
        self.assertEqual( 
            result, 
            { 
                "ref1": "Organism_A", 
                "ref2": "Organism_B" 
            } 
        ) 
    def test_multiple_references_per_organism(self): 
        """Multiple references may belong to one organism.""" 
        path = self.write_mapping( 
            "ref1\tOrganism_A\n" 
            "ref2\tOrganism_A\n" 
        ) 
        result = validate_mapping(path) 
        self.assertEqual(len(result), 2) 
        self.assertEqual(result["ref1"], "Organism_A") 
        self.assertEqual(result["ref2"], "Organism_A") 
    def test_missing_mapping_file(self): 
        """Missing mapping files should raise an error.""" 
        missing = ( 
            Path(self.temp_dir.name) / "missing.tsv" 
        ) 
        with self.assertRaises(FileNotFoundError): 
            validate_mapping(str(missing)) 
    def test_invalid_column_count(self): 
        """Mapping rows must contain exactly two columns.""" 
        path = self.write_mapping( 
            "ref1\tOrganism_A\textra\n" 
        ) 
        with self.assertRaisesRegex( 
            ValueError, 
            "Expected two tab-separated columns" 
        ): 
            validate_mapping(path) 
    def test_empty_reference(self): 
        """Empty reference identifiers should be rejected.""" 
        path = self.write_mapping( 
            "\tOrganism_A\n" 
        ) 
        with self.assertRaisesRegex( 
            ValueError, 
            "Empty reference or organism" 
        ): 
            validate_mapping(path) 
    def test_empty_organism(self): 
        """Empty organism names should be rejected.""" 
        path = self.write_mapping( 
            "ref1\t\n" 
        ) 
        with self.assertRaisesRegex( 
            ValueError, 
            "Empty reference or organism" 
        ): 
            validate_mapping(path) 
    def test_duplicate_reference(self): 
        """Duplicate reference identifiers should be rejected.""" 
        path = self.write_mapping( 
            "ref1\tOrganism_A\n" 
            "ref1\tOrganism_B\n" 
        ) 
        with self.assertRaisesRegex( 
            ValueError, 
            "Duplicate reference accession" 
        ): 
            validate_mapping(path) 
    def test_empty_mapping_file(self): 
        """Empty mapping files should be rejected.""" 
        path = self.write_mapping("") 
        with self.assertRaisesRegex( 
            ValueError, 
            "mapping file is empty" 
        ): 
            validate_mapping(path) 
class TestBamValidation(unittest.TestCase): 
    """Test BAM file validation.""" 
    def setUp(self): 
        self.temp_dir = tempfile.TemporaryDirectory() 
        self.addCleanup(self.temp_dir.cleanup) 
        self.temp_path = Path(self.temp_dir.name) 
        self.reference_map = { 
            "ref1": "Organism_A" 
        } 
    def test_missing_bam_file(self): 
        """Missing BAM files should raise an error.""" 
        missing = self.temp_path / "missing.bam" 
        with self.assertRaises(FileNotFoundError): 
            validate_bam( 
                str(missing), 
                self.reference_map 
            ) 
    def test_missing_bam_index(self): 
        """An existing BAM without an index should be rejected.""" 
        bam_file = self.temp_path / "unindexed.bam" 
        bam_file.write_bytes(b"placeholder") 
        with self.assertRaisesRegex( 
            FileNotFoundError, 
            "No BAM index found" 
        ): 
            validate_bam( 
                str(bam_file), 
                self.reference_map 
            ) 
    def test_missing_explicit_index(self): 
        """A missing explicitly supplied index should be rejected.""" 
        bam_file = self.temp_path / "sample.bam" 
        bam_file.write_bytes(b"placeholder") 
        missing_index = self.temp_path / "missing.bai" 
        with self.assertRaisesRegex( 
            FileNotFoundError, 
            "BAM index not found" 
        ): 
            validate_bam( 
                str(bam_file), 
                self.reference_map, 
                index_file=str(missing_index) 
            ) 
    def test_valid_real_bam(self): 
        """An existing indexed BAM should pass validation.""" 
        bam_file = ( 
            PROJECT_DIR 
            / "data/zymo_alignment/zymo_sorted.bam" 
        ) 
        mapping_file = ( 
            PROJECT_DIR 
            / "data/zymo_reference/zymo_mapping.tsv" 
        ) 
        if not bam_file.exists() or not mapping_file.exists(): 
            self.skipTest( 
                "Zymo validation files are unavailable." 
            ) 
        reference_map = validate_mapping( 
            str(mapping_file) 
        ) 
        result = validate_bam( 
            str(bam_file), 
            reference_map 
        ) 
        self.assertEqual(result["organisms"], 10) 
        self.assertEqual(result["references"], 7218) 
    def test_missing_reference_mapping(self): 
        """BAM references absent from the mapping should fail.""" 
        bam_file = ( 
            PROJECT_DIR 
            / "data/zymo_alignment/zymo_sorted.bam" 
        ) 
        if not bam_file.exists(): 
            self.skipTest( 
                "Zymo BAM is unavailable." 
            ) 
        incomplete_mapping = { 
            "Bacillus_subtilis_0001": "Bacillus_subtilis" 
        } 
        with self.assertRaisesRegex( 
            ValueError, 
            "References missing from mapping file" 
        ): 
            validate_bam( 
                str(bam_file), 
                incomplete_mapping 
            ) 
if __name__ == "__main__": 
    unittest.main() 
 
