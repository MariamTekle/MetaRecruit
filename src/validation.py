#!/usr/bin/env python3 
"""Input validation functions for MetaRecruit.""" 
import os 
import pysam 
def validate_mapping(mapping_file): 
    """Validate a reference-to-organism TSV file.""" 
    if not os.path.isfile(mapping_file): 
        raise FileNotFoundError( 
            f"Mapping file not found: {mapping_file}" 
        ) 
    reference_map = {} 
    with open(mapping_file, "r", encoding="utf-8") as handle: 
        for line_number, line in enumerate(handle, start=1): 
            parts = line.rstrip("\r\n").split("\t") 
            if len(parts) != 2: 
                raise ValueError( 
                    f"Invalid mapping format at line {line_number}. " 
                    "Expected two tab-separated columns." 
                ) 
            reference, organism = parts 
            if not reference.strip() or not organism.strip(): 
                raise ValueError( 
                    f"Empty reference or organism at line {line_number}." 
                ) 
            if reference in reference_map: 
                raise ValueError( 
                    f"Duplicate reference accession: {reference}" 
                ) 
            reference_map[reference] = organism 
    if not reference_map: 
        raise ValueError("The mapping file is empty.") 
    return reference_map 
def validate_bam(bam_file, reference_map, index_file=None): 
    """Validate a BAM file, its index, and reference mapping.""" 
    # Check that the BAM file exists 
    if not os.path.isfile(bam_file): 
        raise FileNotFoundError( 
            f"BAM file not found: {bam_file}" 
        ) 
    # Check that the index exists 
    if index_file is not None: 
        if not os.path.isfile(index_file): 
            raise FileNotFoundError( 
                f"BAM index not found: {index_file}" 
            ) 
    else: 
        possible_indexes = [ 
            bam_file + ".bai", 
            os.path.splitext(bam_file)[0] + ".bai", 
            bam_file + ".csi" 
        ] 
        if not any(os.path.isfile(path) for path in possible_indexes): 
            raise FileNotFoundError( 
                f"No BAM index found for: {bam_file}" 
            ) 
    # Open the BAM file and check its references 
    try: 
        with pysam.AlignmentFile( 
            bam_file, "rb", index_filename=index_file 
        ) as bam: 
            # Confirm that the index can be loaded 
            if not bam.has_index(): 
                raise ValueError( 
                    "BAM index could not be loaded." 
                ) 
            # Confirm that the input is a BAM file 
            if not bam.is_bam: 
                raise ValueError( 
                    "Input file is not in BAM format." 
                ) 
            # Confirm coordinate sorting 
            sort_order = bam.header.to_dict().get( 
                "HD", {} 
            ).get("SO") 
            if sort_order != "coordinate": 
                raise ValueError( 
                    "BAM must be coordinate-sorted. " 
                    f"Found sort order: {sort_order or 'unknown'}" 
                ) 
            # Confirm that the BAM contains references 
            if len(bam.references) == 0: 
                raise ValueError( 
                    "BAM file does not contain reference sequences." 
                ) 
            # Check that BAM references appear in the mapping file 
            missing_references = [ 
                ref for ref in bam.references 
                if ref not in reference_map 
            ] 
            if missing_references: 
                raise ValueError( 
                    "References missing from mapping file: " 
                    + ", ".join(missing_references[:10]) 
                ) 
            # Return a summary of the validated BAM 
            return { 
                "bam_file": bam_file, 
                "references": len(bam.references), 
                "organisms": len( 
                    set(reference_map[ref] for ref in bam.references) 
                ) 
            } 
    except (OSError, ValueError) as error: 
        raise ValueError( 
            f"BAM validation failed: {error}" 
        ) from error 
 
