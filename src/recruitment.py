#!/usr/bin/env python3 
"""Recruitment analysis functions for MetaRecruit.""" 
import pysam 
from collections import defaultdict 
def count_mapped_reads(bam_file, reference_map, min_mapq=0): 
    """ 
    Count primary mapped alignments per organism. 
    Parameters 
    ---------- 
    bam_file : str 
        Path to the BAM file. 
    reference_map : dict 
        Maps reference accessions to organism names. 
    min_mapq : int 
        Minimum mapping quality (default: 0). 
    Returns 
    ------- 
    dict 
        Organism names and their mapped alignment counts. 
    """ 
    if not 0 <= min_mapq <= 255: 
        raise ValueError("min_mapq must be between 0 and 255.") 
    organism_counts = defaultdict(int) 
    with pysam.AlignmentFile(bam_file, "rb") as bam: 
        for read in bam.fetch(until_eof=True): 
            # Skip unmapped reads 
            if read.is_unmapped: 
                continue 
            # Exclude secondary and supplementary alignments 
            if read.is_secondary or read.is_supplementary: 
                continue 
            # Apply optional mapping quality filter 
            if read.mapping_quality < min_mapq: 
                continue 
            # Identify the reference sequence 
            reference_name = bam.get_reference_name( 
                read.reference_id 
            ) 
            # Find the corresponding organism 
            organism = reference_map.get(reference_name) 
            if organism is None: 
                continue 
            # Count the primary mapped alignment 
            organism_counts[organism] += 1 
    return dict(organism_counts) 
 
def calculate_relative_recruitment(organism_counts): 
    """ 
    Calculate relative recruitment percentages for each organism. 
    Percentages are based on primary mapped alignments 
    assigned to organisms in the reference mapping. 
    """ 
    total_mapped = sum(organism_counts.values()) 
    if total_mapped == 0: 
        return { 
            organism: 0.0 
            for organism in organism_counts 
        } 
    relative_recruitment = {} 
    for organism, count in organism_counts.items(): 
        percentage = (count / total_mapped) * 100 
        relative_recruitment[organism] = percentage 
    return relative_recruitment 
 
def calculate_coverage(bam_file, index_file=None, min_mapq=0): 
    """ 
    Calculate coverage breadth and mean depth using SAMtools. 
    Includes all reference positions, including zero-depth bases. 
    Excludes unmapped, secondary, and supplementary alignments. 
    """ 
    import subprocess 
    if not 0 <= min_mapq <= 255: 
        raise ValueError("min_mapq must be between 0 and 255.") 
    command = [ 
        "samtools", "depth", 
        "-aa", 
        "-g", "1536", 
        "-G", "2308", 
        "-q", "0", 
        "-Q", str(min_mapq) 
    ] 
    if index_file is not None: 
        command.append("-X") 
    command.append(bam_file) 
    if index_file is not None: 
        command.append(index_file) 
    total_positions = 0 
    covered_positions = 0 
    total_depth = 0 
    process = subprocess.Popen( 
        command, 
        stdout=subprocess.PIPE, 
        stderr=subprocess.PIPE, 
        text=True 
    ) 
    try: 
        for line in process.stdout: 
            fields = line.rstrip("\n").split("\t") 
            if len(fields) != 3: 
                continue 
            depth = int(fields[2]) 
            total_positions += 1 
            total_depth += depth 
            if depth > 0: 
                covered_positions += 1 
        stderr_output = process.stderr.read() 
        return_code = process.wait() 
        if return_code != 0: 
            raise RuntimeError( 
                f"SAMtools depth failed: {stderr_output.strip()}" 
            ) 
    finally: 
        if process.poll() is None: 
            process.kill() 
            process.wait() 
        process.stdout.close() 
        process.stderr.close() 
    if total_positions == 0: 
        raise ValueError("No reference positions found in BAM.") 
    coverage_breadth = ( 
        covered_positions / total_positions 
    ) * 100 
    mean_depth = total_depth / total_positions 
    return { 
        "reference_positions": total_positions, 
        "covered_positions": covered_positions, 
        "coverage_breadth": round(coverage_breadth, 2), 
        "mean_depth": round(mean_depth, 2) 
    } 
 
def calculate_percent_identity(read): 
    """ 
    Calculate alignment percent identity using the NM tag. 
    Includes M, I, D, =, and X CIGAR operations. 
    Excludes soft-clipped and hard-clipped bases. 
    Returns None if identity cannot be calculated. 
    """ 
    # Check for an NM tag 
    if not read.has_tag("NM"): 
        return None 
    # Check that CIGAR information is available 
    if read.cigartuples is None: 
        return None 
    # M=0, I=1, D=2, ==7, X=8 
    included_operations = {0, 1, 2, 7, 8} 
    alignment_length = sum( 
        length 
        for operation, length in read.cigartuples 
        if operation in included_operations 
    ) 
    if alignment_length == 0: 
        return None 
    edit_distance = read.get_tag("NM") 
    percent_identity = ( 
        100.0 * (1.0 - edit_distance / alignment_length) 
    ) 
    # Keep the result within the valid percentage range 
    return max(0.0, min(100.0, percent_identity)) 
 
def calculate_organism_coverage( 
    bam_file, reference_map, index_file=None, min_mapq=0 
): 
    """ 
    Calculate coverage breadth and mean depth for each organism. 
    Combines all reference sequences assigned to the same organism. 
    Includes zero-coverage positions in the calculations. 
    """ 
    import subprocess 
    from collections import defaultdict 
    if not 0 <= min_mapq <= 255: 
        raise ValueError("min_mapq must be between 0 and 255.") 
    # Store reference lengths and coverage totals by organism 
    organism_stats = defaultdict( 
        lambda: { 
            "reference_positions": 0, 
            "covered_positions": 0, 
            "total_depth": 0 
        } 
    ) 
    # Read reference lengths from the BAM header 
    with pysam.AlignmentFile(bam_file, "rb") as bam: 
        for reference, length in zip(bam.references, bam.lengths): 
            organism = reference_map.get(reference) 
            if organism is not None: 
                organism_stats[organism]["reference_positions"] += length 
    command = [ 
        "samtools", "depth", 
        "-aa", 
        "-g", "1536", 
        "-G", "2308", 
        "-q", "0", 
        "-Q", str(min_mapq) 
    ] 
    if index_file is not None: 
        command.append("-X") 
    command.append(bam_file) 
    if index_file is not None: 
        command.append(index_file) 
    process = subprocess.Popen( 
        command, 
        stdout=subprocess.PIPE, 
        stderr=subprocess.PIPE, 
        text=True 
    ) 
    try: 
        for line in process.stdout: 
            fields = line.rstrip("\n").split("\t") 
            if len(fields) != 3: 
                continue 
            reference, position, depth = fields 
            organism = reference_map.get(reference) 
            if organism is None: 
                continue 
            depth = int(depth) 
            organism_stats[organism]["total_depth"] += depth 
            if depth > 0: 
                organism_stats[organism]["covered_positions"] += 1 
        stderr_output = process.stderr.read() 
        return_code = process.wait() 
        if return_code != 0: 
            raise RuntimeError( 
                f"SAMtools depth failed: {stderr_output.strip()}" 
            ) 
    finally: 
        if process.poll() is None: 
            process.kill() 
            process.wait() 
        process.stdout.close() 
        process.stderr.close() 
    results = {} 
    for organism, stats in organism_stats.items(): 
        total_positions = stats["reference_positions"] 
        if total_positions == 0: 
            continue 
        results[organism] = { 
            "reference_positions": total_positions, 
            "covered_positions": stats["covered_positions"], 
            "coverage_breadth": round( 
                100 * stats["covered_positions"] / total_positions, 2 
            ), 
            "mean_depth": round( 
                stats["total_depth"] / total_positions, 2 
            ) 
        } 
    return results 
 
def calculate_organism_identity( 
    bam_file, reference_map, min_mapq=0 
): 
    """ 
    Calculate mean alignment percent identity per organism. 
    Uses primary mapped alignments passing the MAPQ filter. 
    Excludes alignments without a usable NM tag. 
    """ 
    from collections import defaultdict 
    if not 0 <= min_mapq <= 255: 
        raise ValueError("min_mapq must be between 0 and 255.") 
    identity_sums = defaultdict(float) 
    identity_counts = defaultdict(int) 
    missing_nm_counts = defaultdict(int) 
    with pysam.AlignmentFile(bam_file, "rb") as bam: 
        for read in bam.fetch(until_eof=True): 
            # Exclude unmapped, secondary, and supplementary alignments 
            if ( 
                read.is_unmapped 
                or read.is_secondary 
                or read.is_supplementary 
            ): 
                continue 
            # Apply the minimum mapping quality 
            if read.mapping_quality < min_mapq: 
                continue 
            reference_name = bam.get_reference_name( 
                read.reference_id 
            ) 
            organism = reference_map.get(reference_name) 
            if organism is None: 
                continue 
            identity = calculate_percent_identity(read) 
            if identity is None: 
                missing_nm_counts[organism] += 1 
                continue 
            identity_sums[organism] += identity 
            identity_counts[organism] += 1 
    results = {} 
    for organism in sorted( 
        set(identity_counts) | set(missing_nm_counts) 
    ): 
        count = identity_counts[organism] 
        results[organism] = { 
            "mean_percent_identity": ( 
                round(identity_sums[organism] / count, 2) 
                if count > 0 else None 
            ), 
            "alignments_with_identity": count, 
            "alignments_missing_identity": missing_nm_counts[organism] 
        } 
    return results 
 
