#!/usr/bin/env python3 
"""MetaRecruit: Metagenomic reference recruitment analysis.""" 
import argparse 
import sys 
from pathlib import Path 
import pysam 
from validation import validate_mapping, validate_bam 
from recruitment import ( 
    count_mapped_reads, 
    calculate_organism_coverage, 
    calculate_organism_identity 
) 
from summary import create_recruitment_summary 
from make_frp import ( 
    build_offsets, 
    collect_points, 
    create_plots 
) 
from comparison import create_comparison 
def main(): 
    """Run recruitment analysis, FRPs, and BAM comparisons.""" 
    parser = argparse.ArgumentParser( 
        description=( 
            "MetaRecruit: Calculate organism-level recruitment " 
            "metrics and generate fragment recruitment plots." 
        ) 
    ) 
    parser.add_argument( 
        "--bam", 
        nargs="+", 
        required=True, 
        help="One or more coordinate-sorted BAM files." 
    ) 
    parser.add_argument( 
        "--mapping", 
        required=True, 
        help="Reference-to-organism TSV mapping file." 
    ) 
    parser.add_argument( 
        "--output-dir", 
        required=True, 
        help="Directory for analysis results." 
    ) 
    parser.add_argument( 
        "--min-mapq", 
        type=int, 
        default=0, 
        help="Minimum mapping quality (default: 0)." 
    ) 
    parser.add_argument( 
        "--index", 
        help="Optional BAM index path for a single BAM file." 
    ) 
    parser.add_argument( 
        "--gap-size", 
        type=int, 
        default=10000, 
        help="Gap between reference sequences in plots." 
    ) 
    args = parser.parse_args() 
    if not 0 <= args.min_mapq <= 255: 
        parser.error("--min-mapq must be between 0 and 255.") 
    if args.gap_size < 0: 
        parser.error("--gap-size must be zero or greater.") 
    if args.index and len(args.bam) != 1: 
        parser.error( 
            "--index can only be used with one BAM file." 
        ) 
    try: 
        reference_map = validate_mapping(args.mapping) 
        output_dir = Path(args.output_dir) 
        output_dir.mkdir( 
            parents=True, 
            exist_ok=True 
        ) 
        summary_files = [] 
        dataset_labels = [] 
        for bam_path in args.bam: 
            print( 
                f"\nProcessing: {bam_path}", 
                flush=True 
            ) 
            # Validate BAM and index 
            validate_bam( 
                bam_path, 
                reference_map, 
                index_file=args.index 
            ) 
            # Calculate primary mapped alignments 
            counts = count_mapped_reads( 
                bam_path, 
                reference_map, 
                min_mapq=args.min_mapq 
            ) 
            # Calculate organism-level coverage 
            coverage = calculate_organism_coverage( 
                bam_path, 
                reference_map, 
                index_file=args.index, 
                min_mapq=args.min_mapq 
            ) 
            # Calculate mean alignment identity 
            identity = calculate_organism_identity( 
                bam_path, 
                reference_map, 
                min_mapq=args.min_mapq 
            ) 
            # Combine all five measurements 
            summary = create_recruitment_summary( 
                counts, 
                coverage, 
                identity 
            ) 
            bam_name = Path(bam_path).stem 
            # Save organism-level summary 
            output_file = output_dir / ( 
                f"{bam_name}_organism_summary.tsv" 
            ) 
            summary.to_csv( 
                output_file, 
                sep="\t", 
                index=False 
            ) 
            print( 
                f"Saved summary: {output_file}", 
                flush=True 
            ) 
            summary_files.append(str(output_file)) 
            dataset_labels.append(bam_name) 
            # Generate fragment recruitment plots 
            print( 
                "Generating fragment recruitment plots...", 
                flush=True 
            ) 
            with pysam.AlignmentFile( 
                bam_path, 
                "rb", 
                index_filename=args.index 
            ) as bam: 
                offsets, boundaries, plot_lengths = ( 
                    build_offsets( 
                        bam, 
                        reference_map, 
                        args.gap_size 
                    ) 
                ) 
            positions, identities = collect_points( 
                bam_path, 
                reference_map, 
                offsets, 
                min_mapq=args.min_mapq 
            ) 
            plot_dir = output_dir / bam_name / "frp" 
            create_plots( 
                positions, 
                identities, 
                boundaries, 
                plot_lengths, 
                str(plot_dir), 
                bam_name 
            ) 
        # Generate comparison figure for multiple BAMs 
        if len(summary_files) >= 2: 
            print( 
                "\nGenerating cross-BAM comparison...", 
                flush=True 
            ) 
            comparison_file = output_dir / ( 
                "bam_comparison.png" 
            ) 
            create_comparison( 
                summary_files, 
                dataset_labels, 
                str(comparison_file) 
            ) 
        print( 
            "\nMetaRecruit analysis completed.", 
            flush=True 
        ) 
    except ( 
        FileNotFoundError, 
        ValueError, 
        OSError, 
        RuntimeError 
    ) as error: 
        print( 
            f"MetaRecruit error: {error}", 
            file=sys.stderr 
        ) 
        sys.exit(1) 

if __name__ == "__main__":
    main()
