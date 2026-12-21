#!/usr/bin/env python3 
""" 
Generate organism-level fragment recruitment plots for MetaRecruit. 
Reads a coordinate-sorted BAM file and generates one fragment 
recruitment plot per organism using alignment positions and 
NM-based percent identity. 
""" 
import argparse 
import os 
from array import array 
import matplotlib.pyplot as plt 
import pysam 
from recruitment import calculate_percent_identity 
def load_reference_map(mapping_file): 
    """Load reference accession to organism assignments.""" 
    reference_map = {} 
    with open(mapping_file, "r", encoding="utf-8") as handle: 
        for line in handle: 
            parts = line.rstrip("\n").split("\t") 
            if len(parts) >= 2: 
                reference_map[parts[0]] = parts[1] 
    return reference_map 
def build_offsets(bam, reference_map, gap_size): 
    """ 
    Create continuous plotting coordinates for organisms 
    represented by multiple reference sequences. 
    """ 
    offsets = {} 
    boundaries = {} 
    plot_lengths = {} 
    for reference_name, reference_length in zip( 
        bam.references, bam.lengths 
    ): 
        organism = reference_map.get(reference_name) 
        if organism is None: 
            continue 
        offset = plot_lengths.get(organism, 0) 
        offsets[reference_name] = offset 
        contig_end = offset + reference_length 
        boundaries.setdefault( 
            organism, [] 
        ).append(contig_end) 
        plot_lengths[organism] = contig_end + gap_size 
    return offsets, boundaries, plot_lengths 
def collect_points( 
    bam_path, reference_map, offsets, min_mapq=0 
): 
    """ 
    Collect alignment positions and percent identities. 
    Uses primary mapped alignments passing the MAPQ filter. 
    """ 
    if not 0 <= min_mapq <= 255: 
        raise ValueError( 
            "min_mapq must be between 0 and 255." 
        ) 
    positions = {} 
    identities = {} 
    with pysam.AlignmentFile(bam_path, "rb") as bam: 
        for read in bam.fetch(until_eof=True): 
            # Exclude unmapped, secondary, and supplementary reads 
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
            # Use the same identity calculation as MetaRecruit 
            percent_identity = calculate_percent_identity( 
                read 
            ) 
            if percent_identity is None: 
                continue 
            position = ( 
                offsets[reference_name] 
                + read.reference_start 
                + 1 
            ) 
            positions.setdefault( 
                organism, array("d") 
            ).append(position) 
            identities.setdefault( 
                organism, array("f") 
            ).append(percent_identity) 
    return positions, identities 
def create_plots( 
    positions, 
    identities, 
    boundaries, 
    plot_lengths, 
    output_directory, 
    method 
): 
    """Create one fragment recruitment plot per organism.""" 
    os.makedirs( 
        output_directory, 
        exist_ok=True 
    ) 
    summary_path = os.path.join( 
        output_directory, 
        f"{method}_frp_summary.tsv" 
    ) 
    with open( 
        summary_path, "w", encoding="utf-8" 
    ) as summary: 
        summary.write( 
            "Organism\tPlotted_primary_alignments\tPlot_length\n" 
        ) 
        for organism in sorted(positions): 
            x_values = positions[organism] 
            y_values = identities[organism] 
            figure, axis = plt.subplots( 
                figsize=(12, 6) 
            ) 
            axis.scatter( 
                x_values, 
                y_values, 
                s=1, 
                alpha=0.20, 
                linewidths=0, 
                rasterized=True 
            ) 
            # Mark boundaries between reference sequences 
            for boundary in boundaries.get( 
                organism, [] 
            )[:-1]: 
                axis.axvline( 
                    boundary, 
                    color="gray", 
                    linewidth=0.5, 
                    alpha=0.4 
                ) 
            axis.set_title( 
                f"Fragment Recruitment Plot\n" 
                f"{organism} - {method}" 
            ) 
            axis.set_xlabel( 
                "Position along organism reference genome (bp)" 
            ) 
            axis.set_ylabel( 
                "Alignment percent identity" 
            ) 
            axis.set_ylim(0, 101) 
            axis.grid( 
                axis="y", 
                linestyle=":", 
                linewidth=0.5, 
                alpha=0.5 
            ) 
            axis.text( 
                0.99, 
                0.02, 
                f"Primary alignments plotted: {len(x_values):,}", 
                transform=axis.transAxes, 
                horizontalalignment="right", 
                fontsize=9 
            ) 
            figure.tight_layout() 
            output_file = os.path.join( 
                output_directory, 
                f"{organism}_{method}_FRP.png" 
            ) 
            figure.savefig( 
                output_file, 
                dpi=300, 
                bbox_inches="tight" 
            ) 
            plt.close(figure) 
            summary.write( 
                f"{organism}\t" 
                f"{len(x_values)}\t" 
                f"{plot_lengths[organism]}\n" 
            ) 
            print(f"Created: {output_file}") 
    print(f"Summary created: {summary_path}") 
def main(): 
    """Read arguments and generate fragment recruitment plots.""" 
    parser = argparse.ArgumentParser( 
        description=( 
            "Generate organism-level fragment recruitment " 
            "plots from a BAM file." 
        ) 
    ) 
    parser.add_argument( 
        "--bam", 
        required=True, 
        help="Coordinate-sorted BAM file." 
    ) 
    parser.add_argument( 
        "--mapping", 
        required=True, 
        help="Reference-to-organism TSV mapping file." 
    ) 
    parser.add_argument( 
        "--output-dir", 
        required=True, 
        help="Directory for fragment recruitment plots." 
    ) 
    parser.add_argument( 
        "--method", 
        required=True, 
        help="Label used in plot titles and filenames." 
    ) 
    parser.add_argument( 
        "--gap-size", 
        type=int, 
        default=10000, 
        help="Gap between reference sequences (default: 10000)." 
    ) 
    parser.add_argument( 
        "--min-mapq", 
        type=int, 
        default=0, 
        help="Minimum mapping quality (default: 0)." 
    ) 
    args = parser.parse_args() 
    if args.gap_size < 0: 
        parser.error( 
            "--gap-size must be zero or greater." 
        ) 
    if not 0 <= args.min_mapq <= 255: 
        parser.error( 
            "--min-mapq must be between 0 and 255." 
        ) 
    reference_map = load_reference_map( 
        args.mapping 
    ) 
    with pysam.AlignmentFile( 
        args.bam, "rb" 
    ) as bam: 
        offsets, boundaries, plot_lengths = build_offsets( 
            bam, 
            reference_map, 
            args.gap_size 
        ) 
    positions, identities = collect_points( 
        args.bam, 
        reference_map, 
        offsets, 
        min_mapq=args.min_mapq 
    ) 
    create_plots( 
        positions, 
        identities, 
        boundaries, 
        plot_lengths, 
        args.output_dir, 
        args.method 
    ) 
if __name__ == "__main__": 
    main() 
 
