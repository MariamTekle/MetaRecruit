#!/usr/bin/env python3 
"""Prepare ZymoBIOMICS reference genomes for MetaRecruit.""" 
from pathlib import Path 
from collections import Counter 
def prepare_zymo_reference(): 
    base_dir = ( 
        Path.home() 
        / "Desktop/MetaRecruit/data/zymo_reference" 
    ) 
    genome_dir = ( 
        base_dir 
        / "ZymoBIOMICS.STD.refseq.v2/Genomes" 
    ) 
    output_fasta = base_dir / "zymo_combined.fasta" 
    output_mapping = base_dir / "zymo_mapping.tsv" 
    genome_files = sorted(genome_dir.glob("*.fasta")) 
    if len(genome_files) != 10: 
        raise ValueError( 
            f"Expected 10 genome files, found {len(genome_files)}" 
        ) 
    total_sequences = 0 
    organism_counts = Counter() 
    identifiers = set() 
    with ( 
        output_fasta.open("w") as fasta_out, 
        output_mapping.open("w") as mapping_out 
    ): 
        for genome_file in genome_files: 
            organism = genome_file.stem.split( 
                "_complete_genome" 
            )[0].split( 
                "_draft_genome" 
            )[0] 
            sequence_number = 0 
            with genome_file.open() as fasta_in: 
                for line in fasta_in: 
                    if line.startswith(">"): 
                        sequence_number += 1 
                        reference_id = ( 
                            f"{organism}_" 
                            f"{sequence_number:04d}" 
                        ) 
                        if reference_id in identifiers: 
                            raise ValueError( 
                                f"Duplicate reference: {reference_id}" 
                            ) 
                        identifiers.add(reference_id) 
                        fasta_out.write( 
                            f">{reference_id}\n" 
                        ) 
                        mapping_out.write( 
                            f"{reference_id}\t{organism}\n" 
                        ) 
                        total_sequences += 1 
                        organism_counts[organism] += 1 
                    else: 
                        if sequence_number == 0: 
                            raise ValueError( 
                                f"Sequence before header: {genome_file}" 
                            ) 
                        fasta_out.write(line) 
            if sequence_number == 0: 
                raise ValueError( 
                    f"No sequences found: {genome_file}" 
                ) 
    print("\nZymoBIOMICS reference preparation complete.") 
    print(f"Combined FASTA: {output_fasta}") 
    print(f"Mapping TSV: {output_mapping}") 
    print(f"Total reference sequences: {total_sequences}") 
    print(f"Total organisms: {len(organism_counts)}") 
    print("\nSequences per organism:") 
    for organism, count in sorted(organism_counts.items()): 
        print(f"  {organism}: {count}") 
    if total_sequences != 7218: 
        raise ValueError( 
            f"Expected 7218 sequences, found {total_sequences}" 
        ) 
    if len(organism_counts) != 10: 
        raise ValueError( 
            "Expected 10 organisms." 
        ) 
    print("\nReference validation passed.") 
if __name__ == "__main__": 
    prepare_zymo_reference() 
 
