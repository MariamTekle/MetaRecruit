#!/usr/bin/env python3 
"""Organism-level summary functions for MetaRecruit.""" 
import pandas as pd 
from recruitment import calculate_relative_recruitment 
def create_recruitment_summary( 
    organism_counts, 
    coverage_results=None, 
    identity_results=None 
): 
    """ 
    Combine organism-level recruitment, coverage, 
    and alignment identity measurements. 
    """ 
    relative_recruitment = calculate_relative_recruitment( 
        organism_counts 
    ) 
    if coverage_results is None: 
        coverage_results = {} 
    if identity_results is None: 
        identity_results = {} 
    all_organisms = sorted( 
        set(organism_counts) 
        | set(coverage_results) 
        | set(identity_results) 
    ) 
    rows = [] 
    for organism in all_organisms: 
        count = organism_counts.get(organism, 0) 
        coverage = coverage_results.get(organism, {}) 
        identity = identity_results.get(organism, {}) 
        rows.append({ 
            "Organism": organism, 
            "Mapped_Alignments": count, 
            "Relative_Recruitment_Percent": round( 
                relative_recruitment.get(organism, 0.0), 2 
            ), 
            "Reference_Positions": coverage.get( 
                "reference_positions" 
            ), 
            "Covered_Positions": coverage.get( 
                "covered_positions" 
            ), 
            "Coverage_Breadth_Percent": coverage.get( 
                "coverage_breadth" 
            ), 
            "Mean_Depth": coverage.get( 
                "mean_depth" 
            ), 
            "Mean_Percent_Identity": identity.get( 
                "mean_percent_identity" 
            ), 
            "Alignments_With_Identity": identity.get( 
                "alignments_with_identity" 
            ), 
            "Alignments_Missing_Identity": identity.get( 
                "alignments_missing_identity" 
            ) 
        }) 
    return pd.DataFrame( 
        rows, 
        columns=[ 
            "Organism", 
            "Mapped_Alignments", 
            "Relative_Recruitment_Percent", 
            "Reference_Positions", 
            "Covered_Positions", 
            "Coverage_Breadth_Percent", 
            "Mean_Depth", 
            "Mean_Percent_Identity", 
            "Alignments_With_Identity", 
            "Alignments_Missing_Identity" 
        ] 
    ) 
 
