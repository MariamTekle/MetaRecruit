#!/usr/bin/env python3 
"""Generate comparison figures from MetaRecruit TSV summaries.""" 
import argparse 
from pathlib import Path 
import matplotlib.pyplot as plt 
import pandas as pd 
def create_comparison(summary_files, labels, output_file): 
    """Compare recruitment metrics across BAM summary files.""" 
    if len(summary_files) < 2: 
        raise ValueError("At least two summary files are required.") 
    if len(summary_files) != len(labels): 
        raise ValueError( 
            "Each summary file must have a corresponding label." 
        ) 
    if len(set(labels)) != len(labels): 
        raise ValueError("Dataset labels must be unique.") 
    required_columns = { 
        "Organism", 
        "Relative_Recruitment_Percent", 
        "Coverage_Breadth_Percent", 
        "Mean_Depth" 
    } 
    data = [] 
    for file_path, label in zip(summary_files, labels): 
        table = pd.read_csv(file_path, sep="\t") 
        missing = required_columns - set(table.columns) 
        if missing: 
            raise ValueError( 
                f"Missing columns in {file_path}: {sorted(missing)}" 
            ) 
        if table["Organism"].duplicated().any(): 
            raise ValueError( 
                f"Duplicate organism names in {file_path}" 
            ) 
        table = table.copy() 
        table["Dataset"] = label 
        # Ensure numerical measurements are valid 
        for column in required_columns - {"Organism"}: 
            table[column] = pd.to_numeric( 
                table[column], 
                errors="raise" 
            ) 
        data.append(table) 
    combined = pd.concat(data, ignore_index=True) 
    metrics = [ 
        ( 
            "Relative_Recruitment_Percent", 
            "Relative recruitment (%)" 
        ), 
        ( 
            "Coverage_Breadth_Percent", 
            "Coverage breadth (%)" 
        ), 
        ( 
            "Mean_Depth", 
            "Mean depth (x)" 
        ) 
    ] 
    fig, axes = plt.subplots( 
        3, 1, 
        figsize=(12, 13), 
        constrained_layout=True 
    ) 
    for axis, (column, title) in zip(axes, metrics): 
        pivot = combined.pivot( 
            index="Organism", 
            columns="Dataset", 
            values=column 
        ) 
        pivot = pivot.reindex(columns=labels) 
        pivot.plot( 
            kind="bar", 
            ax=axis, 
            width=0.75 
        ) 
        axis.set_title(title) 
        axis.set_xlabel("") 
        axis.set_ylabel(title) 
        axis.tick_params( 
            axis="x", 
            rotation=20 
        ) 
        axis.legend(title="Dataset") 
        # Use logarithmic scale only for mean depth 
        if column == "Mean_Depth": 
            positive_values = pivot.stack().dropna() 
            if ( 
                not positive_values.empty 
                and (positive_values > 0).all() 
            ): 
                axis.set_yscale("log") 
                axis.set_ylabel( 
                    "Mean depth (x, log scale)" 
                ) 
    output_path = Path(output_file) 
    output_path.parent.mkdir( 
        parents=True, 
        exist_ok=True 
    ) 
    fig.savefig( 
        output_path, 
        dpi=300, 
        bbox_inches="tight" 
    ) 
    plt.close(fig) 
    print( 
        f"Comparison figure saved: {output_path}" 
    ) 
def main(): 
    """Run comparison plotting from the command line.""" 
    parser = argparse.ArgumentParser( 
        description="Compare MetaRecruit organism summaries." 
    ) 
    parser.add_argument( 
        "--summaries", 
        nargs="+", 
        required=True, 
        help="Two or more MetaRecruit summary TSV files." 
    ) 
    parser.add_argument( 
        "--labels", 
        nargs="+", 
        required=True, 
        help="Dataset labels in the same order as the TSV files." 
    ) 
    parser.add_argument( 
        "--output", 
        required=True, 
        help="Output PNG filename." 
    ) 
    args = parser.parse_args() 
    create_comparison( 
        args.summaries, 
        args.labels, 
        args.output 
    ) 
if __name__ == "__main__": 
    main() 
 
