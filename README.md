# MetaRecruit 
### A reusable Python tool for organism-level metagenomic fragment recruitment analysis 
MetaRecruit is a command-line bioinformatics tool developed for my Practical Metagenomics final project. 
The tool analyzes coordinate-sorted BAM files using a reference-to-organism mapping file. It calculates organism-level recruitment measurements, generates fragment recruitment plots, and supports comparisons across multiple BAM files. 
The goal of MetaRecruit is to make reference-based recruitment analysis more reproducible and easier to interpret without requiring users to calculate each measurement manually. 
## Features 
MetaRecruit provides: 
- Organism-level analysis of one or more BAM files 
- Support for organisms represented by multiple reference sequences 
- Configurable minimum mapping quality (MAPQ) 
- Input validation and informative error messages 
- Tab-separated summary files 
- Fragment recruitment plots (FRPs) 
- Cross-BAM comparison figures 
- Automated validation and regression tests 
### Recruitment measurements 
MetaRecruit calculates five main measurements: 
1. **Mapped alignments:** Number of primary mapped alignments assigned to an organism. 
2. **Relative recruitment:** Percentage of counted mapped alignments assigned to each organism. 
3. **Coverage breadth:** Percentage of reference positions covered by at least one alignment. 
4. **Mean depth:** Average alignment depth across the organism's reference positions, including positions with zero coverage. 
5. **Mean alignment identity:** Mean NM-based percent identity across eligible primary alignments. 
Secondary and supplementary alignments are excluded from mapped-alignment counts. 
## Requirements 
MetaRecruit requires: 
- Python 3.11 
- pysam 0.24.1 
- pandas 3.1 
- matplotlib 3.11 
- Samtools 1.25 
A Conda environment specification is provided in `environment.yml`. 
Bowtie2 is not required to analyze an existing BAM file. It was used separately to prepare the ZymoBIOMICS validation dataset. 
## Installation 
Clone the repository: 
```bash 
git clone <REPOSITORY_URL> 
cd MetaRecruit 
``` 
Replace `<REPOSITORY_URL>` with the actual GitHub repository URL. 
Create the Conda environment: 
```bash 
conda env create -f environment.yml 
``` 
Activate the environment: 
```bash 
conda activate metarecruit 
``` 
Confirm that the command-line interface works: 
```bash 
python src/metarecruit.py --help 
``` 
## Input Requirements 
MetaRecruit requires three main inputs: 
1. One or more coordinate-sorted BAM files 
2. A reference-to-organism mapping TSV 
3. An output directory 
### BAM files 
Input BAM files must: 
- Be in BAM format 
- Be coordinate-sorted 
- Have a readable BAM index 
- Contain reference identifiers represented in the mapping file 
A BAM index can be generated using: 
```bash 
samtools index sample_sorted.bam 
``` 
### Reference-to-organism mapping 
The mapping file must contain exactly two tab-separated columns: 
- Reference identifier 
- Organism name 
The file must not contain a header. 
Example: 
```text 
ref1    Organism_A 
ref2    Organism_A 
ref3    Organism_B 
``` 
Multiple reference sequences can be assigned to the same organism. 
Each reference identifier must be unique. 
Reference identifiers must match the names in the BAM header. 
## Usage 
### Analyze one BAM file 
```bash 
python src/metarecruit.py \ 
  --bam sample_sorted.bam \ 
  --mapping reference_mapping.tsv \ 
  --output-dir results/sample 
``` 
This generates an organism-level summary and fragment recruitment plots. 
### Analyze multiple BAM files 
```bash 
python src/metarecruit.py \ 
  --bam sample1_sorted.bam sample2_sorted.bam \ 
  --mapping reference_mapping.tsv \ 
  --output-dir results/comparison 
``` 
When two or more BAM files are provided, MetaRecruit also generates a cross-BAM comparison figure. 
All BAM files in a comparison must use reference identifiers compatible with the supplied mapping. 
### Apply MAPQ filtering 
```bash 
python src/metarecruit.py \ 
  --bam sample_sorted.bam \ 
  --mapping reference_mapping.tsv \ 
  --output-dir results/mapq20 \ 
  --min-mapq 20 
``` 
This retains eligible alignments with mapping quality of at least 20. 
### Use a custom BAM index 
```bash 
python src/metarecruit.py \ 
  --bam sample_sorted.bam \ 
  --mapping reference_mapping.tsv \ 
  --index sample_sorted.bam.bai \ 
  --output-dir results/sample 
``` 
The `--index` option is supported for single-BAM analysis. 
### Adjust reference plotting gaps 
```bash 
python src/metarecruit.py \ 
  --bam sample_sorted.bam \ 
  --mapping reference_mapping.tsv \ 
  --output-dir results/sample \ 
  --gap-size 10000 
``` 
The gap size controls the spacing between reference sequences in fragment recruitment plots. 
## Command-Line Options 
| Option | Description | 
|---|---| 
| `--bam` | One or more coordinate-sorted BAM files | 
| `--mapping` | Reference-to-organism TSV file | 
| `--output-dir` | Output directory | 
| `--min-mapq` | Minimum mapping quality; default 0 | 
| `--index` | Optional index path for a single BAM | 
| `--gap-size` | Gap between reference sequences in FRPs; default 10000 | 
## Output Files 
For each BAM file, MetaRecruit generates an organism-level summary: 
```text 
<sample>_organism_summary.tsv 
``` 
The summary includes: 
| Column | Description | 
|---|---| 
| Organism | Organism or reference group name | 
| Mapped_Alignments | Primary mapped alignment count | 
| Relative_Recruitment_Percent | Percentage of counted mapped alignments | 
| Reference_Positions | Total reference length | 
| Covered_Positions | Reference positions with coverage | 
| Coverage_Breadth_Percent | Percentage of covered positions | 
| Mean_Depth | Average depth including zero-coverage positions | 
| Mean_Percent_Identity | Mean NM-based alignment identity | 
| Alignments_With_Identity | Alignments included in identity calculation | 
| Alignments_Missing_Identity | Alignments lacking usable identity information | 
### Fragment recruitment plots 
FRPs are saved under: 
```text 
results/<sample>/frp/ 
``` 
Each plot displays: 
- Reference position on the X-axis 
- Alignment percent identity on the Y-axis 
- Recruitment points representing alignments 
- Boundaries between reference sequences when applicable 
The FRP directory also contains a summary TSV. 
### Cross-BAM comparison 
For multiple BAM inputs, MetaRecruit generates: 
```text 
bam_comparison.png 
``` 
The figure compares: 
1. Relative recruitment 
2. Coverage breadth 
3. Mean depth 
Mean depth uses a logarithmic Y-axis when all plotted depth values are positive. 
## Testing 
MetaRecruit includes automated tests using Python's built-in `unittest` framework. 
Run the complete test suite: 
```bash 
python -m unittest discover -s tests -p "test_*.py" -v 
``` 
During development, 16 automated tests passed: 
- 13 input-validation tests 
- 3 saved-output regression tests 
The validation tests cover mapping errors, missing BAM files, missing indexes, and reference compatibility. 
The regression tests compare previously generated organism summaries with validated baseline TSV files. 
These regression tests do not automatically rerun BAM processing. 
Some tests require local validation datasets that are not necessarily included in the public repository. Tests dependent on unavailable datasets may be skipped. 
## Biological Validation 
MetaRecruit was evaluated using an independent ZymoBIOMICS microbial community dataset. 
### Dataset 
- ENA accession: ERR2984773 
- Sequencing platform: Illumina MiSeq 
- Input: 100,000 R1 reads 
- Alignment tool: Bowtie2 2.5.5 
- Alignment preset: `--very-sensitive` 
- Reference collection: ZymoBIOMICS nucleotide genomes 
- Organisms represented: 10 
- Reference sequences: 7,218 
### Alignment results 
| Measurement | Result | 
|---|---:| 
| Total reads | 100,000 | 
| Reads aligned exactly once | 85,384 | 
| Reads aligned more than once | 4,964 | 
| Unaligned reads | 9,652 | 
| Overall alignment rate | 90.35% | 
MetaRecruit counted 90,348 primary mapped alignments. 
This matched the independent Samtools count exactly. 
### Independent numerical checks 
Coverage breadth and mean depth were independently checked using Samtools. 
For *Bacillus subtilis*: 
- Reference positions: 4,045,677 
- Covered positions: 1,299,940 
- Coverage breadth: 32.13% 
- Mean depth: 0.39× 
For *Escherichia coli*, measurements were verified across two reference sequences: 
- Combined reference positions: 4,875,441 
- Combined covered positions: 1,417,499 
- Coverage breadth: 29.07% 
- Mean depth: 0.35× 
Mean alignment identity for *E. coli* was independently calculated as 98.35%, matching MetaRecruit at two-decimal precision. 
### MAPQ validation 
At MAPQ ≥ 20: 
- Samtools retained 78,323 primary mapped alignments. 
- MetaRecruit retained 78,323 primary mapped alignments. 
The filtered alignment counts matched exactly. 
The complete Zymo validation report is available in: 
```text 
docs/zymo_validation_report.md 
``` 
## Scientific Limitations 
MetaRecruit is a reference-based recruitment analysis tool. Its results depend on the selected references and alignment methods. 
Important limitations include: 
1. **Reference-selection bias:** Organisms without suitable references may be missed or underrepresented. 
2. **Competitive mapping:** Reads can align to similar regions across different references, affecting assignment. 
3. **Multi-mapping:** Some reads have multiple possible alignment locations. 
4. **Sequencing depth:** Low read depth can reduce coverage breadth. 
5. **Genome size:** Recruitment counts and depth are influenced by reference genome length. 
6. **Alignment identity:** The NM-based identity estimate can be affected by soft clipping, insertions, and deletions. 
7. **Relative recruitment:** Recruitment percentages are not equivalent to cellular abundance. 
The Zymo validation used a 100,000-read R1 subset rather than the complete paired-end dataset. 
Although numerical results were independently checked, this analysis does not establish unbiased taxonomic abundance estimation. 
## Reproducibility 
The repository includes: 
- Python source code 
- Conda environment specification 
- Automated tests 
- Validated baseline summaries 
- Biological validation documentation 
The environment specification was successfully resolved using a Conda dry run on macOS (`osx-64`). 
A fresh installation on another computer has not yet been tested. 
Large BAM files and downloaded reference collections may be excluded from the public repository because of their size. 
## References and Resources 
Bowtie2: 
https://bowtie-bio.sourceforge.net/bowtie2/ 
Samtools: 
https://www.htslib.org/ 
pysam: 
https://pysam.readthedocs.io/ 
ZymoBIOMICS reference collection: 
https://s3.amazonaws.com/zymo-files/BioPool/ZymoBIOMICS.STD.refseq.v2.zip 
European Nucleotide Archive, ERR2984773: 
https://www.ebi.ac.uk/ena/browser/view/ERR2984773 
## Project Information 
Project: MetaRecruit 
Course: Practical Metagenomics 
Author: Mariam Tekle 
Purpose: Graduate-level bioinformatics software development and metagenomic recruitment analysis. 
The project was developed to demonstrate reusable software design, quantitative metagenomic analysis, independent validation, and reproducible scientific reporting. 
 
