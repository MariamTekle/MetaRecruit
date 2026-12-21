# MetaRecruit: Independent Biological Validation 
## 1. Objective 
The purpose of this validation was to evaluate MetaRecruit using 
an additional biological sequencing dataset, beyond the original 
human gut sample and synthetic demonstration data. 
I used a ZymoBIOMICS mock microbial community to assess whether 
MetaRecruit could process a different sequencing dataset, calculate 
organism-level recruitment measurements, and produce results 
consistent with independent bioinformatics calculations. 
The validation focused on technical accuracy and reproducibility. 
Recruitment percentages were not treated as direct estimates of 
biological abundance. 
## 2. Dataset 
Dataset: ZymoBIOMICS microbial community 
ENA accession: ERR2984773 
Sequencing platform: Illumina MiSeq 
Input: 100,000 R1 reads 
Input format: Compressed FASTQ 
Alignment mode: Single-end 
The reads were obtained from an existing Practical Metagenomics 
coursework dataset. The file contained the first 100,000 R1 reads 
from the sequencing accession. 
This was a subset of the original sequencing data rather than 
the complete paired-end dataset. 
## 3. Reference Preparation 
The ZymoBIOMICS reference collection was downloaded from: 
https://s3.amazonaws.com/zymo-files/BioPool/ZymoBIOMICS.STD.refseq.v2.zip 
The collection contained nucleotide reference genomes for 
10 microbial organisms. 
Reference sequences per organism: 
| Organism | Reference sequences | 
|---|---:| 
| Bacillus subtilis | 1 | 
| Cryptococcus neoformans | 7,154 | 
| Enterococcus faecalis | 1 | 
| Escherichia coli | 2 | 
| Lactobacillus fermentum | 1 | 
| Listeria monocytogenes | 1 | 
| Pseudomonas aeruginosa | 1 | 
| Saccharomyces cerevisiae | 51 | 
| Salmonella enterica | 2 | 
| Staphylococcus aureus | 4 | 
| Total | 7,218 | 
A Python preparation script combined the nucleotide reference 
sequences into one FASTA file. 
Each reference sequence received a unique identifier, and a 
corresponding reference-to-organism mapping file was generated. 
The original downloaded reference genomes were preserved. 
Reference preparation script: 
src/prepare_zymo_reference.py 
Combined reference: 
data/zymo_reference/zymo_combined.fasta 
Reference mapping: 
data/zymo_reference/zymo_mapping.tsv 
## 4. Read Alignment 
Bowtie2 version 2.5.5 was used to align the sequencing reads 
against the combined reference. 
The alignment used the --very-sensitive preset and four threads. 
The reads were processed as single-end sequences because only 
the R1 subset was available. 
The resulting SAM file was converted into a coordinate-sorted 
BAM using Samtools. 
The BAM was indexed before MetaRecruit analysis. 
### Alignment command 
```bash 
conda run -n biomarker_align bowtie2 \ 
  -x ~/Desktop/MetaRecruit/data/zymo_reference/zymo_index \ 
  -U ~/Downloads/megan_hw/megan_hw/scripts/data/zymo_R1.fastq.gz \ 
  -p 4 \ 
  --very-sensitive \ 
  -S ~/Desktop/MetaRecruit/data/zymo_alignment/zymo_aligned.sam 
``` 
### Alignment results 
| Measurement | Result | 
|---|---:| 
| Input reads | 100,000 | 
| Reads aligned exactly once | 85,384 | 
| Reads aligned more than once | 4,964 | 
| Reads not aligned | 9,652 | 
| Overall alignment rate | 90.35% | 
A total of 90,348 reads aligned to at least one reference location. 
The Bowtie2 alignment summary distinguishes uniquely aligned 
reads from reads with multiple possible alignment locations. 
## 5. MetaRecruit Analysis 
MetaRecruit was run using the coordinate-sorted Zymo BAM and 
the corresponding reference-to-organism mapping file. 
### Command 
```bash 
python ~/Desktop/MetaRecruit/src/metarecruit.py \ 
  --bam ~/Desktop/MetaRecruit/data/zymo_alignment/zymo_sorted.bam \ 
  --mapping ~/Desktop/MetaRecruit/data/zymo_reference/zymo_mapping.tsv \ 
  --output-dir ~/Desktop/MetaRecruit/results/zymo_validation \ 
  --min-mapq 0 
``` 
MetaRecruit calculated five organism-level measurements: 
1. Mapped primary alignments 
2. Relative recruitment 
3. Coverage breadth 
4. Mean sequencing depth 
5. Mean alignment identity 
The program also generated an organism-level TSV summary and 
fragment recruitment plots for all 10 organisms. 
## 6. Recruitment Results 
| Organism | Mapped alignments | Relative recruitment (%) | Coverage breadth (%) | Mean depth (x) | Mean identity (%) | 
|---|---:|---:|---:|---:|---:| 
| Bacillus subtilis | 10,500 | 11.62 | 32.13 | 0.39 | 98.54 | 
| Cryptococcus neoformans | 1,231 | 1.36 | 0.63 | 0.01 | 98.07 | 
| Enterococcus faecalis | 10,712 | 11.86 | 42.30 | 0.57 | 98.60 | 
| Escherichia coli | 11,243 | 12.44 | 29.07 | 0.35 | 98.35 | 
| Lactobacillus fermentum | 9,318 | 10.31 | 49.45 | 0.73 | 98.23 | 
| Listeria monocytogenes | 10,251 | 11.35 | 39.59 | 0.51 | 98.76 | 
| Pseudomonas aeruginosa | 14,242 | 15.76 | 26.91 | 0.31 | 98.05 | 
| Saccharomyces cerevisiae | 1,403 | 1.55 | 1.58 | 0.02 | 98.30 | 
| Salmonella enterica | 11,589 | 12.83 | 30.15 | 0.36 | 98.32 | 
| Staphylococcus aureus | 9,859 | 10.91 | 38.48 | 0.54 | 98.67 | 
All 10 organisms had mapped alignments. 
The eight bacterial organisms accounted for most of the 
recruitment, while the two fungal organisms had lower 
recruitment percentages. 
Mean alignment identity was consistently high, ranging from 
98.05% to 98.76%. 
Coverage breadth varied substantially across organisms. 
These findings demonstrate successful organism-level analysis, 
but do not independently establish accurate biological 
abundance estimates. 
## 7. Independent Numerical Verification 
### 7.1 Mapped alignments 
Samtools was used to independently count mapped primary 
alignments. 
Command: 
```bash 
samtools view -c -F 0x904 \ 
  ~/Desktop/MetaRecruit/data/zymo_alignment/zymo_sorted.bam 
``` 
Results: 
Bowtie2 mapped reads: 90,348 
Samtools primary mapped alignments: 90,348 
MetaRecruit summed mapped alignments: 90,348 
Difference: 0 
The mapped-alignment count matched exactly. 
### 7.2 Single-reference coverage validation 
Bacillus subtilis was selected because it was represented by 
one reference sequence. 
Samtools depth was used to independently calculate coverage. 
| Measurement | MetaRecruit | Samtools | 
|---|---:|---:| 
| Reference positions | 4,045,677 | 4,045,677 | 
| Covered positions | 1,299,940 | 1,299,940 | 
| Coverage breadth (%) | 32.13 | 32.13 | 
| Mean depth (x) | 0.39 | 0.39 | 
Reference and covered-position counts matched exactly. 
Coverage breadth and mean depth matched at the reported 
two-decimal precision. 
### 7.3 Multi-reference coverage validation 
Escherichia coli was selected to verify aggregation across 
two reference sequences. 
Samtools results: 
| Measurement | Reference 0001 | Reference 0002 | 
|---|---:|---:| 
| Reference positions | 110,007 | 4,765,434 | 
| Covered positions | 41,034 | 1,376,465 | 
| Coverage breadth (%) | 37.30 | 28.88 | 
| Mean depth (x) | 0.46 | 0.34 | 
Combined reference positions: 4,875,441 
Combined covered positions: 1,417,499 
Combined coverage breadth: 29.07% 
Combined mean depth: 0.35x 
These results matched MetaRecruit's organism-level summary. 
The test supports correct aggregation across multiple 
reference sequences. 
### 7.4 Alignment identity validation 
An independent AWK calculation used the NM edit-distance tag 
and read length to estimate mean alignment identity. 
Escherichia coli results: 
Alignments checked: 11,243 
Independent mean identity: 98.35% 
MetaRecruit mean identity: 98.35% 
The values matched at two-decimal precision. 
This identity measure is based on edit distance divided by 
read length. It should not be interpreted as exact nucleotide 
identity under every possible CIGAR alignment configuration. 
## 8. Fragment Recruitment Plots 
MetaRecruit generated 10 fragment recruitment plots, one for 
each organism. 
The Escherichia coli plot was visually inspected. 
The plot showed: 
- 11,243 primary mapped alignments. 
- Alignment identity concentrated near the upper end of 
  the 0–100% scale. 
- A visible boundary between the two reference sequences. 
- A combined reference-coordinate axis. 
- Readable labels without obvious clipping. 
The remaining nine PNG files were confirmed to exist and 
have nonzero file sizes, but were not individually reviewed. 
## 9. Scientific Limitations 
Several limitations should be considered when interpreting 
these results. 
### 9.1 Subsampled single-end reads 
Only the first 100,000 R1 reads were analyzed. 
The subset does not represent the complete paired-end dataset, 
and it may not fully capture the original community's 
sequencing characteristics. 
### 9.2 Reference-selection bias 
Recruitment depends on which reference genomes are included 
and how closely they match the organisms in the sample. 
Using a combined reference allows reads to compete among 
references, potentially affecting organism assignment. 
This analysis does not establish that all reference-associated 
reads originated uniquely from the corresponding organism. 
### 9.3 Multiple possible alignments 
Bowtie2 reported 4,964 reads with multiple possible alignment 
locations. 
These reads introduce uncertainty in reference assignment. 
The primary-alignment counts should not be interpreted as 
independent confirmation of taxonomic identity. 
### 9.4 Recruitment is not biological abundance 
Relative recruitment represents the distribution of counted 
mapped alignments among the selected references. 
It is influenced by reference representation, genome size, 
alignment behavior, sequencing bias, and the analysis filters. 
It should not be equated directly with cellular abundance 
or theoretical community composition. 
### 9.5 Alignment identity approximation 
Mean alignment identity was calculated using NM edit distance 
relative to read length. 
Soft clipping, insertions, deletions, and alignment structure 
can influence this approximation. 
### 9.6 Coverage interpretation 
Low mean depth limits coverage breadth, especially for larger 
reference genomes. 
The fungal references also contain multiple contigs, including 
7,154 for Cryptococcus neoformans. 
This increases the complexity of interpreting genome-wide 
recruitment patterns. 
## 10. Conclusion 
This validation demonstrated that MetaRecruit could process 
a second biological sequencing dataset and generate 
organism-level recruitment measurements across a diverse 
microbial reference collection. 
The program successfully analyzed 100,000 ZymoBIOMICS reads, 
with 90,348 primary mapped alignments. 
Independent Samtools calculations supported the mapped-read, 
coverage, and depth results. A separate NM-based calculation 
also reproduced the mean alignment identity for E. coli. 
The results support the technical reliability of the 
implemented measurements under the tested conditions. 
At the same time, the analysis highlights why recruitment 
measurements need careful biological interpretation, 
particularly when reference selection, multi-mapping, and 
sequencing depth can influence the results. 
The ZymoBIOMICS validation provides additional evidence of 
MetaRecruit's functionality beyond the original human gut 
sample and synthetic demonstration data. 
## 11. References and Data Sources 
Zymo Research. ZymoBIOMICS Microbial Community Standard, 
reference genome collection: 
https://s3.amazonaws.com/zymo-files/BioPool/ZymoBIOMICS.STD.refseq.v2.zip 
European Nucleotide Archive. 
Sequencing accession ERR2984773: 
https://www.ebi.ac.uk/ena/browser/view/ERR2984773 
Bowtie2: 
https://bowtie-bio.sourceforge.net/bowtie2/ 
Samtools: 
https://www.htslib.org/ 
Note: Full bibliographic references and software citations 
will be finalized for the research paper. 
 
