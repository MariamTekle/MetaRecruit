# MetaRecruit

**A reusable Python tool for organism-level metagenomic fragment recruitment analysis**

MetaRecruit is a command-line bioinformatics tool developed for my Practical Metagenomics final project. It analyzes coordinate-sorted BAM files using a reference-to-organism mapping file, calculates organism-level recruitment measurements, generates fragment recruitment plots (FRPs), and supports comparisons across multiple BAM files. The goal is to make reference-based recruitment analysis easier to reproduce and interpret without calculating each measurement manually.

## Features

- Organism-level analysis of one or more BAM files
- Support for organisms represented by multiple reference sequences
- Configurable minimum mapping quality (MAPQ)
- Input validation and informative error messages
- Tab-separated organism summaries
- Fragment recruitment plots and cross-BAM comparison figures
- Automated input-validation and regression tests

## Recruitment Measurements

1. **Mapped alignments:** Primary mapped alignments assigned to an organism.
2. **Relative recruitment:** Percentage of counted mapped alignments assigned to an organism.
3. **Coverage breadth:** Percentage of reference positions covered by at least one alignment.
4. **Mean depth:** Average alignment depth across reference positions, including zero-coverage positions.
5. **Mean alignment identity:** Mean NM-based percent identity across eligible primary alignments.

Secondary and supplementary alignments are excluded from mapped-alignment counts. Identity is estimated using the NM edit-distance tag relative to aligned query length, excluding soft-clipped bases from that length. Because NM includes substitutions and indels, this is an edit-distance-based estimate, not substitution-only identity.

## Requirements

- Python 3.11
- pysam 0.24.1
- pandas 3.1
- matplotlib 3.11
- SAMtools 1.25

A Conda environment specification is provided in `environment.yml`. Bowtie2 is not required to analyze an existing BAM; it was used separately to prepare validation alignments.

## Installation

Clone the repository:

```bash
git clone https://github.com/MariamTekle/MetaRecruit.git
cd MetaRecruit
```

Create and activate the Conda environment:

```bash
conda env create -f environment.yml
conda activate metarecruit
```

Check the command-line interface:

```bash
python src/metarecruit.py --help
```

## Input Requirements

MetaRecruit requires one or more coordinate-sorted BAM files with readable indexes, a reference-to-organism mapping TSV, and an output directory. Reference identifiers in the mapping must match those in the BAM header.

Create a BAM index if needed:

```bash
samtools index sample_sorted.bam
```

### Reference-to-Organism Mapping

The mapping TSV has **exactly two tab-separated columns**, with **no header**: reference identifier and organism name. Each reference identifier must be unique; several references may map to the same organism.

```text
ref1	Organism_A
ref2	Organism_A
ref3	Organism_B
```

## Usage

### Analyze One BAM File

```bash
python src/metarecruit.py \
  --bam sample_sorted.bam \
  --mapping reference_mapping.tsv \
  --output-dir results/sample
```

### Analyze Multiple BAM Files

```bash
python src/metarecruit.py \
  --bam sample1_sorted.bam sample2_sorted.bam \
  --mapping reference_mapping.tsv \
  --output-dir results/comparison
```

Multiple BAM inputs also produce a cross-BAM comparison figure. The BAMs must use reference identifiers compatible with the same mapping file.

### Apply MAPQ Filtering

```bash
python src/metarecruit.py \
  --bam sample_sorted.bam \
  --mapping reference_mapping.tsv \
  --output-dir results/mapq20 \
  --min-mapq 20
```

### Use a Custom BAM Index

```bash
python src/metarecruit.py \
  --bam sample_sorted.bam \
  --mapping reference_mapping.tsv \
  --index sample_sorted.bam.bai \
  --output-dir results/sample
```

The `--index` option is supported for single-BAM analysis.

### Adjust Reference Plotting Gaps

```bash
python src/metarecruit.py \
  --bam sample_sorted.bam \
  --mapping reference_mapping.tsv \
  --output-dir results/sample \
  --gap-size 10000
```

| Option | Description |
|---|---|
| `--bam` | One or more coordinate-sorted BAM files |
| `--mapping` | Reference-to-organism TSV file |
| `--output-dir` | Output directory |
| `--min-mapq` | Minimum MAPQ; default 0 |
| `--index` | Optional BAM index path for a single BAM |
| `--gap-size` | Reference spacing in FRPs; default 10000 |

## Output Files

For each BAM, MetaRecruit produces `<sample>_organism_summary.tsv` with these columns:

| Column | Description |
|---|---|
| `Organism` | Organism or reference group |
| `Mapped_Alignments` | Primary mapped alignment count |
| `Relative_Recruitment_Percent` | Share of counted mapped alignments |
| `Reference_Positions` | Total reference length |
| `Covered_Positions` | Covered reference positions |
| `Coverage_Breadth_Percent` | Percentage of positions covered |
| `Mean_Depth` | Mean depth, including zero coverage |
| `Mean_Percent_Identity` | Mean NM-based identity |
| `Alignments_With_Identity` | Alignments included in identity estimate |
| `Alignments_Missing_Identity` | Alignments lacking usable identity information |

### Fragment Recruitment Plots

FRPs are saved under `results/<sample>/frp/` (relative to the specified output structure). They display reference position on the X-axis, estimated alignment identity on the Y-axis, recruited fragments, and reference boundaries where applicable. An FRP summary TSV is also generated.

### Cross-BAM Comparison

For multiple BAMs, MetaRecruit generates `bam_comparison.png`, comparing relative recruitment, coverage breadth, and mean depth. Mean depth uses a logarithmic Y-axis when all plotted values are positive.

## Testing

Run the automated test suite:

```bash
python -m unittest discover -s tests -p "test_*.py" -v
```

During development, **16 tests passed**: 13 input-validation tests and three saved-output regression tests. Validation covers missing BAMs, missing indexes, invalid mappings, and reference compatibility. Regression tests compare saved organism summaries with validated baseline TSVs; they do not automatically rerun BAM processing. Some tests rely on local datasets not included in the public repository and may be skipped if unavailable.

## Biological Validation

MetaRecruit was evaluated on an independent ZymoBIOMICS mock-community dataset:

- ENA accession: `ERR2984773`
- Sequencing platform: Illumina MiSeq
- Input: 100,000 R1 reads
- Aligner: Bowtie2 2.5.5 with `--very-sensitive`
- Reference collection: ZymoBIOMICS nucleotide genomes
- Organisms represented: 10; reference sequences: 7,218

### Alignment Results

| Measurement | Result |
|---|---:|
| Total reads | 100,000 |
| Aligned exactly once | 85,384 |
| Aligned more than once | 4,964 |
| Unaligned | 9,652 |
| Overall alignment rate | 90.35% |

MetaRecruit counted **90,348 primary mapped alignments**, matching the independent SAMtools count.

### Independent Numerical Checks

| Measurement | *Bacillus subtilis* | *Escherichia coli* |
|---|---:|---:|
| Reference positions | 4,045,677 | 4,875,441 |
| Covered positions | 1,299,940 | 1,417,499 |
| Coverage breadth | 32.13% | 29.07% |
| Mean depth | 0.39x | 0.35x |

The *E. coli* reference measurements combine two reference sequences. Its independently calculated mean identity was **98.35%**, matching MetaRecruit to two decimals.

At **MAPQ >= 20**, SAMtools and MetaRecruit each counted **78,323 primary mapped alignments**. See [`docs/zymo_validation_report.md`](docs/zymo_validation_report.md).

## Scientific Validation and Comparative Analysis

Additional evaluations tested the effects of alignment method, reference selection, and runtime in the tested environment.

### BWA-MEM Versus Bowtie2

The same 100,000-pair subset of human gut sample `SRS011452` was aligned against the same gut references with both aligners.

| Measurement | BWA-MEM | Bowtie2 |
|---|---:|---:|
| Primary mapped alignments | 25,899 | 10,814 |
| Coverage breadth | 17.23% | 10.31% |
| Mean depth | 0.31x | 0.17x |
| Mean alignment identity | 93.30% | 94.70% |
| Soft-clipped alignments | 15,094 | 0 |

BWA-MEM recruited more alignments and covered more reference positions; Bowtie2 reported higher mean identity among retained alignments. These are method-dependent results, not proof that either aligner is universally more accurate.

Supporting files:

- [`docs/gut_bwa_comparison.tsv`](docs/gut_bwa_comparison.tsv)
- [`docs/gut_bowtie2_comparison.tsv`](docs/gut_bowtie2_comparison.tsv)
- [`docs/aligner_clipping_comparison.tsv`](docs/aligner_clipping_comparison.tsv)

### Reference-Selection Sensitivity

The same Zymo reads were aligned against combined microbial references and individual organism references.

| Organism | Combined references | Individual reference | Change |
|---|---:|---:|---:|
| *Escherichia coli* | 11,243 | 12,127 | +7.86% |
| *Salmonella enterica* | 11,589 | 12,470 | +7.60% |

The increase with individual references illustrates the influence of competitive mapping. Supporting files:

- [`docs/reference_bias_ecoli.tsv`](docs/reference_bias_ecoli.tsv)
- [`docs/reference_bias_salmonella.tsv`](docs/reference_bias_salmonella.tsv)

### Performance and Existing-Tool Context

An initial runtime benchmark was **55.95 seconds** in the tested environment. It is not a scaling guarantee. See [`docs/performance_benchmark.tsv`](docs/performance_benchmark.tsv).

SAMtools, CoverM, and anvi'o already provide useful alignment, coverage, and visualization capabilities. MetaRecruit brings a focused set of recruitment measurements and plots together for cross-BAM comparison rather than replacing these tools. See [`docs/literature_comparison.md`](docs/literature_comparison.md).

## Scientific Limitations

1. **Reference selection:** Organisms without suitable references may be missed or underrepresented.
2. **Competitive mapping and multi-mapping:** Similar regions can affect organism assignment.
3. **Sequencing depth:** Low depth may reduce coverage breadth.
4. **Genome size:** Counts and depth are affected by reference length.
5. **Alignment identity:** NM-based estimates depend on indels, clipping, and aligner behavior.
6. **Relative recruitment:** Recruitment percentages are not direct cellular abundance estimates.

The Zymo validation used a 100,000-read R1 subset rather than the full paired-end dataset. The gut and Zymo datasets used different reference collections, demonstrating functionality in different settings but **not** a direct ecological comparison against identical references. Recruitment supports interpretation but does not independently prove organism presence.

## Reproducibility

The repository includes Python source code, `environment.yml`, automated tests, validated baseline summaries, an example BAM with expected outputs, biological validation documentation, and scientific comparison files. The example workflow generated an organism summary identical to the expected TSV in the existing Conda environment. A Conda dry run resolved the environment on macOS (`osx-64`), but a fresh installation on another computer was not tested. Large experimental BAMs and downloaded reference collections are not included in the repository.

## References and Resources

- [Bowtie2](https://bowtie-bio.sourceforge.net/bowtie2/)
- [SAMtools](https://www.htslib.org/)
- [pysam](https://pysam.readthedocs.io/)
- [CoverM](https://github.com/wwood/CoverM)
- [anvi'o](https://anvio.org/)
- [ZymoBIOMICS reference collection](https://s3.amazonaws.com/zymo-files/BioPool/ZymoBIOMICS.STD.refseq.v2.zip)
- [European Nucleotide Archive: ERR2984773](https://www.ebi.ac.uk/ena/browser/view/ERR2984773)

## Project Information

- **Project:** MetaRecruit
- **Course:** Practical Metagenomics
- **Author:** Mariam Tekle
- **Repository:** https://github.com/MariamTekle/MetaRecruit
- **Purpose:** Graduate-level bioinformatics software development and metagenomic recruitment analysis.

The project demonstrates reusable software design, quantitative metagenomic analysis, independent validation, and reproducible scientific reporting.
