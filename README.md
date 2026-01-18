# DBS-TARGET

DBS-TARGET is a targeted sequencing analysis workflow and downstream
analysis code for the detection and characterization of genomic
variants and fragment size features from dried blood spot (DBS) and
plasma samples.

This repository provides the scripts used in the bioinformatics
pipeline and data analysis for transparency and reproducibility of
the study.

---

## Bioinformatics Pipeline (`scripts/`)

The `scripts/` directory contains shell scripts for processing raw
targeted sequencing data.

Main steps include:

1. Quality control of raw and cleaned FASTQ files (FastQC, fastp)
2. Read alignment to the reference genome (BWA-MEM)
3. Base quality score recalibration (GATK)
4. Variant calling (VarDict / Mutect2)
5. Variant annotation (ANNOVAR)
6. Insert size metrics calculation (Picard)

These scripts are environment- and path-dependent and are provided for
methodological transparency rather than as a turnkey pipeline.

---

## Downstream Analysis (`analysis/`)

The `analysis/` directory contains Python scripts used for downstream
data processing, statistical analysis, and figure generation.

- `extract_mutations.py`: extraction and aggregation of annotated
  variants from ANNOVAR outputs
- `compare_insert_size.py`: comparison of fragment size distributions
  using kernel density estimation and overlap coefficients

---

## Software

Major software tools used in this study include:

FastQC, fastp, BWA, SAMtools, GATK, VarDict, ANNOVAR, Picard, and Python
(with pandas, numpy, scipy, matplotlib, and seaborn).

Detailed software versions and parameters are described in the Methods
section of the manuscript.

---

## Code Availability

All scripts used in this study are available in this GitHub repository.
The code is provided for academic and research purposes.

---

## Citation

If you use this code, please cite the corresponding publication
(described in the manuscript).
