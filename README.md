# rnaseq-star-nextflow
Automated RNA-seq analysis pipeline with Nextflow: FASTQ QC, STAR alignment, and gene-level quantification

# RNA-seq Analysis Pipeline (Nextflow)
 
End-to-end RNA-seq pipeline using **Nextflow DSL2**.
 
## Workflow

- FASTQ QC

- STAR alignment

- featureCounts gene quantification

- DESeq2 differential expression

- PCA & Volcano plots
 
## Requirements

- Nextflow >= 25.x

- Docker or Conda

- STAR

- Subread (featureCounts)

- R + DESeq2
 
## Run locally

```bash

nextflow run main.nf -profile local
