# RNA-seq-Differential-Expression-Analysis
A reproducible bioinformatics workflow for transcriptomic analysis.

### Project base : What transcriptional changes are induced by dexamethasone treatment in smooth muscle cells in the human respiratory tract?
### Dataset : Airway from Bioconductor.
### Technologies : R, Python, DESeq2, Bioconductor, Pandas, Matplotlib, Git, Docker

## Introduction

### What is the Airway dataset 

The Airway dataset comes from a study on the effect of dexamethasone, a glucocorticoid, on gene expression in human airway smooth muscle cells. This educational dataset consists of eight samples: four cell lines, each measured under two conditions (untreated and treated).

In this dataset, each line is representative of a gene and each column is related to a sample. The metadata describe every samples used for the experiment.

## Step 1 : Data extraction and control 

the data extraction has been performed using the R script "01_import_data". This script performs a first check and exports the counts and metadata in 2 csv files. 

The data integrity is then verifid using a simple python script ("01_validate_data"). This script verifies that no data is missing or was incorrectly written during the exctract and export.