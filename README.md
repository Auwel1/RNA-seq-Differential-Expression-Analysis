# RNA-seq-Differential-Expression-Analysis
A reproducible bioinformatics workflow for transcriptomic analysis.

### Project base : What transcriptional changes are induced by dexamethasone treatment in smooth muscle cells in the human respiratory tract?
### Dataset : Airway from Bioconductor.
### Technologies : R, Python, DESeq2, Bioconductor, Pandas, Matplotlib, Git, Docker

## Introduction

### What is the Airway dataset 

The Airway dataset comes from a study on the effect of dexamethasone, a glucocorticoid, on gene expression in human airway smooth muscle cells. This educational dataset consists of eight samples: four cell lines, each measured under two conditions (untreated and treated). 

In this dataset, each line is representative of a gene and each column is related to a sample. The metadata describe every samples used for the experiment.

Source : http://www.ncbi.nlm.nih.gov/pubmed/24926665

## Step 1 : Data extraction

the data extraction has been performed using the R script "01_import_data". This script performs a first check and exports the counts and metadata in 2 csv files. 
The counts represents the number of hits for a specific cDNA (from RNA fragment reverse transcription) over a genome.

The data integrity is then verifid using a simple python script ("01_validate_data.R"). This script verifies that no data is missing or was incorrectly written during the exctract and export. The counts data will not be processed as the DESeq2 method already estimate normalization factors and the dispersion from it.

|            | samplename | cell    | dex   | albut | Run          | avgLength | Experiment   | Sample    | BioSample    |
|  -------   | ---------- | ------  | ----- | ------| ------------ | ---       |  ---------   | --------- | -----------  |
| SRR1039508 | GSM1275862 | N61311  | untrt | untrt |	SRR1039508 | 126       |	SRX384345 |	SRS508568 |	SAMN02422669 |
| SRR1039509 | GSM1275863 | N61311  | trt   | untrt |	SRR1039509 | 126       |	SRX384346 |	SRS508567 |	SAMN02422675 |
| SRR1039512 | GSM1275866 | N052611 | untrt | untrt |	SRR1039512 | 126       |	SRX384349 |	SRS508571 |	SAMN02422678 |
| SRR1039513 | GSM1275867 | N052611 | trt	| untrt |	SRR1039513 | 87        |	SRX384350 |	SRS508572 |	SAMN02422670 |
| SRR1039516 | GSM1275870 | N080611 | untrt	| untrt |	SRR1039516 | 120       |	SRX384353 |	SRS508575 |	SAMN02422682 |
| SRR1039517 | GSM1275871 |	N080611 | trt	| untrt |	SRR1039517 | 126       |	SRX384354 |	SRS508576 |	SAMN02422673 |
| SRR1039520 | GSM1275874 |	N061011 | untrt	| untrt |	SRR1039520 | 101       |	SRX384357 |	SRS508579 |	SAMN02422683 |
| SRR1039521 | GSM1275875 |	N061011 | trt	| untrt |	SRR1039521 | 98        | 	SRX384358 |	SRS508580 |	SAMN02422677 |

Above, you can see the Metadata extracted from the Airway dataset. This table contains all we need to know about each samples and will help us later to perform the comparison between treated an untreated cell lines. 

## Step 2 : Quality control

Now that we extracted the Airway dataset properly, we can check the quality of our data.
Below this paragraph, you can observe a table containing a summary of what we will find in our count dataframe.

 | sample     | library_size | detected_genes | median_count | Abs_count |
 | ---------- | ------------ | -------------- | ------------ | --------- |
 | SRR1039508 |    20637971  |        24633   |         0    | 0.6131570 |
 | SRR1039509 |    18809481  |        24527   |         0    | 0.6148217 |
 | SRR1039512 |    25348649  |        25699   |         0    | 0.5964163 |
 | SRR1039513 |    15163415  |        23124   |         0    | 0.6368548 |
 | SRR1039516 |    24448408  |        25508   |         0    | 0.5994158 |
 | SRR1039517 |    30818215  |        25998   |         0    | 0.5917207 |
 | SRR1039520 |    19126151  |        24662   |         0    | 0.6127016 |
 | SRR1039521 |    21164133  |        23991   |         0    | 0.6232392 |

No tendancy can be seen between the treated/untreated library sizes and the number of detected genes.
The median count is setted up to 0 because we have no hit for more than the half of the genome in each case (cf. Abs_count). 

### VST and PCA 

Raw counts have a mean-variance relationship: highly expressed genes generally have higher variance. 
The VST (variance stabilizing transformation) transformation of DESeq2 is designed to make variances more comparable for exploration and graphics. It does'nt replaces raw counts in the DESeq2 model.

The VST and PCA were performed by our second R script "02_quality_control.R".
This script will define the untrt (untreated) condition as reference to observe if any significant difference can be observed between treated and untreated transcriptome. 

To achieve our goal we will use a DESeq2 object "dds" (DESeqDataSet) composed of the count data, metadata and a statistical function named "design" defined in the script as *desgin = ~cell + dex* 

This function is a generalized linear model and DESeq2 use it with a negative binomial distribution represented by the following formula : 

*** $$\[K_{ij} \sim NB(\mu_{ij},\alpha_i)\]$$ ***

where :  
- $$\(K_{ij}\)$$ : is the number of counts observed for a gene *i* in the sample *j*
- $$\(\mu_{ij}\)$$ : the mean number of expected counts
- $$\(\alpha_i\)$$ : gene dependant dispersion

The relation between this variables and the mean value is :

$$\[\boxed{\log(\mu_{ij}) =\log(s_j) + \beta_{i,0} + \beta_{i,cell} + \beta_{i,dex}}\]$$

$$log(s_j)$$ represents the normalization factor associated with the sequencing depth of the sample.
The coefficients $$\(\beta\)$$ represent the effects estimated by the model.