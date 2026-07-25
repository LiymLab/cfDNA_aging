# cfDNA_aging
# Systematic analysis of cfDNA methylation-based aging clock and cell-type deconvolution

This repository contains scripts used to generate results for a cfDNA methylation-based aging analysis project, including data preprocessing, DNA methylation-based age prediction, epigenome-wide association study (EWAS), differentially methylated CpG site (DMCT) identification, and cell-type deconvolution analysis.

## 1. DataProcessing/

This directory contains scripts used for preprocessing cfDNA methylation sequencing data, including WGBS and cfTAPS datasets.

- `Data_quality_control.sh`:  
  This script is used to perform sequencing data quality control, including read quality assessment and filtering.

- `WGBS_data_process.sh`:  
  This script is used to process whole-genome bisulfite sequencing (WGBS) data, including alignment, methylation extraction, and generation of CpG methylation profiles.

- `cfTAPs_data_process.sh`:  
  This script is used to process cfTAPS sequencing data, including alignment, methylation calling, and generation of cfDNA methylation profiles.


## 2. DataAnalysis/

This directory contains scripts for downstream cfDNA methylation analysis, including aging clock construction, EWAS, differential methylation analysis, and methylation-based cell-type deconvolution.

### 2.1 Aging_Clock/

This directory contains scripts used to develop and validate cfDNA methylation-based aging clocks.

- `train_aging_clock.R`:  
  This script is used to train the cfDNA methylation aging clock model using training cohorts. Feature selection and model fitting are performed to identify age-associated CpG sites.

- `val_aging_clock.R`:  
  This script is used to evaluate the performance of the trained aging clock in independent validation cohorts.


### 2.2 EWAS_call/

This directory contains scripts used for epigenome-wide association studies (EWAS).

- `EWAS_call.R`:  
  This script is used to identify age-associated differentially methylated CpG sites by performing statistical association analysis between CpG methylation levels and chronological age.


### 2.3 DMCT_call/

This directory contains scripts used for identifying differentially methylated cell-type markers.

- `DMCT_call.R`:  
  This script is used to identify differentially methylated CpG sites between cell types or conditions for downstream cell-type-specific methylation analysis.


### 2.4 Deconvolution/

This directory contains scripts for methylation-based cfDNA cell-type deconvolution analysis.

- `TAPs_onehot_encoding.py`:  
  This script is used to encode methylation patterns from cfTAPS sequencing data into the required format for cell-type deconvolution.

- `read_CpG_summary.sh`:  
  This script is used to extract and summarize CpG methylation information from processed sequencing results.

- `run_celfeer.sh`:  
  This script is used to perform cfDNA cell-type deconvolution using the CELFEER method.


## Requirements

The analysis was performed using the following software environments:

- R (version ≥ 4.0)
- Python (version ≥ 3.8)
- Required R packages:
  - limma
  - glmnet
  - dplyr
  - matrixStats
  - caret
  - pROC
  - Other dependencies specified in individual scripts

- Required Python packages:
  - numpy
  - pandas
  - scikit-learn


## Workflow overview

The general analysis workflow is:

1. Raw sequencing data preprocessing:
   - Quality control
   - Alignment
   - Methylation calling
   - Generation of CpG methylation profiles

2. cfDNA methylation aging clock construction:
   - Training cohort model construction
   - Independent cohort validation

3. Methylation-based biological analysis:
   - EWAS analysis
   - Identification of differential methylation markers

4. Cell-type deconvolution:
   - Methylation feature encoding
   - cfDNA cell-type proportion estimation


## Authors

LiymLab


## License

These scripts are provided for academic research purposes only.  
Commercial use is not permitted without prior permission from the authors.
