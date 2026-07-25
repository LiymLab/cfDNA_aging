# cfDNA_aging
# Decoding Cell Type Origins of Aging-associated DNA Methylation from Plasma Cell-free DNA

This repository contains scripts used to generate results for a cfDNA methylation-based aging analysis project, including data preprocessing, DNA methylation-based age prediction, epigenome-wide association study (EWAS), differentially methylated CpG site (DMCT) identification, and cell-type deconvolution analysis.

## 1. DataProcessing/

This directory contains scripts used for preprocessing cfDNA methylation sequencing data, including WGBS and cfTAPS datasets.

- `Data_quality_control.sh`:  
  This script is used to perform sequencing data quality control, including methylation bias (M-bias) analysis, fragment size distribution evaluation, and assessment of methylation conversion efficiency.

- `WGBS_data_process.sh`:  
  This script is used to process whole-genome bisulfite sequencing (WGBS) data, including post-alignment BAM filtering using duplicate-removed BAM files and extraction of CpG methylation profiles.

- `cfTAPs_data_process.sh`:  
  This script is used to process cfTAPS sequencing data, including alignment and methylation calling.


## 2. DataAnalysis/

This directory contains scripts for downstream cfDNA methylation analysis, including aging clock construction, EWAS, differentially methylated CpGs in individual cell types analysis, and methylation-based cell-type deconvolution.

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

This directory contains scripts used for identifying differentially methylated CpGs in individual cell types (DMCTs).

- `DMCT_call.R`:  
  This script is used to identify differentially methylated CpGs in individual cell types.


### 2.4 Deconvolution/

This directory contains scripts for methylation-based cfDNA cell-type deconvolution analysis.

- `TAPs_onehot_encoding.py`:  
  This script is used to encode methylation patterns from cfTAPS sequencing data into the required format for cell-type deconvolution.

- `read_CpG_summary.sh`:  
  This script is used to extract and summarize read-level CpG methylation information from processed sequencing results.

- `run_celfeer.sh`:  
  This script is used to perform cfDNA cell-type deconvolution using the CELFEER method.


## Authors

ymli12@suda.edu.cn

syang2003@stu.suda.edu.cn


## License

These scripts are provided for academic research purposes only.  
Commercial use is not permitted without prior permission from the authors.
