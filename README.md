# cfDNA_aging

**Decoding Cell Type Origins of Aging-associated DNA Methylation from Plasma Cell-free DNA**

This repository contains scripts for processing plasma cell-free DNA (cfDNA) methylation data, building a methylation-based age clock, identifying age-associated CpGs, and investigating their cell-type origins.

## Data processing

[`DataProcessing/`](DataProcessing/) contains scripts for cfDNA methylation sequencing quality control and preprocessing.

| Script | Purpose |
| --- | --- |
| [`Data_quality_control.sh`](DataProcessing/Data_quality_control.sh) | Assesses methylation bias (M-bias), fragment size distributions, and methylation conversion efficiency. |
| [`WGBS_data_process.sh`](DataProcessing/WGBS_data_process.sh) | Filters duplicate-removed BAM files after alignment and extracts CpG methylation profiles from whole-genome bisulfite sequencing (WGBS) data. |
| [`cfTAPs_data_process.sh`](DataProcessing/cfTAPs_data_process.sh) | Aligns cfTAPS reads and calls CpG methylation. |

## Data analysis


### Epigenome-wide association study (EWAS)

- [`EWAS_call.R`](DataAnalysis/EWAS/EWAS_call.R) fits a separate ordinary least-squares model for each CpG using `age ~ methylation + sex + batch + depth`. It returns the methylation coefficient and its two-sided P value.
- [`EWAS_analysis.R`](DataAnalysis/EWAS/EWAS_analysis.R) uses existing EWAS results to compare the sex-only and batch-and-depth-adjusted models. It computes Q–Q statistics, compares matched P values and Bonferroni-significant CpG sets, summarizes genomic feature distributions and promoter/intron enrichment, and performs GO/KEGG enrichment using a tested-CpG background and CpG-count weighting. It also evaluates replication in the GSE186458 and BGI datasets using age–methylation correlations, direction concordance, and nominal P values.

### Aging clock

- [`train_aging_clock.R`](DataAnalysis/Aging_Clock/train_aging_clock.R) evaluates the cfDNA methylation age clock using outer 10-fold cross-validation. Within each outer training fold, it filters CpGs for missingness and screens for age associations by ordinary least squares, adjusting for sex, batch, and sequencing depth. Candidate CpGs have Bonferroni-adjusted P values below 0.05. An inner 10-fold cross-validation on these candidates selects the LASSO penalty (`lambda.min`). The model is refitted on the full outer training fold and evaluated on the held-out samples. The script summarizes age prediction performance across pooled out-of-fold predictions and reports CpG selection frequencies.
- [`val_aging_clock.R`](DataAnalysis/Aging_Clock/val_aging_clock.R) evaluates the trained methylation age clock in independent validation cohorts.

### Cell-type deconvolution and group selection

- [`TAPs_onehot_encoding.py`](DataAnalysis/Deconvolution/TAPs_onehot_encoding.py) encodes read-level cfTAPS methylation patterns for cell-type deconvolution.
- [`read_CpG_summary.sh`](DataAnalysis/Deconvolution/read_CpG_summary.sh) extracts and summarizes read-level CpG methylation information.
- [`run_celfeer.sh`](DataAnalysis/Deconvolution/run_celfeer.sh) estimates cfDNA cell-type proportions with CelFEER.
- [`select_cell_type_groups.py`](DataAnalysis/Deconvolution/select_cell_type_groups.py) selects a CpG variance panel and the number of cell-type groups by maximizing the mean silhouette score across evaluated settings. For exact ties, it prefers fewer groups and then the smaller CpG percentage. It rebuilds the selected Ward clustering from the Euclidean distance matrix, verifies the silhouette score, and assigns cell types to groups.

### Detecting differential DNA methylation at cell-type resolution using TCA

- [`TCA_call.R`](DataAnalysis/TCA/TCA_call.R) aggregates reference cell-type proportions into 12 groups and uses tensor composition analysis (TCA) to test age associations. It includes age and sex as group-specific covariates and batch, sequencing depth, and 12 ReFACTor components as shared covariates. It extracts the age joint-test and group-level marginal conditional P values.
- [`TCA_analysis.R`](DataAnalysis/TCA/TCA_analysis.R) applies Benjamini–Hochberg (BH) correction to the age joint-test P values across valid CpGs and selects TCA-aCpGs at FDR < 0.05. It assigns selected CpGs to the group with the smallest raw marginal conditional P value, retaining exact ties. It calculates the overlap between joint-test TCA-aCpGs and significant EWAS CpGs and performs group-level GO/KEGG enrichment using the background of tested TCA CpGs and CpG-count weighting.

## Authors

- ymli12@suda.edu.cn
- syang2003@stu.suda.edu.cn

## License

These scripts are provided for academic research purposes only. Commercial use is not permitted without prior permission from the authors.
