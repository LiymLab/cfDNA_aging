library(TCA)
library(pracma)
library(matrixStats)
library(xlsx)
library(dplyr)
library(stringr)
library(Rmpfr)


## Read phenotype information

# Read phenotype table
pheno <- read.csv(
    "pheno.csv",
    header = TRUE
)

# Remove "-" from sample IDs
pheno$ID <- gsub("-", "", pheno$ID)

# Rename ID column
colnames(pheno)[1] <- "IDcase"

# Convert sample ID to numeric format
pheno$IDcase <- as.numeric(pheno$IDcase)



## Match sample IDs between methylation data and phenotype

# Read sample ID mapping table
sample_list <- read.xlsx(
    "sample_to_id.xlsx",
    1
)

colnames(sample_list) <- c("IDcase", "sampleID", "ID")


# Read current sample list
current_sample <- t(
    read.table(
        "current_sample.txt",
        sep = "\t",
        header = FALSE
    )
)[,1][2:759]


names(current_sample) <- NULL


# Merge sample information
pheno_df <- data.frame(ID = current_sample)

pheno_df <- left_join(
    pheno_df,
    sample_list
)

pheno_df <- left_join(
    pheno_df,
    pheno
)



## Prepare phenotype covariates

# Extract age and sex information
age <- pheno_df$age
sex <- pheno_df$sex


# Keep samples with both age and sex information
index <- intersect(
    which(!is.na(age)),
    which(!is.na(sex))
)


# Age phenotype
pheno <- age[index]


# Sex covariate
cov_phe <- sex[index]




## Read methylation matrix

# Read methylation matrix
# Rows: CpG sites
# Columns: samples

methylation_data_all <- read.table(
    "/path/methylation_matrix.txt",
    sep = "\t",
    header = TRUE,
    nrow = 100
)


# Set CpG IDs as row names
rownames(methylation_data_all) <- methylation_data_all[,1]


# Remove CpG ID column
methylation_data_all <- methylation_data_all[, -1]


# Convert methylation values to numeric format
methylation_data_all[] <- lapply(
    methylation_data_all,
    as.numeric
)


# Assign sample IDs
colnames(methylation_data_all) <- pheno_df$ID


# Select samples used for downstream analysis
methylation_data <- methylation_data_all[, index]



## Read tissue fraction estimation results

# Read estimated tissue/cell type fractions
# Rows: samples
# Columns: tissue/cell types

tissue_fraction <- read.table(
    "1_tissue_proportions.txt",
    sep = "\t",
    header = TRUE,
    row.names = 1
)


# Assign sample IDs
rownames(tissue_fraction) <- read.table(
    "filter_tumor_sample.txt",
    header = FALSE
)[,1]


# Match tissue fractions with methylation samples
t_frac <- tissue_fraction[
    pheno_df$ID,
][index,]



# k represents the number of latent components

refactor.mdl.hannum <- refactor(
    X = methylation_data,
    k = 35
)




## Run TCA model

# Prepare known covariates
# C1 contains measured covariates (age and sex)

c1_df <- data.frame(
    age = pheno,
    sex = cov_phe
)

rownames(c1_df) <- colnames(methylation_data)



# Run tissue-aware cell composition analysis (TCA)
#
# X  : methylation matrix
# W  : estimated tissue/cell type proportions
# C1 : known covariates
# C2 : reference-free latent methylation components

tca.mdl.hannum.2 <- tca(
    X = methylation_data,
    W = t_frac,
    C1 = c1_df,
    C2 = refactor.mdl.hannum$scores
)


## Extract statistical results

# Extract the updated p-values of a joint test
tca.mdl.hannum.2.pvals.joint <- tca.mdl.hannum.2$gammas_hat_pvals.joint[,"age"]
# Extract the updated marginal conditional p-values
tca.mdl.hannum.2.pvals.marg_cond <-
  tca.mdl.hannum.2$gammas_hat_pvals[,paste(colnames(t_frac),".age",sep="")]



## Save TCA results

# Save joint test p-values
write.table(
    tca.mdl.hannum.2.pvals.joint,
    file = "tca_joint.txt",
    sep = "\t",
    col.names = FALSE,
    row.names = TRUE,
    quote = FALSE
)


# Save marginal conditional p-values
write.table(
    tca.mdl.hannum.2.pvals.marg_cond,
    file = "tca_marg_cond.txt",
    sep = "\t",
    col.names = TRUE,
    row.names = TRUE,
    quote = FALSE
)
