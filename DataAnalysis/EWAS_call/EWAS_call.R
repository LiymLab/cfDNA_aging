## EWAS using limma
library(limma)
library(parallel)
library(dplyr)

# phenotype
pheno <- read.table(
    "/path/phenotype.txt",
    header = TRUE,
    sep = "\t"
)

# methylation matrix
# rows: CpG sites
# columns: samples
methylation_matrix <- read.table(
    "/path/methylation_matrix.txt",
    header = TRUE,
    sep = "\t",
    row.names = 1
)

# phenotype of interest
phenotype <- pheno$age

# covariate
sex <- pheno$sex



############################
## EWAS function
############################

EWAS_limma <- function(i){

    cpg_data <- as.numeric(
        methylation_matrix[i, ]
    )

    keep <- complete.cases(
        cpg_data,
        phenotype,
        sex
    )


    cpg_data_sub <- cpg_data[keep]
    phenotype_sub <- phenotype[keep]
    sex_sub <- sex[keep]


    # design matrix
    design <- model.matrix(
        ~ cpg_data_sub + sex_sub
    )


    # limma model
    fit <- lmFit(
        phenotype_sub,
        design
    )

    fit <- eBayes(fit)


    result <- topTable(
        fit,
        coef = "cpg_data_sub",
        number = 1
    )


    data.frame(
        CpG = rownames(methylation_matrix)[i],
        Estimate = result$logFC,
        P = result$P.Value
    )

}



## Parallel EWAS

results <- mclapply(
    seq_len(nrow(methylation_matrix)),
    EWAS_limma,
    mc.cores = 10
)


EWAS_result <- bind_rows(results)


write.table(
    EWAS_result,
    "EWAS_result.txt",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
