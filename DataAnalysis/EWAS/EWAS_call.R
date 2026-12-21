## EWAS using linear regression
library(parallel)

############################
## Paths and settings
############################

phenotype_file <- "/path/phenotype.txt"
methylation_file <- "/path/methylation_matrix.txt"
output_file <- "EWAS_result.txt"
num_cores <- if (.Platform$OS.type == "windows") 1L else 10L


############################
## Read input data
############################

# Phenotype columns: sample_id, age, sex, batch_info, depth.
pheno <- read.delim(
    phenotype_file,
    colClasses = c(sample_id = "character"),
    check.names = FALSE
)

# Methylation matrix: CpG IDs in the first column, sample IDs in the header.
methylation_matrix <- as.matrix(read.delim(
    methylation_file,
    row.names = 1L,
    check.names = FALSE,
    colClasses = c("character", "numeric"),
    na.strings = c("NA", "")
))

required_columns <- c("sample_id", "age", "sex", "batch_info", "depth")
if (!all(required_columns %in% names(pheno))) {
    stop("The phenotype table must contain sample_id, age, sex, batch_info, and depth.")
}
if (!is.numeric(pheno$age) || !is.numeric(pheno$depth)) {
    stop("age and depth must be numeric.")
}
if (!nrow(methylation_matrix) || !ncol(methylation_matrix)) {
    stop("The methylation matrix must contain CpGs and samples.")
}

sample_ids <- colnames(methylation_matrix)
if (anyNA(pheno$sample_id) || any(!nzchar(pheno$sample_id)) ||
    anyDuplicated(pheno$sample_id) ||
    anyNA(sample_ids) || any(!nzchar(sample_ids)) ||
    anyDuplicated(sample_ids)) {
    stop("Sample IDs must be present and unique in both inputs.")
}

# Align phenotype rows to methylation columns by sample ID.
sample_index <- match(sample_ids, pheno$sample_id)
if (anyNA(sample_index)) {
    stop("Some methylation samples are missing from the phenotype table.")
}

pheno <- pheno[sample_index, , drop = FALSE]


############################
## Phenotype and covariates
############################

phenotype <- pheno$age
sex <- factor(pheno$sex)
batch <- factor(pheno$batch_info)
depth <- pheno$depth

sample_complete <- is.finite(phenotype) & is.finite(depth) &
    !is.na(sex) & !is.na(batch)


############################
## Fit one model per CpG
############################

EWAS_lm <- function(i) {
    cpg_data <- methylation_matrix[i, ]
    keep <- sample_complete & is.finite(cpg_data)

    result <- data.frame(
        CpG = rownames(methylation_matrix)[i],
        Estimate = NA_real_,
        P = NA_real_
    )

    if (sum(keep) < 3L || length(unique(cpg_data[keep])) < 2L) {
        return(result)
    }

    model_data <- data.frame(
        age = phenotype[keep],
        methylation = cpg_data[keep],
        sex = droplevels(sex[keep]),
        batch = droplevels(batch[keep]),
        depth = depth[keep]
    )

    # Omit covariates that are constant among samples retained for this CpG.
    covariates <- c("sex", "batch", "depth")
    varies <- vapply(model_data[covariates], function(x) {
        length(unique(x)) > 1L
    }, logical(1))

    model_formula <- reformulate(
        c("methylation", covariates[varies]),
        response = "age"
    )

    fit <- lm(model_formula, data = model_data)

    # Keep NA for rank-deficient fits or fits without residual degrees of freedom.
    if (df.residual(fit) <= 0L || anyNA(coef(fit))) {
        return(result)
    }

    methylation_coef <- coef(summary(fit))["methylation", ]
    result$Estimate <- methylation_coef[["Estimate"]]
    result$P <- methylation_coef[["Pr(>|t|)"]]
    result
}


############################
## Run EWAS and save results
############################

results <- mclapply(
    seq_len(nrow(methylation_matrix)),
    EWAS_lm,
    mc.cores = num_cores
)

if (any(vapply(results, inherits, logical(1), what = "try-error")) ||
    any(vapply(results, is.null, logical(1)))) {
    stop("At least one EWAS worker failed. Check the preceding warnings.")
}

EWAS_result <- do.call(rbind, results)

write.table(
    EWAS_result,
    output_file,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
