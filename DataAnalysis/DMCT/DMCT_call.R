library(TCA)

run_tca_age_cell_groups <- function(methylation, phenotype, tissue_fraction, cell_groups) {

    ## Match sample IDs between methylation, phenotype and tissue fractions

    # methylation: numeric matrix with CpG rows and sample columns.
    # phenotype: sample_id, age, sex, batch_info, and depth columns.
    # tissue_fraction: numeric matrix with sample rows and cell-type columns.
    # cell_groups: cell_type and group columns.
    required <- c("sample_id", "age", "sex", "batch_info", "depth")
    if (!all(required %in% names(phenotype)) ||
        !all(c("cell_type", "group") %in% names(cell_groups))) {
        stop("The phenotype and cell-group tables are missing required columns.")
    }

    sample_ids <- as.character(phenotype$sample_id)
    if (anyNA(sample_ids) || any(!nzchar(sample_ids)) || anyDuplicated(sample_ids) ||
        anyDuplicated(colnames(methylation)) || anyDuplicated(rownames(tissue_fraction)) ||
        !all(sample_ids %in% colnames(methylation)) ||
        !all(sample_ids %in% rownames(tissue_fraction))) {
        stop("Sample IDs must be unique and match across the analysis objects.")
    }


    ## Prepare phenotype covariates

    # Keep samples with complete model covariates.
    if (!is.numeric(phenotype$age) || !is.numeric(phenotype$depth)) {
        stop("Age and sequencing depth must be numeric.")
    }

    keep <- is.finite(phenotype$age) & !is.na(phenotype$sex) &
        !is.na(phenotype$batch_info) & is.finite(phenotype$depth)
    phenotype <- phenotype[keep, , drop = FALSE]
    sample_ids <- sample_ids[keep]
    if (!length(sample_ids)) stop("No samples have complete model covariates.")

    X <- methylation[, sample_ids, drop = FALSE]
    W <- as.matrix(tissue_fraction[sample_ids, , drop = FALSE])
    if (!is.matrix(X) || !is.numeric(X) || is.null(rownames(X)) ||
        anyDuplicated(rownames(X)) || any(!is.finite(X)) ||
        !is.numeric(W) || any(!is.finite(W)) || any(W < 0)) {
        stop("Use complete numeric methylation and tissue fraction matrices.")
    }


    ## Merge cell-type fractions by group

    # Normalize names to match both raw and R-sanitized cell-type labels.
    cell_names <- make.names(as.character(cell_groups$cell_type))
    fraction_names <- make.names(colnames(W))
    group_names <- as.character(cell_groups$group)
    groups <- unique(group_names)

    if (anyNA(cell_groups$cell_type) || anyNA(group_names) ||
        any(!nzchar(group_names)) || anyDuplicated(cell_names) ||
        anyDuplicated(fraction_names) || !setequal(cell_names, fraction_names) ||
        length(groups) != 12L) {
        stop("Each cell type must map to exactly one of the 12 groups.")
    }

    colnames(W) <- fraction_names
    W <- W[, cell_names, drop = FALSE]

    W_group <- matrix(
        NA_real_,
        nrow = nrow(W),
        ncol = length(groups),
        dimnames = list(sample_ids, groups)
    )
    for (group in groups) {
        W_group[, group] <- rowSums(W[, group_names == group, drop = FALSE])
    }
    stopifnot(isTRUE(all.equal(rowSums(W_group), rowSums(W))))


    ## Estimate latent methylation components

    batch_depth <- data.frame(
        batch = factor(phenotype$batch_info),
        depth = phenotype$depth,
        row.names = sample_ids
    )
    batch_depth_design <- model.matrix(
        ~ batch + depth,
        data = batch_depth
    )[, -1L, drop = FALSE]

    latent <- refactor(
        X = X,
        k = 12L,
        C = batch_depth_design
    )


    ## Run the TCA model

    # Retain numeric sex coding; encode a two-level categorical sex as 0/1.
    sex <- phenotype$sex
    if (!is.numeric(sex)) {
        sex <- factor(sex)
        if (nlevels(sex) != 2L) stop("Categorical sex must have two observed levels.")
        sex <- as.integer(sex) - 1L
    }

    # C1 contains group-specific covariates; C2 contains shared covariates.
    C1 <- data.frame(age = phenotype$age, sex = sex, row.names = sample_ids)
    C2 <- cbind(batch_depth_design, latent$scores)
    rownames(C2) <- sample_ids

    model <- tca(
        X = X,
        W = W_group,
        C1 = C1,
        C2 = C2
    )


    ## Extract age-association results

    age_terms <- paste0(colnames(W_group), ".age")
    list(
        joint_p = model$gammas_hat_pvals.joint[, "age"],
        marginal_conditional_p = model$gammas_hat_pvals[, age_terms, drop = FALSE],
        gammas_hat = model$gammas_hat
    )
}
