## Cross-validate the methylation age clock
library(caret)
library(glmnet)

############################
## Training-fold EWAS
############################

ewas_p_value <- function(methylation, phenotype) {
    keep <- is.finite(methylation) & complete.cases(phenotype)
    cpg <- methylation[keep]
    if (length(cpg) < 100L || length(unique(cpg)) < 2L) {
        return(NA_real_)
    }

    model_data <- droplevels(phenotype[keep, , drop = FALSE])
    model_data$methylation <- cpg
    covariates <- c("sex", "batch", "depth")
    varies <- vapply(model_data[covariates], function(x) {
        length(unique(x)) > 1L
    }, logical(1))
    # Fit age ~ methylation + sex + batch + depth, omitting constant covariates.
    formula <- reformulate(c("methylation", covariates[varies]), response = "age")
    fit <- lm(formula, data = model_data)
    if (df.residual(fit) <= 0L || anyNA(coef(fit))) {
        return(NA_real_)
    }

    coef(summary(fit))["methylation", "Pr(>|t|)"]
}


############################
## Prediction metrics
############################

prediction_metrics <- function(actual, predicted) {
    keep <- is.finite(predicted)
    actual <- actual[keep]
    predicted <- predicted[keep]
    if (length(actual) < 2L) {
        return(c(MAE = NA_real_, Pearson_r = NA_real_, R2 = NA_real_))
    }

    error <- actual - predicted
    total_ss <- sum((actual - mean(actual))^2)
    pearson_r <- if (total_ss > 0 && length(unique(predicted)) > 1L) {
        cor(actual, predicted)
    } else {
        NA_real_
    }
    c(
        MAE = mean(abs(error)),
        Pearson_r = pearson_r,
        R2 = if (total_ss > 0) 1 - sum(error^2) / total_ss else NA_real_
    )
}


############################
## Outer 10-fold CV and inner LASSO tuning
############################

cross_validate_age_clock <- function(methylation, phenotype) {
    # methylation: numeric CpG-by-sample matrix before EWAS feature selection.
    # phenotype: sample_id, age, sex, batch, and depth columns.
    required <- c("sample_id", "age", "sex", "batch", "depth")
    if (!all(required %in% names(phenotype)) ||
        !is.numeric(phenotype$age) || !is.numeric(phenotype$depth)) {
        stop("Expected sample_id, numeric age, sex, batch, and numeric depth.")
    }
    if (!is.matrix(methylation) || !is.numeric(methylation) ||
        is.null(rownames(methylation)) || is.null(colnames(methylation)) ||
        anyDuplicated(rownames(methylation)) || anyDuplicated(colnames(methylation)) ||
        anyNA(phenotype$sample_id) || anyDuplicated(phenotype$sample_id) ||
        !all(phenotype$sample_id %in% colnames(methylation))) {
        stop("Use a numeric matrix with unique CpG IDs and matching sample IDs.")
    }

    # Preserve the phenotype sample order for fold assignment.
    keep <- is.finite(phenotype$age) & !is.na(phenotype$sex)
    phenotype <- phenotype[keep, required, drop = FALSE]
    phenotype$sex <- factor(phenotype$sex)
    phenotype$batch <- factor(phenotype$batch)
    phenotype$depth[!is.finite(phenotype$depth)] <- NA_real_
    X <- t(methylation[, as.character(phenotype$sample_id), drop = FALSE])
    X[!is.finite(X)] <- NA_real_
    age <- phenotype$age

    set.seed(2026)
    folds <- createFolds(age, k = 10L)
    predictions <- data.frame(
        Sample_ID = phenotype$sample_id,
        Fold = NA_integer_,
        Actual_age = age,
        Predicted_age = NA_real_
    )
    fold_metrics <- vector("list", length(folds))
    selected_cpgs <- vector("list", length(folds))

    for (i in seq_along(folds)) {
        test <- folds[[i]]
        train <- setdiff(seq_along(age), test)
        predictions$Fold[test] <- i

        # Filter CpGs using the outer training samples only.
        complete_cpgs <- colSums(is.na(X[train, , drop = FALSE])) == 0L
        X_train <- X[train, complete_cpgs, drop = FALSE]

        # Screen on the full outer training fold. Inner CV tunes lambda.
        p <- vapply(seq_len(ncol(X_train)), function(j) {
            ewas_p_value(X_train[, j], phenotype[train, , drop = FALSE])
        }, numeric(1))
        tested <- which(is.finite(p))
        tested <- tested[order(p[tested])]
        significant <- tested[p.adjust(p[tested], method = "bonferroni") < 0.05]
        candidates <- colnames(X_train)[significant]

        lambda <- NA_real_
        selected_cpgs[[i]] <- character(0)
        status <- "Fewer than two significant CpGs"
        if (length(candidates) >= 2L) {
            X_lasso <- X_train[, candidates, drop = FALSE]
            X_test <- X[test, candidates, drop = FALSE]
            X_test[is.na(X_test)] <- 0

            set.seed(2026 + i)
            inner_fold <- createFolds(age[train], k = 10L, list = FALSE)
            cv_fit <- tryCatch(
                cv.glmnet(X_lasso, age[train], alpha = 1,
                          foldid = inner_fold, nfolds = 10L),
                error = function(e) e
            )

            if (inherits(cv_fit, "error")) {
                status <- paste("LASSO tuning failed:", conditionMessage(cv_fit))
            } else {
                lambda <- cv_fit$lambda.min
                model <- glmnet(X_lasso, age[train], alpha = 1, lambda = lambda)

                predictions$Predicted_age[test] <- as.numeric(
                    predict(model, newx = X_test, s = lambda)
                )
                coefficients <- as.matrix(coef(model))
                selected_cpgs[[i]] <- candidates[coefficients[-1L, 1L] != 0]
                status <- "Success"
            }
        }

        fold_metrics[[i]] <- data.frame(
            Fold = i, N_train = length(train), N_test = length(test),
            N_EWAS = length(tested), N_Bonferroni = length(candidates),
            N_LASSO = length(selected_cpgs[[i]]), Lambda = lambda,
            as.list(prediction_metrics(age[test], predictions$Predicted_age[test])),
            Status = status
        )
    }

    ############################
    ## Pooled out-of-fold metrics and CpG selection frequency
    ############################

    n_predicted <- sum(is.finite(predictions$Predicted_age))
    overall_metrics <- data.frame(
        N_total = nrow(predictions), N_predicted = n_predicted,
        N_failed = nrow(predictions) - n_predicted,
        as.list(prediction_metrics(age, predictions$Predicted_age))
    )
    frequency <- sort(table(unlist(selected_cpgs, use.names = FALSE)), decreasing = TRUE)

    list(
        predictions = predictions,
        fold_metrics = do.call(rbind, fold_metrics),
        overall_metrics = overall_metrics,
        selected_cpgs = selected_cpgs,
        cpg_frequency = data.frame(
            CpG = as.character(names(frequency)), Selected_Frequency = as.integer(frequency)
        )
    )
}
