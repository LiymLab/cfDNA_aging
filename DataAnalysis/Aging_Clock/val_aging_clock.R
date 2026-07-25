library(glmnet)
library(Metrics)

# Read validation phenotype information

validation_pheno <- read.table(
    "validation_pheno.txt",
    header = TRUE,
    sep = "\t"
)

# Required columns:
# sample_name: sample ID
# age: chronological age

validation_age <- validation_pheno[, c("sample_name", "age")]
colnames(validation_age) <- c("sample", "age")



# Read validation methylation matrix
# Rows: CpGs
# Columns: samples

validation_meth_matrix <- read.table(
    "validation_methylation_matrix.txt",
    header = TRUE,
    row.names = 1,
    sep = "\t"
)


# Convert methylation values into numeric matrix
rn <- rownames(validation_meth_matrix)
cn <- colnames(validation_meth_matrix)

validation_meth_matrix <- apply(
    validation_meth_matrix,
    2,
    as.numeric
)

rownames(validation_meth_matrix) <- rn
colnames(validation_meth_matrix) <- cn


# Replace missing methylation values
validation_meth_matrix[is.na(validation_meth_matrix)] <- 0



# Match CpGs between training and validation datasets

# X_all:
# Training methylation matrix
# Samples x CpGs

common_cpgs <- intersect(
    rownames(validation_meth_matrix),
    colnames(X_all)
)


# Extract common CpGs from validation dataset
X_val <- validation_meth_matrix[
    common_cpgs,
    ,
    drop = FALSE
]


# Convert to numeric matrix
X_val <- apply(
    X_val,
    2,
    as.numeric
)

rownames(X_val) <- common_cpgs


# Convert to samples x CpGs format
X_val <- t(X_val)



# Prepare validation age vector

Y_val <- validation_age$age

names(Y_val) <- validation_age$sample



# Train final methylation clock using all training samples

# Select common CpGs in training data
X_train_final <- X_all[, common_cpgs, drop = FALSE]

Y_train_final <- Y_all



# Select optimal lambda
set.seed(123)

cv_fit <- cv.glmnet(
    X_train_final,
    Y_train_final,
    alpha = 1,
    nfolds = 10
)


best_lambda <- cv_fit$lambda.min


# Train final LASSO clock
final_clock <- glmnet(
    X_train_final,
    Y_train_final,
    alpha = 1,
    lambda = best_lambda
)



# Predict methylation age in validation cohort

pred_age <- predict(
    final_clock,
    newx = X_val
)


pred_age <- as.numeric(pred_age)



# Evaluate clock performance

# Match sample order
Y_val_match <- Y_val[rownames(X_val)]


MAE <- mae(
    Y_val_match,
    pred_age
)


Pearson_r <- cor(
    Y_val_match,
    pred_age
)


cat(
    sprintf(
        "Validation MAE = %.3f\n",
        MAE
    )
)

cat(
    sprintf(
        "Validation Pearson correlation = %.3f\n",
        Pearson_r
    )
)
