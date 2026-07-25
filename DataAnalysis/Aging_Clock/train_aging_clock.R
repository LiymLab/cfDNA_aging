library(glmnet)
library(limma)
library(caret)
library(Metrics)
library(parallel)  
library(xlsx)
library(dplyr)
library(ggpubr)

# Read phenotype information
pheno<-read.csv("pheno.csv",header=T)

# Remove "-" from sample IDs
pheno$ID <- gsub("-", "", pheno$ID)

# Rename ID column and convert to numeric format
colnames(pheno)[1] <- "IDcase"
pheno$IDcase <- as.numeric(pheno$IDcase)

# Read sample ID mapping information
sample_list <- read.xlsx("sample_to_id.xlsx", 1)
colnames(sample_list) <- c("IDcase", "sampleID", "ID")

# Read current sample list
current_sample <- t(read.table(
  "current_sample.txt",
  sep = "\t",
  header = FALSE
))[,1][2:759]

names(current_sample) <- NULL

# Merge sample information with phenotype data
pheno_df <- data.frame(ID = current_sample)
pheno_df <- left_join(pheno_df, sample_list)
pheno_df <- left_join(pheno_df, pheno)


# Read methylation matrix
# Rows represent CpGs and columns represent samples
methylation_data_all <- read.table(
  "EWAS_sig_matrix.txt",
  sep = "\t",
  header = TRUE
)

# Set CpG IDs as row names
rownames(methylation_data_all) <- methylation_data_all[,1]

# Remove CpG ID column
methylation_data_all <- methylation_data_all[, -1]

# Convert methylation values to numeric format
methylation_data_all[] <- lapply(methylation_data_all, as.numeric)

# Remove rows containing missing values
methylation_data_all <- na.omit(methylation_data_all)


# Extract samples with available age information
age <- pheno_df$age_base
index <- which(!is.na(age))

# Filter age and methylation matrix
age_vec <- age[index]

meth_mat <- methylation_data_all[, index]

# Assign sample names to age vector
names(age_vec) <- colnames(meth_mat)


set.seed(123)

# Convert methylation matrix into machine learning format
# Rows represent samples and columns represent CpGs
X_all <- t(meth_mat)

# Response variable
Y_all <- age_vec

# Number of samples
n_samples <- nrow(X_all)


# Generate 10-fold cross-validation folds
folds <- caret::createFolds(Y_all, k = 10, list = TRUE)

# Initialize performance metrics
mae_list <- numeric(length(folds))
cor_list <- numeric(length(folds))

# Store selected CpGs from each fold
selected_cpgs_list <- list()

# Store prediction results
predict_df <- data.frame()


# Perform 10-fold cross-validation
for (i in seq_along(folds)) {

  test_idx <- folds[[i]]
  train_idx <- setdiff(seq_len(n_samples), test_idx)

  # Split training and testing data
  X_train <- X_all[train_idx, ]
  Y_train <- Y_all[train_idx]

  X_test <- X_all[test_idx, ]
  Y_test <- Y_all[test_idx]


  # Select optimal lambda using cross-validation on training data
  cv_fit <- cv.glmnet(
    X_train,
    Y_train,
    alpha = 1,
    nfolds = 10
  )

  best_lambda <- cv_fit$lambda.min

  # Train final LASSO model using selected lambda
  final_model <- glmnet(
    X_train,
    Y_train,
    alpha = 1,
    lambda = best_lambda
  )


  # Predict age for test samples
  pred <- predict(final_model, newx = X_test)

  predict_df <- rbind(
    predict_df,
    cbind(pred, Y_test)
  )


  # Calculate model performance
  mae_list[i] <- mae(Y_test, pred)
  cor_list[i] <- cor(Y_test, pred)


  # Extract non-zero coefficient CpGs
  coefs <- coef(final_model)

  nonzero_idx <- which(coefs[-1, ] != 0)

  selected_cpgs <- rownames(coefs)[-1][nonzero_idx]

  selected_cpgs_list[[i]] <- selected_cpgs


  cat(sprintf(
    "Fold %d: MAE = %.3f, Pearson r = %.3f, Selected CpGs = %d\n",
    i,
    mae_list[i],
    cor_list[i],
    length(selected_cpgs)
  ))
}


# Summarize 10-fold cross-validation performance
cat("\n=== 10-fold cross-validation results ===\n")

cat(sprintf(
  "Mean MAE = %.3f (SD = %.3f)\n",
  mean(mae_list),
  sd(mae_list)
))

cat(sprintf(
  "Mean Pearson r = %.3f (SD = %.3f)\n",
  mean(cor_list),
  sd(cor_list)
))
