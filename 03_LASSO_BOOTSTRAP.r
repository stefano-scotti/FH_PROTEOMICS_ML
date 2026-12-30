# ==============================================================================
# LASSO_BOOTSTRAP_STABILITY_AND_REFITTING.R
# Bootstrap-stabilized LASSO feature selection, unpenalized GLM refitting,
# and model evaluation
# ==============================================================================

library(glmnet)
library(pROC)
library(caret)
library(dplyr)
library(readr)
library(tibble)
library(ggplot2)
library(readxl)
library(patchwork)

# ------------------------------------------------------------------------------
# Configuration
# ------------------------------------------------------------------------------
train_file      <- file.path("results", "splits", "Training_Set_FINAL.csv")
test_file       <- file.path("results", "splits", "Test_Set_FINAL.csv")
sig_prot_file   <- file.path("results", "limma",  "significant_proteins_list.csv")
russian_file    <- file.path("data", "External_Validation_Russian_Cohort.xlsx")
model_dir       <- file.path("results", "model")
fig_dir         <- file.path("results", "figures")
csv_delim       <- ","   # Set to ";" if using semicolon-delimited input

n_boot          <- 1000L
stability_thr   <- 80    # Percentage threshold for bootstrap stability selection
lambda_grid_vec <- 10^seq(2, -7, length.out = 2000)

dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir,   recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------
clean_protein_name <- function(name) {
  name <- gsub("\\.v1$", "", name)
  name <- gsub("\\.", "", name)
  name <- gsub("_", "", name)
  if (grepl("^x", name) && nchar(name) > 1) {
    name <- sub("^x", "", name)
  }
  name
}

evaluate_performance <- function(true_labels, probabilities, model_name, threshold = NULL) {
  y_num   <- as.numeric(as.character(true_labels))
  roc_obj <- roc(response = y_num, predictor = probabilities, levels = c(0, 1), quiet = TRUE)
  auc_val <- as.numeric(auc(roc_obj))
  
  if (is.null(threshold)) {
    threshold <- as.numeric(
      coords(roc_obj, "best", ret = "threshold", best.method = "youden")$threshold[1]
    )
  }
  
  pred_cls <- ifelse(probabilities >= threshold, 1, 0)
  cm       <- table(Predicted = factor(pred_cls, levels = c(0, 1)),
                    Actual    = factor(y_num,    levels = c(0, 1)))
  
  TP <- cm["1", "1"]; TN <- cm["0", "0"]
  FP <- cm["1", "0"]; FN <- cm["0", "1"]
  
  accuracy    <- (TP + TN) / sum(cm)
  sensitivity <- ifelse((TP + FN) == 0, 0, TP / (TP + FN))
  specificity <- ifelse((TN + FP) == 0, 0, TN / (TN + FP))
  precision   <- ifelse((TP + FP) == 0, 0, TP / (TP + FP))
  f1_score    <- ifelse((precision + sensitivity) == 0, 0,
                        2 * precision * sensitivity / (precision + sensitivity))
  denom       <- sqrt(as.numeric(TP + FP) * as.numeric(TP + FN) *
                        as.numeric(TN + FP) * as.numeric(TN + FN))
  mcc_val     <- ifelse(denom == 0, 0, (TP * TN - FP * FN) / denom)
  
  cat(sprintf(
    "\n[%s] Thr=%.4f | AUROC=%.4f | Acc=%.4f | Sens=%.4f | Spec=%.4f | Prec=%.4f | F1=%.4f | MCC=%.4f\n",
    model_name, threshold, auc_val, accuracy, sensitivity, specificity, precision, f1_score, mcc_val
  ))
  
  list(
    auc = auc_val, accuracy = accuracy, sensitivity = sensitivity,
    specificity = specificity, precision = precision, f1_score = f1_score,
    mcc = mcc_val, threshold = threshold
  )
}

# ------------------------------------------------------------------------------
# 1. Load training data and filter to limma-significant proteins
# ------------------------------------------------------------------------------
training_set <- read.csv(train_file, sep = csv_delim, stringsAsFactors = FALSE)
sig_proteins <- read_csv(sig_prot_file, show_col_types = FALSE)

non_protein_cols <- c("SampleID", "Diagnosis", "Diagnosis_Binary",
                      "Age", "Sex", "LDL_C", "LLT", "DLCN")

train_prot_orig <- setdiff(names(training_set), non_protein_cols)
prot_map_train  <- data.frame(
  cleaned  = sapply(train_prot_orig, clean_protein_name),
  original = train_prot_orig,
  stringsAsFactors = FALSE
)

sig_cleaned     <- sapply(unique(sig_proteins[[1]]), clean_protein_name)
matched_cleaned <- intersect(sig_cleaned, prot_map_train$cleaned)
selected_input_proteins <- unique(
  prot_map_train$original[match(matched_cleaned, prot_map_train$cleaned)]
)

training_set_filtered <- training_set[, c(non_protein_cols, selected_input_proteins)]
training_model_df     <- training_set_filtered[
  !is.na(training_set_filtered$Diagnosis_Binary),
  c("Diagnosis_Binary", selected_input_proteins),
  drop = FALSE
]

cat(sprintf("Training matrix ready: N = %d samples, %d candidate proteins\n",
            nrow(training_model_df), length(selected_input_proteins)))

# ------------------------------------------------------------------------------
# 2. 10-fold CV weighted LASSO (caret) and training pre-processing parameters
# ------------------------------------------------------------------------------
y_var  <- as.factor(make.names(training_model_df$Diagnosis_Binary))
x_vars <- training_model_df[, selected_input_proteins, drop = FALSE]

weight_minority <- sum(y_var == "X0") / sum(y_var == "X1")
sample_weights  <- ifelse(y_var == "X1", weight_minority, 1)

set.seed(123)
cv_ctrl <- trainControl(
  method          = "cv",
  number          = 10,
  classProbs      = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final",
  returnResamp    = "all"
)

cv_lasso_model <- train(
  x          = x_vars,
  y          = y_var,
  method     = "glmnet",
  metric     = "ROC",
  preProcess = c("medianImpute", "center", "scale"),
  trControl  = cv_ctrl,
  tuneGrid   = expand.grid(alpha = 1, lambda = lambda_grid_vec),
  weights    = sample_weights
)

# Extract and lock training-set pre-processing statistics for out-of-sample use
imputation_medians  <- cv_lasso_model$preProcess$median
mean_train_proteins <- cv_lasso_model$preProcess$mean
sd_train_proteins   <- cv_lasso_model$preProcess$std

saveRDS(imputation_medians,  file.path(model_dir, "imputation_medians.rds"))
saveRDS(mean_train_proteins, file.path(model_dir, "mean_train_proteins.rds"))
saveRDS(sd_train_proteins,   file.path(model_dir, "sd_train_proteins.rds"))

# ------------------------------------------------------------------------------
# 3. Bootstrap stability selection (1,000 resamples, L1 penalty, lambda.1se)
# ------------------------------------------------------------------------------
X      <- as.matrix(x_vars)
y_char <- as.character(training_model_df$Diagnosis_Binary)

selection_frequency <- setNames(rep(0L, ncol(X)), colnames(X))
boot_lambda_1se     <- rep(NA_real_, n_boot)
boot_lambda_min     <- rep(NA_real_, n_boot)

set.seed(456)
for (i in seq_len(n_boot)) {
  boot_idx <- sample(seq_len(nrow(X)), size = nrow(X), replace = TRUE)
  X_boot   <- X[boot_idx, , drop = FALSE]
  y_boot   <- y_char[boot_idx]
  
  if (length(unique(y_boot)) < 2) next
  
  # Inverse-class weights recomputed per bootstrap resample
  prop_boot    <- prop.table(table(y_boot))
  weights_boot <- (max(prop_boot) / prop_boot)[y_boot]
  
  # Median imputation within bootstrap resample (scaling handled by glmnet)
  med_boot <- apply(X_boot, 2, median, na.rm = TRUE)
  for (col_nm in names(med_boot)) {
    na_idx <- is.na(X_boot[, col_nm])
    if (any(na_idx)) X_boot[na_idx, col_nm] <- med_boot[col_nm]
  }
  
  cv_boot <- cv.glmnet(
    x            = X_boot,
    y            = y_boot,
    family       = "binomial",
    alpha        = 1,
    type.measure = "auc",
    weights      = weights_boot,
    standardize  = TRUE,
    lambda       = lambda_grid_vec
  )
  
  boot_lambda_1se[i] <- cv_boot$lambda.1se
  boot_lambda_min[i] <- cv_boot$lambda.min
  
  boot_coefs <- as.matrix(coef(cv_boot, s = "lambda.1se"))[-1, , drop = FALSE]
  sel_prots  <- rownames(boot_coefs)[boot_coefs[, 1] != 0]
  
  if (length(sel_prots) > 0) {
    selection_frequency[sel_prots] <- selection_frequency[sel_prots] + 1L
  }
}

selection_pct <- sort((selection_frequency / n_boot) * 100, decreasing = TRUE)
robust_proteins <- names(selection_pct)[selection_pct >= stability_thr]

cat(sprintf(
  "\nBootstrap lambda.1se: median = %.4f (IQR: %.4f–%.4f)\n",
  median(boot_lambda_1se, na.rm = TRUE),
  quantile(boot_lambda_1se, 0.25, na.rm = TRUE),
  quantile(boot_lambda_1se, 0.75, na.rm = TRUE)
))
cat(sprintf("Stable signature (>= %d%% bootstrap, n = %d): %s\n",
            stability_thr, length(robust_proteins), paste(robust_proteins, collapse = ", ")))

write_csv(
  tibble(Protein = names(selection_pct), Selection_Pct = round(as.numeric(selection_pct), 2)),
  file.path(model_dir, "bootstrap_selection_frequency.csv")
)
saveRDS(list(lambda_1se = boot_lambda_1se, lambda_min = boot_lambda_min),
        file.path(model_dir, "bootstrap_lambdas.rds"))

# ------------------------------------------------------------------------------
# 4. Unpenalized multivariable GLM refitting on stable proteins (training set)
# ------------------------------------------------------------------------------
train_refit_imp <- training_model_df[, robust_proteins, drop = FALSE]
for (col_nm in robust_proteins) {
  na_idx <- is.na(train_refit_imp[[col_nm]])
  if (any(na_idx)) train_refit_imp[[col_nm]][na_idx] <- imputation_medians[col_nm]
}

train_data_robust <- as.data.frame(scale(
  train_refit_imp,
  center = mean_train_proteins[robust_proteins],
  scale  = sd_train_proteins[robust_proteins]
))
train_data_robust$Diagnosis_Binary <- factor(training_model_df$Diagnosis_Binary, levels = c("0", "1"))

prop_glm    <- prop.table(table(train_data_robust$Diagnosis_Binary))
weights_glm <- as.numeric((max(prop_glm) / prop_glm)[as.character(train_data_robust$Diagnosis_Binary)])

formula_refit      <- as.formula(paste("Diagnosis_Binary ~", paste(robust_proteins, collapse = " + ")))
glm_refitted_model <- glm(formula_refit, data = train_data_robust, family = binomial(), weights = weights_glm)

prob_train       <- as.numeric(predict(glm_refitted_model, newdata = train_data_robust, type = "response"))
metrics_training <- evaluate_performance(train_data_robust$Diagnosis_Binary, prob_train, "GLM Refitted (Training)")
roc_train        <- roc(response = as.numeric(as.character(train_data_robust$Diagnosis_Binary)),
                        predictor = prob_train, levels = c(0, 1), quiet = TRUE)

saveRDS(glm_refitted_model, file.path(model_dir, "model_refitted.rds"))
saveRDS(metrics_training,   file.path(model_dir, "metrics_training.rds"))
saveRDS(roc_train,          file.path(model_dir, "roc_training_performance.rds"))
# ------------------------------------------------------------------------------
# 5. Independent test-set preprocessing, validation, and bootstrap AUROC 95% CIs
# ------------------------------------------------------------------------------
test_set_raw <- read.csv(
  test_file,
  header           = TRUE,
  sep              = csv_delim,
  stringsAsFactors = FALSE,
  na.strings       = c("", "NA", "N/A", "NULL", "Missing", "-")
)

outcome_col <- "Diagnosis_Binary"
if (!(outcome_col %in% names(test_set_raw))) {
  stop("Outcome column 'Diagnosis_Binary' not found in test set.")
}
test_set_outcome <- factor(test_set_raw[[outcome_col]], levels = c("0", "1"))

# Align test-set protein columns to the locked signature proteins via cleaned names
test_prot_raw   <- test_set_raw[, setdiff(names(test_set_raw), outcome_col), drop = FALSE]
test_orig_names <- names(test_prot_raw)
test_cln_names  <- sapply(test_orig_names, clean_protein_name)

test_aligned <- as.data.frame(
  matrix(NA_real_, nrow = nrow(test_prot_raw), ncol = length(robust_proteins))
)
names(test_aligned) <- robust_proteins

for (prot in robust_proteins) {
  m_idx <- match(clean_protein_name(prot), test_cln_names)
  if (!is.na(m_idx)) {
    test_aligned[[prot]] <- as.numeric(test_prot_raw[[test_orig_names[m_idx]]])
  }
}

# Impute and Z-score standardize using locked training-set statistics
test_imp <- test_aligned
for (prot in robust_proteins) {
  na_idx <- is.na(test_imp[[prot]])
  if (any(na_idx)) test_imp[[prot]][na_idx] <- imputation_medians[prot]
}

test_set_zscored <- as.data.frame(scale(
  test_imp,
  center = mean_train_proteins[robust_proteins],
  scale  = sd_train_proteins[robust_proteins]
))
test_set_zscored[is.na(test_set_zscored)] <- 0

# Predict probabilities and evaluate at the training-derived Youden threshold
prob_test <- as.numeric(predict(glm_refitted_model, newdata = test_set_zscored, type = "response"))
saveRDS(prob_test, file.path(model_dir, "prob_test_glm.rds"))

youden_thr   <- metrics_training$threshold
metrics_test <- evaluate_performance(
  test_set_outcome, prob_test, "GLM Refitted (Independent Test)", threshold = youden_thr
)

roc_test <- roc(
  response  = as.numeric(as.character(test_set_outcome)),
  predictor = prob_test,
  levels    = c(0, 1),
  quiet     = TRUE
)

set.seed(123)
ci_auc_train <- as.numeric(ci.auc(roc_train, method = "bootstrap", boot.n = 2000))
ci_auc_test  <- as.numeric(ci.auc(roc_test,  method = "bootstrap", boot.n = 2000))

cat(sprintf("Training AUROC: %.4f (95%% CI: %.4f–%.4f)\n", auc(roc_train), ci_auc_train[1], ci_auc_train[3]))
cat(sprintf("Test AUROC:     %.4f (95%% CI: %.4f–%.4f)\n", auc(roc_test),  ci_auc_test[1],  ci_auc_test[3]))

# Export Training vs. Test performance summary table
metrics_table <- tibble(
  Metric       = c("AUROC", "Accuracy", "Sensitivity", "Specificity",
                   "Precision", "F1_Score", "MCC", "Threshold"),
  Training_Set = round(as.numeric(unlist(metrics_training)), 4),
  Test_Set     = round(as.numeric(unlist(metrics_test)),     4)
)
write_csv(metrics_table, file.path(model_dir, "performance_metrics_train_test.csv"))

# ------------------------------------------------------------------------------
# 6. Extract GLM coefficients, Odds Ratios (per 1-SD), and 95% Wald CIs
# ------------------------------------------------------------------------------
coef_df <- as.data.frame(summary(glm_refitted_model)$coefficients) %>%
  rename(
    Coefficient = Estimate,
    Std_Error   = `Std. Error`,
    Z_Statistic = `z value`,
    P_Value     = `Pr(>|z|)`
  ) %>%
  rownames_to_column("Variable")

ci_df <- as.data.frame(confint.default(glm_refitted_model)) %>%
  rename(CI_Lower_Beta = `2.5 %`, CI_Upper_Beta = `97.5 %`) %>%
  rownames_to_column("Variable")

order_vars <- c("(Intercept)", robust_proteins)

or_summary <- coef_df %>%
  left_join(ci_df, by = "Variable") %>%
  mutate(
    OR          = exp(Coefficient),
    OR_CI_Lower = exp(CI_Lower_Beta),
    OR_CI_Upper = exp(CI_Upper_Beta),
    Variable    = factor(Variable, levels = order_vars)
  ) %>%
  filter(!is.na(Variable)) %>%
  arrange(Variable) %>%
  select(Variable, Coefficient, Std_Error, Z_Statistic, P_Value, OR, OR_CI_Lower, OR_CI_Upper) %>%
  mutate(across(where(is.numeric), ~ round(., 4)))

write_csv(or_summary, file.path(model_dir, "glm_odds_ratios_summary.csv"))

# Save locked intercept and ordered beta coefficients for external validation
all_coefs <- coef(glm_refitted_model)
saveRDS(all_coefs["(Intercept)"],      file.path(model_dir, "model_intercept.rds"))
saveRDS(all_coefs[robust_proteins],    file.path(model_dir, "model_protein_coefficients.rds"))

# ------------------------------------------------------------------------------
# 7. Figure 3A: Forest plot of standardized Odds Ratios (95% CI)
# ------------------------------------------------------------------------------
forest_df <- or_summary %>%
  filter(Variable != "(Intercept)") %>%
  mutate(
    Variable  = as.character(Variable),
    Direction = ifelse(OR > 1, "Increased odds of FH", "Decreased odds of FH"),
    label_or  = sprintf("%.2f (%.2f–%.2f)", OR, OR_CI_Lower, OR_CI_Upper)
  ) %>%
  arrange(OR) %>%
  mutate(Variable = factor(Variable, levels = Variable))

cols_forest <- c(
  "Increased odds of FH" = "#D32F2F",
  "Decreased odds of FH" = "#1976D2"
)

p_forest <- ggplot(forest_df, aes(x = OR, y = Variable, color = Direction)) +
  geom_vline(xintercept = 1, linetype = "solid", color = "gray40", linewidth = 0.6) +
  geom_errorbar(aes(xmin = OR_CI_Lower, xmax = OR_CI_Upper),
                width = 0.20, linewidth = 0.7, orientation = "y") +
  geom_point(size = 3.5, shape = 16) +
  geom_text(aes(x = 35, y = Variable, label = label_or),
            hjust = 0, size = 3.8, color = "black", inherit.aes = FALSE) +
  annotate("text", x = 35, y = nrow(forest_df) + 0.75,
           label = "OR (95% CI)", hjust = 0, size = 3.8, fontface = "bold", color = "black") +
  scale_x_log10(
    limits = c(0.10, 110),
    breaks = c(0.125, 0.25, 0.5, 1, 2, 4, 8, 16),
    labels = c("0.12", "0.25", "0.50", "1.00", "2.00", "4.00", "8.00", "16.0"),
    expand = c(0, 0)
  ) +
  scale_color_manual(values = cols_forest, name = NULL) +
  labs(
    title    = "Odds Ratios: FH Proteomic Model",
    subtitle = "Per 1 SD increase in plasma protein level (z-score standardized)",
    x        = "Odds Ratio (log scale)",
    y        = NULL,
    caption  = paste0(
      "OR > 1: higher protein level is associated with increased odds of FH.\n",
      "OR < 1: higher protein level is associated with decreased odds of FH.\n",
      "Multivariate coefficients from logistic regression refitted on LASSO-selected proteins."
    )
  ) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 13) +
  theme(
    plot.title         = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle      = element_text(hjust = 0.5, color = "grey35", size = 10, margin = margin(b = 12)),
    plot.caption       = element_text(color = "grey50", size = 8, hjust = 0, margin = margin(t = 15)),
    axis.line.x        = element_line(color = "black", linewidth = 0.7),
    axis.ticks.x       = element_line(color = "black", linewidth = 0.7),
    axis.text.x        = element_text(color = "black", size = 11),
    axis.title.x       = element_text(face = "bold", size = 12),
    axis.text.y        = element_text(size = 12, color = "black", face = "bold"),
    axis.line.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    panel.grid.major.x = element_line(color = "grey92", linewidth = 0.4),
    panel.grid.major.y = element_blank(),
    legend.position    = "bottom",
    legend.direction   = "horizontal",
    legend.background  = element_rect(fill = "white", color = "black", linewidth = 0.4),
    legend.margin      = margin(3, 8, 3, 8),
    legend.text        = element_text(size = 10),
    legend.key.size    = unit(0.5, "lines"),
    plot.margin        = margin(t = 12, r = 170, b = 10, l = 10)
  )

ggsave(file.path(fig_dir, "Figure3A_Forest_Plot_OR.png"), plot = p_forest, width = 10, height = 7.5, dpi = 600)
ggsave(file.path(fig_dir, "Figure3A_Forest_Plot_OR.pdf"), plot = p_forest, width = 10, height = 7.5)
# ------------------------------------------------------------------------------
# 8. External validation in the independent Russian FH cohort (no retraining)
# ------------------------------------------------------------------------------
if (!file.exists(russian_file)) {
  stop("External validation file not found: ", russian_file)
}
russian_raw <- read_excel(russian_file)

missing_sig <- setdiff(robust_proteins, names(russian_raw))
if (length(missing_sig) > 0) {
  stop("Missing signature proteins in external cohort: ", paste(missing_sig, collapse = ", "))
}

# Impute and Z-score standardize using locked Italian training-set parameters
russian_imp <- as.data.frame(select(russian_raw, all_of(robust_proteins)))
for (prot in robust_proteins) {
  na_idx <- is.na(russian_imp[[prot]])
  if (any(na_idx)) russian_imp[[prot]][na_idx] <- imputation_medians[prot]
}

russian_zscored <- as.data.frame(scale(
  russian_imp,
  center = mean_train_proteins[robust_proteins],
  scale  = sd_train_proteins[robust_proteins]
))
russian_zscored[is.na(russian_zscored)] <- 0

prob_russian <- as.numeric(predict(glm_refitted_model, newdata = russian_zscored, type = "response"))

data_russian <- tibble(
  SampleID   = russian_raw$SampleID,
  Diagnosis  = as.character(russian_raw$Diagnosis),
  Risk_Score = prob_russian * 100
) %>%
  filter(!is.na(Diagnosis), !is.na(Risk_Score))

youden_pct <- metrics_training$threshold * 100

desc_russian <- data_russian %>%
  mutate(Diagnosis = factor(Diagnosis, levels = c("Negative", "Inconclusive", "Positive"))) %>%
  group_by(Diagnosis) %>%
  summarise(
    N            = n(),
    Score_Mean   = round(mean(Risk_Score), 1),
    Score_Median = round(median(Risk_Score), 1),
    Sensitivity  = round(mean(Risk_Score >= youden_pct) * 100, 1),
    .groups      = "drop"
  )

cat("\nExternal validation summary (Russian FH cohort):\n")
print(as.data.frame(desc_russian))
write_csv(desc_russian, file.path(model_dir, "external_validation_russian_summary.csv"))

# ------------------------------------------------------------------------------
# 9. Figure 4A & 4B: Proteomic FH risk score distribution across cohorts
# ------------------------------------------------------------------------------
ldl_threshold <- 190
group_order_5 <- c("Healthy", "Hypercholesterolemic non-FH", "Negative", "Inconclusive", "Positive")
group_order_3 <- c("Negative", "Inconclusive", "Positive")

global_palette <- c(
  "Healthy"                     = "#1f78b4",
  "Hypercholesterolemic non-FH" = "#6a3d9a",
  "Negative"                    = "#ffc900",
  "Inconclusive"                = "#ff7f00",
  "Positive"                    = "#e31a1c"
)

assign_risk_groups <- function(df, probs, set_label) {
  df %>%
    mutate(Risk_Score = as.numeric(probs) * 100) %>%
    filter(!is.na(Diagnosis)) %>%
    mutate(
      Set   = set_label,
      Group = case_when(
        Diagnosis %in% c("Positive", "Negative", "Inconclusive") ~ as.character(Diagnosis),
        Diagnosis == "Healthy" & LDL_C >= ldl_threshold          ~ "Hypercholesterolemic non-FH",
        Diagnosis == "Healthy" & LDL_C <  ldl_threshold          ~ "Healthy",
        TRUE                                                     ~ NA_character_
      )
    ) %>%
    filter(!is.na(Group)) %>%
    mutate(Group = factor(Group, levels = group_order_5)) %>%
    select(SampleID, Group, Risk_Score, Set)
}

data_train_risk <- assign_risk_groups(training_set_filtered, prob_train, "Training Set")
data_test_risk  <- assign_risk_groups(test_set_raw,          prob_test,  "Test Set")

data_ext_risk <- data_russian %>%
  filter(Diagnosis %in% group_order_3) %>%
  transmute(
    SampleID,
    Group = factor(Diagnosis, levels = group_order_3),
    Risk_Score,
    Set = "External Validation"
  )

base_risk_theme <- theme_bw(base_size = 14) +
  theme(
    legend.position    = "none",
    axis.text.y        = element_text(size = 11, color = "black", face = "bold"),
    axis.text.x        = element_text(size = 12, color = "black"),
    axis.title.x       = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(t = 12)),
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.5),
    strip.text         = element_text(color = "white", face = "bold", size = 11),
    plot.margin        = margin(t = 2, r = 5, b = 2, l = 5)
  )

make_risk_panel <- function(df, strip_fill, title_txt = NULL, show_x = TRUE) {
  p <- ggplot(df, aes(x = Risk_Score, y = Group, fill = Group)) +
    annotate("rect", xmin = -Inf, xmax = youden_pct, ymin = -Inf, ymax = Inf,
             fill = "gray93", alpha = 0.6) +
    geom_vline(xintercept = youden_pct, linetype = "dashed", color = "gray40", linewidth = 0.8) +
    geom_violin(alpha = 0.5, scale = "width", width = 0.7, trim = TRUE, color = NA) +
    geom_jitter(shape = 21, color = "white", stroke = 0.3,
                height = 0.2, width = 0.4, alpha = 0.65, size = 1.4) +
    scale_fill_manual(values = global_palette) +
    scale_x_continuous(limits = c(-5, 105), breaks = seq(0, 100, 25), expand = c(0, 0)) +
    facet_grid(Set ~ .) +
    labs(title = title_txt, x = if (show_x) "FH Risk Score (%)" else NULL, y = NULL) +
    base_risk_theme +
    theme(strip.background = element_rect(fill = strip_fill, color = "black"))
  
  if (!show_x) {
    p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  }
  p
}

# Figure 4A: Internal cohorts (Training + Independent Test)
set.seed(123)
p_train       <- make_risk_panel(data_train_risk, "#2c2d69", "FH Proteomic Risk Score Distribution", show_x = FALSE)
p_test        <- make_risk_panel(data_test_risk,  "#1b5e20", NULL, show_x = TRUE)
plot_internal <- (p_train / p_test) + plot_layout(heights = c(5, 5))

ggsave(file.path(fig_dir, "Figure4A_Risk_Score_Internal.png"), plot = plot_internal, width = 10, height = 8, dpi = 600)
ggsave(file.path(fig_dir, "Figure4A_Risk_Score_Internal.pdf"), plot = plot_internal, width = 10, height = 8)

# Figure 4B: External validation cohort (Russian FH)
p_ext <- make_risk_panel(data_ext_risk, "#b71c1c", "External Validation (Russian Cohort)", show_x = TRUE) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 15, margin = margin(b = 10)))

ggsave(file.path(fig_dir, "Figure4B_Risk_Score_External.png"), plot = p_ext, width = 10, height = 3.0, dpi = 600)
ggsave(file.path(fig_dir, "Figure4B_Risk_Score_External.pdf"), plot = p_ext, width = 10, height = 3.0)

# ------------------------------------------------------------------------------
# 10. Figure 3B & Paired DeLong Benchmark: Proteomic Model vs. DLCNS vs. LDL-C
# ------------------------------------------------------------------------------
comparison_data <- test_set_raw %>%
  select(SampleID, Diagnosis_Binary, LDL_C, DLCN) %>%
  mutate(
    Diagnosis_Binary = factor(Diagnosis_Binary, levels = c("0", "1")),
    Prob_Proteomic   = prob_test
  )

roc_glm  <- roc(comparison_data$Diagnosis_Binary, comparison_data$Prob_Proteomic, levels = c("0", "1"), quiet = TRUE)
roc_dlcn <- roc(comparison_data$Diagnosis_Binary, comparison_data$DLCN,           levels = c("0", "1"), quiet = TRUE)
roc_ldlc <- roc(comparison_data$Diagnosis_Binary, comparison_data$LDL_C,          levels = c("0", "1"), quiet = TRUE)

label_glm  <- sprintf("Proteomic model (AUROC = %.3f)", auc(roc_glm))
label_dlcn <- sprintf("DLCNS (AUROC = %.3f)",           auc(roc_dlcn))
label_ldlc <- sprintf("LDL-C (AUROC = %.3f)",           auc(roc_ldlc))

all_roc_3models <- bind_rows(
  tibble(FPR = 1 - roc_glm$specificities,  TPR = roc_glm$sensitivities,  Model = label_glm)  %>% arrange(FPR, TPR),
  tibble(FPR = 1 - roc_dlcn$specificities, TPR = roc_dlcn$sensitivities, Model = label_dlcn) %>% arrange(FPR, TPR),
  tibble(FPR = 1 - roc_ldlc$specificities, TPR = roc_ldlc$sensitivities, Model = label_ldlc) %>% arrange(FPR, TPR)
) %>%
  mutate(Model = factor(Model, levels = c(label_glm, label_dlcn, label_ldlc)))

color_map_3 <- setNames(c("#4DAF4A", "#0D6EFD", "#DC3545"), c(label_glm, label_dlcn, label_ldlc))

p_roc_3models <- ggplot(all_roc_3models, aes(x = FPR, y = TPR, color = Model)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey60", linewidth = 0.5) +
  geom_line(linewidth = 1.3) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = sprintf("%.2f", seq(0, 1, 0.25)), expand = c(0.005, 0.005)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = sprintf("%.2f", seq(0, 1, 0.25)), expand = c(0.005, 0.005)) +
  scale_color_manual(values = color_map_3) +
  coord_fixed(ratio = 1) +
  labs(
    title = "ROC Curve Comparison on Test Set",
    x     = "False Positive Rate (1 - Specificity)",
    y     = "True Positive Rate (Sensitivity)"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title        = element_text(hjust = 0.5, face = "bold", size = 14, margin = margin(b = 15)),
    axis.line         = element_line(color = "black", linewidth = 0.7),
    axis.ticks        = element_line(color = "black", linewidth = 0.7),
    axis.text         = element_text(color = "black", size = 11),
    axis.title        = element_text(face = "bold", size = 12),
    panel.grid        = element_blank(),
    plot.margin       = margin(t = 12, r = 20, b = 12, l = 12),
    legend.position   = c(0.74, 0.14),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    legend.margin     = margin(6, 10, 6, 10),
    legend.text       = element_text(size = 11.5),
    legend.title      = element_blank(),
    legend.key.size   = unit(0.8, "lines")
  )

ggsave(file.path(fig_dir, "Figure3B_ROC_Comparison_TestSet.png"), plot = p_roc_3models, width = 7, height = 7, dpi = 600)
ggsave(file.path(fig_dir, "Figure3B_ROC_Comparison_TestSet.pdf"), plot = p_roc_3models, width = 7, height = 7)

# Paired DeLong tests on complete-case test subset (N = 172)
data_paired <- comparison_data %>%
  filter(!is.na(Prob_Proteomic), !is.na(DLCN), !is.na(LDL_C), !is.na(Diagnosis_Binary))

roc_glm_p  <- roc(data_paired$Diagnosis_Binary, data_paired$Prob_Proteomic, levels = c("0", "1"), quiet = TRUE)
roc_dlcn_p <- roc(data_paired$Diagnosis_Binary, data_paired$DLCN,           levels = c("0", "1"), quiet = TRUE)
roc_ldlc_p <- roc(data_paired$Diagnosis_Binary, data_paired$LDL_C,          levels = c("0", "1"), quiet = TRUE)

delong_glm_dlcn  <- roc.test(roc_glm_p,  roc_dlcn_p, method = "delong")
delong_glm_ldlc  <- roc.test(roc_glm_p,  roc_ldlc_p, method = "delong")
delong_dlcn_ldlc <- roc.test(roc_dlcn_p, roc_ldlc_p, method = "delong")

benchmark_summary <- tibble(
  Predictor   = c("Proteomic model", "DLCNS", "LDL-C"),
  N           = nrow(data_paired),
  AUROC       = c(as.numeric(auc(roc_glm_p)), as.numeric(auc(roc_dlcn_p)), as.numeric(auc(roc_ldlc_p))),
  CI_Lower    = c(ci(roc_glm_p)[1], ci(roc_dlcn_p)[1], ci(roc_ldlc_p)[1]),
  CI_Upper    = c(ci(roc_glm_p)[3], ci(roc_dlcn_p)[3], ci(roc_ldlc_p)[3]),
  DeLong_p_vs_Proteomic = c(NA_real_, delong_glm_dlcn$p.value, delong_glm_ldlc$p.value)
) %>%
  mutate(across(where(is.numeric), ~ round(., 4)))

cat("\nPaired DeLong comparison on test set (N =", nrow(data_paired), "):\n")
print(as.data.frame(benchmark_summary))
write_csv(benchmark_summary, file.path(model_dir, "roc_benchmark_delong_summary.csv"))

# ------------------------------------------------------------------------------
# 11. Out-of-sample incremental diagnostic value (IDI and continuous NRI)
# ------------------------------------------------------------------------------
tr_clin <- training_set_filtered[!is.na(training_set_filtered$Diagnosis_Binary), ]
stopifnot(
  nrow(tr_clin) == nrow(train_data_robust),
  all(as.character(tr_clin$Diagnosis_Binary) == as.character(train_data_robust$Diagnosis_Binary)),
  nrow(test_set_raw) == nrow(test_set_zscored)
)

to_num <- function(x) suppressWarnings(as.numeric(gsub(",", ".", trimws(as.character(x)))))

# Locked linear predictor (log-odds) from the 7-protein GLM
lp_train_prot <- as.numeric(predict(glm_refitted_model, newdata = train_data_robust, type = "link"))
lp_test_prot  <- as.numeric(predict(glm_refitted_model, newdata = test_set_zscored,  type = "link"))

tr_paired <- tibble(
  SampleID = tr_clin$SampleID,
  y        = as.integer(as.character(tr_clin$Diagnosis_Binary)),
  DLCN     = to_num(tr_clin$DLCN),
  LDL_C    = to_num(tr_clin$LDL_C),
  LP_Prot  = lp_train_prot
) %>%
  filter(!is.na(y), !is.na(DLCN), !is.na(LDL_C), !is.na(LP_Prot))

te_paired <- tibble(
  SampleID = test_set_raw$SampleID,
  y        = as.integer(as.character(test_set_raw$Diagnosis_Binary)),
  DLCN     = to_num(test_set_raw$DLCN),
  LDL_C    = to_num(test_set_raw$LDL_C),
  LP_Prot  = lp_test_prot
) %>%
  filter(!is.na(y), !is.na(DLCN), !is.na(LDL_C), !is.na(LP_Prot))

# Fit unweighted logistic models exclusively on training set (common prevalence scale)
mod_dlcn      <- glm(y ~ DLCN,            data = tr_paired, family = binomial())
mod_ldl       <- glm(y ~ LDL_C,           data = tr_paired, family = binomial())
mod_prot      <- glm(y ~ LP_Prot,         data = tr_paired, family = binomial())
mod_dlcn_prot <- glm(y ~ DLCN  + LP_Prot, data = tr_paired, family = binomial())
mod_ldl_prot  <- glm(y ~ LDL_C + LP_Prot, data = tr_paired, family = binomial())

te_paired <- te_paired %>%
  mutate(
    p_dlcn      = as.numeric(predict(mod_dlcn,      newdata = te_paired, type = "response")),
    p_ldl       = as.numeric(predict(mod_ldl,       newdata = te_paired, type = "response")),
    p_prot      = as.numeric(predict(mod_prot,      newdata = te_paired, type = "response")),
    p_dlcn_prot = as.numeric(predict(mod_dlcn_prot, newdata = te_paired, type = "response")),
    p_ldl_prot  = as.numeric(predict(mod_ldl_prot,  newdata = te_paired, type = "response"))
  )

calc_reclass <- function(y, p_base, p_new) {
  ev <- y == 1L
  ne <- y == 0L
  
  idi_ev <- mean(p_new[ev]) - mean(p_base[ev])
  idi_ne <- mean(p_base[ne]) - mean(p_new[ne])
  
  d <- p_new - p_base
  nri_ev <- mean(d[ev] > 0) - mean(d[ev] < 0)
  nri_ne <- mean(d[ne] < 0) - mean(d[ne] > 0)
  
  c(
    IDI               = idi_ev + idi_ne,
    IDI_FH            = idi_ev,
    IDI_Controls      = idi_ne,
    NRI_cont          = nri_ev + nri_ne,
    NRI_cont_FH       = nri_ev,
    NRI_cont_Controls = nri_ne
  )
}

run_boot_reclass <- function(y, p_base, p_new, label, n_boot = 1000L, seed = 456L) {
  obs    <- calc_reclass(y, p_base, p_new)
  idx_ev <- which(y == 1L)
  idx_ne <- which(y == 0L)
  
  set.seed(seed)
  bmat <- matrix(NA_real_, nrow = n_boot, ncol = length(obs))
  colnames(bmat) <- names(obs)
  
  for (b in seq_len(n_boot)) {
    ib <- c(sample(idx_ev, replace = TRUE), sample(idx_ne, replace = TRUE))
    bmat[b, ] <- calc_reclass(y[ib], p_base[ib], p_new[ib])
  }
  
  se      <- apply(bmat, 2, sd, na.rm = TRUE)
  ci_low  <- apply(bmat, 2, quantile, probs = 0.025, na.rm = TRUE)
  ci_high <- apply(bmat, 2, quantile, probs = 0.975, na.rm = TRUE)
  pval    <- ifelse(se > 0, 2 * pnorm(-abs(obs / se)), NA_real_)
  names(pval) <- names(obs)
  
  # Exact binomial fallback when SE == 0 due to complete separation
  d_obs <- p_new - p_base
  if (se["NRI_cont_FH"] == 0 && obs["NRI_cont_FH"] != 0) {
    n_up <- sum(d_obs[idx_ev] > 0); n_dn <- sum(d_obs[idx_ev] < 0)
    if ((n_up + n_dn) > 0) pval["NRI_cont_FH"] <- binom.test(n_up, n_up + n_dn, p = 0.5)$p.value
  }
  if (se["NRI_cont_Controls"] == 0 && obs["NRI_cont_Controls"] != 0) {
    n_dn <- sum(d_obs[idx_ne] < 0); n_up <- sum(d_obs[idx_ne] > 0)
    if ((n_up + n_dn) > 0) pval["NRI_cont_Controls"] <- binom.test(n_dn, n_up + n_dn, p = 0.5)$p.value
  }
  
  roc_b <- roc(y, p_base, levels = c(0, 1), quiet = TRUE)
  roc_n <- roc(y, p_new,  levels = c(0, 1), quiet = TRUE)
  p_dl  <- roc.test(roc_n, roc_b, method = "delong")$p.value
  
  tibble(
    Comparison = label,
    AUC_Base   = round(as.numeric(auc(roc_b)), 4),
    AUC_New    = round(as.numeric(auc(roc_n)), 4),
    DeLong_p   = ifelse(p_dl < 0.001, "<0.001", sprintf("%.4f", p_dl)),
    Metric     = names(obs),
    Estimate   = round(as.numeric(obs), 4),
    CI_95_Low  = round(as.numeric(ci_low), 4),
    CI_95_High = round(as.numeric(ci_high), 4),
    SE         = round(as.numeric(se), 4),
    P_value    = ifelse(is.na(pval), NA_character_,
                        ifelse(pval < 0.001, "<0.001", sprintf("%.4f", pval)))
  )
}

nri_idi_table <- bind_rows(
  run_boot_reclass(te_paired$y, te_paired$p_dlcn, te_paired$p_dlcn_prot,
                   "DLCNS + 7-protein vs. DLCNS alone"),
  run_boot_reclass(te_paired$y, te_paired$p_ldl,  te_paired$p_ldl_prot,
                   "LDL-C + 7-protein vs. LDL-C alone"),
  run_boot_reclass(te_paired$y, te_paired$p_dlcn, te_paired$p_prot,
                   "7-protein alone vs. DLCNS alone"),
  run_boot_reclass(te_paired$y, te_paired$p_ldl,  te_paired$p_prot,
                   "7-protein alone vs. LDL-C alone")
)

write_csv(nri_idi_table, file.path(model_dir, "reclassification_idi_nri_testset.csv"))

# ------------------------------------------------------------------------------
# 12. Out-of-sample calibration metrics (Brier score and Spiegelhalter's Z-test)
# ------------------------------------------------------------------------------
brier_summary <- function(y, p, name) {
  bs      <- mean((y - p)^2)
  bs_null <- mean((y - mean(y))^2)
  H       <- sum((y - p) * (1 - 2 * p))
  V       <- sum(p * (1 - p) * (1 - 2 * p)^2)
  Z       <- if (V > 0) H / sqrt(V) else NA_real_
  p_sz    <- if (!is.na(Z)) 2 * pnorm(-abs(Z)) else NA_real_
  
  tibble(
    Model             = name,
    AUROC             = round(as.numeric(auc(roc(y, p, levels = c(0, 1), quiet = TRUE))), 4),
    Brier_Score       = round(bs, 5),
    Brier_Skill_Score = round(1 - bs / bs_null, 4),
    OE_Ratio          = round(sum(y) / sum(p), 3),
    Spiegelhalter_Z   = round(Z, 3),
    Spiegelhalter_p   = ifelse(is.na(p_sz), NA_character_,
                               ifelse(p_sz < 0.001, "<0.001", sprintf("%.4f", p_sz)))
  )
}

calib_metrics <- bind_rows(
  brier_summary(te_paired$y, te_paired$p_prot,      "Proteomic model"),
  brier_summary(te_paired$y, te_paired$p_dlcn,      "DLCNS"),
  brier_summary(te_paired$y, te_paired$p_ldl,       "LDL-C"),
  brier_summary(te_paired$y, te_paired$p_dlcn_prot, "DLCNS + Proteomic model"),
  brier_summary(te_paired$y, te_paired$p_ldl_prot,  "LDL-C + Proteomic model")
)

write_csv(calib_metrics, file.path(model_dir, "calibration_metrics_testset.csv"))
