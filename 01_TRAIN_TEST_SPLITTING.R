# ==============================================================================
# TRAIN_TEST_SPLIT.R
# Stratified 80/20 train/test split with seed optimization (1,000 candidates)
# ==============================================================================

library(caret)
library(dplyr)
library(readxl)

# ------------------------------------------------------------------------------
# Configuration
# ------------------------------------------------------------------------------
input_file <- file.path("data", "NPX_Bridging_Harmonized.xlsx")
output_dir <- file.path("results", "splits")
train_prop <- 0.80
n_seeds    <- 1000L

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Load harmonized development cohort and define stratification variable
# ------------------------------------------------------------------------------
df <- read_excel(input_file)

df_strat <- df %>%
  mutate(
    Age_Group = ifelse(Age < 18, "Ped", "Adult"),
    Strat_Var = case_when(
      Diagnosis == "Healthy"                                              ~ "Control_Adult",
      Diagnosis == "Positive" & Age_Group == "Adult"                      ~ "FH_GenPos_Adult",
      Diagnosis == "Positive" & Age_Group == "Ped"                        ~ "FH_GenPos_Ped",
      Diagnosis %in% c("Negative", "Inconclusive") & Age_Group == "Adult" ~ "FH_ClinInc_Adult",
      Diagnosis %in% c("Negative", "Inconclusive") & Age_Group == "Ped"   ~ "FH_ClinInc_Ped",
      TRUE                                                                ~ "Uncategorized"
    )
  )

# ------------------------------------------------------------------------------
# 2. Seed optimization via group-aware composite imbalance penalty
# ------------------------------------------------------------------------------
best_seed      <- NA_integer_
min_penalty    <- Inf
best_train_idx <- NULL

for (s in seq_len(n_seeds)) {
  set.seed(s)
  idx <- createDataPartition(df_strat$Strat_Var, p = train_prop, list = FALSE)
  
  train_tmp <- df_strat[idx, ]
  test_tmp  <- df_strat[-idx, ]
  
  # Controls imbalance penalty (weights: Age 1.0, Sex 0.8, LDL-C 0.3)
  tr_ctrl <- filter(train_tmp, Diagnosis == "Healthy")
  te_ctrl <- filter(test_tmp,  Diagnosis == "Healthy")
  
  penalty_ctrl <-
    abs(mean(tr_ctrl$Age,   na.rm = TRUE) - mean(te_ctrl$Age,   na.rm = TRUE)) * 1.0 +
    abs(mean(tr_ctrl$Sex == "M", na.rm = TRUE) - mean(te_ctrl$Sex == "M", na.rm = TRUE)) * 100 * 0.8 +
    abs(mean(tr_ctrl$LDL_C, na.rm = TRUE) - mean(te_ctrl$LDL_C, na.rm = TRUE)) * 0.3
  
  # FH imbalance penalty (weights: Age 2.0, Sex 1.5, LDL-C 0.5)
  tr_fh <- filter(train_tmp, Diagnosis != "Healthy")
  te_fh <- filter(test_tmp,  Diagnosis != "Healthy")
  
  penalty_fh <-
    abs(mean(tr_fh$Age,   na.rm = TRUE) - mean(te_fh$Age,   na.rm = TRUE)) * 2.0 +
    abs(mean(tr_fh$Sex == "M", na.rm = TRUE) - mean(te_fh$Sex == "M", na.rm = TRUE)) * 100 * 1.5 +
    abs(mean(tr_fh$LDL_C, na.rm = TRUE) - mean(te_fh$LDL_C, na.rm = TRUE)) * 0.5
  
  # Composite penalty (FH weighted 2x relative to controls)
  current_penalty <- (penalty_fh * 2.0) + (penalty_ctrl * 1.0)
  
  if (current_penalty < min_penalty) {
    min_penalty    <- current_penalty
    best_seed      <- s
    best_train_idx <- idx
  }
}

# ------------------------------------------------------------------------------
# 3. Export optimal train/test datasets and print balance summary
# ------------------------------------------------------------------------------
train_set <- df[best_train_idx, ]
test_set  <- df[-best_train_idx, ]

write.csv(train_set, file.path(output_dir, "Training_Set_FINAL.csv"), row.names = FALSE)
write.csv(test_set,  file.path(output_dir, "Test_Set_FINAL.csv"),     row.names = FALSE)

balance_summary <- bind_rows(
  mutate(train_set, Set = "Training"),
  mutate(test_set,  Set = "Test")
) %>%
  mutate(Group = ifelse(Diagnosis == "Healthy", "Controls", "FH")) %>%
  group_by(Group, Set) %>%
  summarise(
    N       = n(),
    Age     = round(mean(Age,        na.rm = TRUE), 1),
    LDL_C   = round(mean(LDL_C,      na.rm = TRUE), 1),
    Men_pct = round(mean(Sex == "M", na.rm = TRUE) * 100, 1),
    .groups = "drop"
  )

cat(sprintf("Optimal seed: %d (penalty = %.2f)\n", best_seed, min_penalty))
print(as.data.frame(balance_summary))
