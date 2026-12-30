# ==============================================================================
# DIFFERENTIAL_EXPRESSION_ANALYSIS.R
# Differential protein expression (FH vs. Controls) via limma in the training set
# ==============================================================================

library(readr)
library(dplyr)
library(tibble)
library(limma)
library(ggplot2)
library(ggrepel)

# ------------------------------------------------------------------------------
# Configuration
# ------------------------------------------------------------------------------
input_file <- file.path("results", "splits", "Training_Set_FINAL.csv")
output_dir <- file.path("results", "limma")
fig_dir    <- file.path("results", "figures")
csv_delim  <- ","   # Set to ";" if using semicolon-delimited input
fdr_thr    <- 0.05

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir,    recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Load training set and preprocess clinical covariates / proteins
# ------------------------------------------------------------------------------
df <- read_delim(
  input_file,
  delim          = csv_delim,
  locale         = locale(decimal_mark = ".", encoding = "UTF-8"),
  show_col_types = FALSE
)

if ("Diagnosis" %in% names(df)) {
  df <- select(df, -Diagnosis)
}

# Complete-case filtering on outcome and adjustment covariates
outcome_col    <- "Diagnosis_Binary"
covariate_cols <- c("Age", "Sex", "LDL_C", "LLT")
df_clean <- df %>%
  filter(complete.cases(pick(all_of(c(outcome_col, covariate_cols)))))

# Identify protein columns (all columns following DLCN)
dlcn_idx <- which(names(df_clean) == "DLCN")
if (length(dlcn_idx) == 0) stop("Column 'DLCN' not found in input dataset.")
protein_cols <- names(df_clean)[(dlcn_idx + 1):ncol(df_clean)]

# Training-set median imputation for residual protein NAs
for (col in protein_cols) {
  na_idx <- is.na(df_clean[[col]])
  if (any(na_idx)) {
    med_val <- median(df_clean[[col]], na.rm = TRUE)
    df_clean[[col]][na_idx] <- ifelse(is.na(med_val), 0, med_val)
  }
}

# ------------------------------------------------------------------------------
# 2. Differential expression modeling (limma with eBayes trend & robust)
# ------------------------------------------------------------------------------
diagnosis_f <- as.factor(df_clean$Diagnosis_Binary)
sex_f       <- as.factor(df_clean$Sex)
llt_f       <- as.factor(df_clean$LLT)
age_num     <- as.numeric(df_clean$Age)
ldl_num     <- as.numeric(df_clean$LDL_C)

design <- model.matrix(~ 0 + diagnosis_f + age_num + sex_f + ldl_num + llt_f)
colnames(design)[1:2] <- c("Diagnosis_Binary_0", "Diagnosis_Binary_1")

expr_mat <- t(as.matrix(select(df_clean, all_of(protein_cols))))

fit <- lmFit(expr_mat, design)
contrasts_mat <- makeContrasts(
  Diagnosis_Binary_1_vs_0 = Diagnosis_Binary_1 - Diagnosis_Binary_0,
  levels = design
)

fit2 <- contrasts.fit(fit, contrasts_mat)
fit2 <- eBayes(fit2, trend = TRUE, robust = TRUE)

results_limma <- topTable(
  fit2,
  coef          = "Diagnosis_Binary_1_vs_0",
  number        = Inf,
  adjust.method = "fdr"
)

# ------------------------------------------------------------------------------
# 3. Export differential expression tables
# ------------------------------------------------------------------------------
results_full <- rownames_to_column(results_limma, "protein_name")
results_sig  <- filter(results_full, adj.P.Val < fdr_thr)

write_csv(results_full, file.path(output_dir, "limma_results_FULL.csv"))
write_csv(results_sig,  file.path(output_dir, "limma_results_SIGNIFICANT.csv"))
write_csv(select(results_sig, protein_name),
          file.path(output_dir, "significant_proteins_list.csv"))

cat(sprintf(
  "limma completed (N = %d samples, %d proteins): %d significant at FDR < %.2f (%d up, %d down)\n",
  nrow(df_clean), nrow(results_full), nrow(results_sig), fdr_thr,
  sum(results_sig$logFC > 0), sum(results_sig$logFC < 0)
))

# ------------------------------------------------------------------------------
# 4. Figure 2: Volcano plot (FDR < 0.05)
# ------------------------------------------------------------------------------
volcano_df <- results_full %>%
  rename(Protein = protein_name) %>%
  mutate(
    neg_log10_p = -log10(adj.P.Val),
    Status = factor(
      case_when(
        adj.P.Val < fdr_thr & logFC > 0 ~ "Upregulated in FH",
        adj.P.Val < fdr_thr & logFC < 0 ~ "Downregulated in FH",
        TRUE                            ~ "Not significant"
      ),
      levels = c("Upregulated in FH", "Downregulated in FH", "Not significant")
    )
  )

top_fdr  <- volcano_df %>% filter(Status != "Not significant") %>% arrange(adj.P.Val)   %>% head(5) %>% pull(Protein)
top_up   <- volcano_df %>% filter(Status == "Upregulated in FH") %>% arrange(desc(logFC)) %>% head(5) %>% pull(Protein)
top_down <- volcano_df %>% filter(Status == "Downregulated in FH") %>% arrange(logFC)     %>% head(5) %>% pull(Protein)
to_label <- unique(c(top_fdr, top_up, top_down))

volcano_df <- mutate(volcano_df, Label = ifelse(Protein %in% to_label, Protein, NA_character_))

cols_volcano <- c(
  "Upregulated in FH"   = "#D32F2F",
  "Downregulated in FH" = "#1976D2",
  "Not significant"     = "grey80"
)

p_volcano <- ggplot(volcano_df, aes(x = logFC, y = neg_log10_p)) +
  geom_hline(yintercept = -log10(fdr_thr), linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_point(data = filter(volcano_df, Status == "Not significant"), color = "grey80", size = 1.6, alpha = 0.65) +
  geom_point(data = filter(volcano_df, Status != "Not significant"), aes(color = Status), size = 1.9, alpha = 0.85) +
  geom_text_repel(
    data               = filter(volcano_df, !is.na(Label)),
    aes(label          = Label),
    fontface           = "italic",
    size               = 3.0,
    color              = "black",
    box.padding        = unit(0.35, "lines"),
    point.padding      = unit(0.25, "lines"),
    segment.color      = "grey50",
    segment.size       = 0.3,
    max.overlaps       = 20,
    min.segment.length = 0.2
  ) +
  scale_color_manual(values = cols_volcano) +
  labs(
    title    = "Differential Protein Expression: FH vs. Controls",
    subtitle = sprintf(
      "Training set (n=%d) | Upregulated: %d | Downregulated: %d | FDR < 0.05",
      nrow(df_clean),
      sum(volcano_df$Status == "Upregulated in FH"),
      sum(volcano_df$Status == "Downregulated in FH")
    ),
    x       = expression(log[2] ~ "Fold Change (FH / Controls)"),
    y       = expression(-log[10] ~ "(FDR-adjusted" ~ italic(P) ~ ")"),
    caption = sprintf("%d proteins significant at FDR < 0.05 advanced to the modelling phase.", nrow(results_sig))
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title        = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle     = element_text(hjust = 0.5, color = "grey35", size = 11, margin = margin(b = 8)),
    plot.caption      = element_text(color = "grey50", size = 8, hjust = 0, margin = margin(t = 10)),
    axis.line         = element_line(color = "black", linewidth = 0.7),
    axis.ticks        = element_line(color = "black", linewidth = 0.7),
    axis.text         = element_text(color = "black", size = 11),
    axis.title        = element_text(face = "bold", size = 12),
    panel.grid        = element_blank(),
    plot.margin       = margin(t = 12, r = 15, b = 10, l = 10),
    legend.position   = c(0.18, 0.93),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    legend.margin     = margin(4, 8, 4, 8),
    legend.text       = element_text(size = 10),
    legend.title      = element_blank(),
    legend.key.size   = unit(0.45, "lines")
  )

ggsave(file.path(fig_dir, "Figure2_Volcano_FH_vs_Controls.png"), plot = p_volcano, width = 7, height = 7, dpi = 600)
ggsave(file.path(fig_dir, "Figure2_Volcano_FH_vs_Controls.pdf"), plot = p_volcano, width = 7, height = 7)
