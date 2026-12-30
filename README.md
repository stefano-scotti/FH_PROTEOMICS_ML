# Plasma proteomic signature of Familial Hypercholesterolemia (FH)

Core R analysis pipeline supporting the manuscript: \> *Machine learning identification of a plasma proteomic phenotypic signature predictive of familial hypercholesterolemia*

## Repository structure

The analysis is organized into three sequential R scripts:

| Script | Description | Main outputs |
|------------------------|------------------------|------------------------|
| `01_TRAIN_TEST_SPLITTING.R` | Stratified 80/20 train/test partitioning with group-aware seed optimization (1,000 candidates). | `results/splits/Training_Set_FINAL.csv`, `Test_Set_FINAL.csv` |
| `02_DIFFERENTIAL_EXPRESSION.R` | Multivariable differential protein expression (`limma`) adjusted for age, sex, LDL-C, and active LLT in the training set. | `results/limma/limma_results_*.csv`, `significant_proteins_list.csv`, Figure 2 |
| `03_LASSO_BOOSTRAP.R` | 10-fold CV pre-processing lock (`caret`), 1,000-iteration bootstrap LASSO stability selection (`glmnet`), unpenalized GLM refit, internal/external validation, paired DeLong benchmarking, out-of-sample IDI/continuous NRI, and calibration metrics. | `results/model/*.rds`, `*.csv`, Figures 3A–B, 4A–B |

*Note:* Additional sensitivity scripts are available from the corresponding author upon reasonable request.

## Expected input data structure (Data Dictionary)

Scripts expect harmonized Olink NPX files placed in a local `data/` directory: - `data/NPX_Bridging_Harmonized.xlsx` (model development cohort: Italian FH + PLIC controls) - `data/External_Validation_Russian_Cohort.xlsx` (independent external Russian FH cohort)

| Column | Type | Coding / Description |
|------------------------|------------------------|------------------------|
| `SampleID` | Character | Unique de-identified sample identifier |
| `Diagnosis` | Character | Clinical/genetic subgroup: `Healthy`, `Positive` (`Gen+`), `Negative` (`Gen−`), or `Inconclusive` |
| `Diagnosis_Binary` | Integer | Binary outcome: `0` = Control, `1` = FH |
| `Age` | Numeric | Age at sampling (years) |
| `Sex` | Character | Biological sex: `M` or `F` |
| `LDL_C` | Numeric | Plasma LDL-cholesterol (mg/dL) |
| `LLT` | Integer / Factor | Active lipid-lowering therapy at sampling (`0` = No, `1` = Yes) |
| `DLCN` | Numeric | Dutch Lipid Clinic Network Score |
| `<Protein_1> ... <Protein_227>` | Numeric | Bridged Olink NPX values (all columns immediately following `DLCN`; values below assay-specific LOD encoded as `NA`) |

## Software environment and R packages

All statistical analyses, machine learning modeling, and visualizations were performed in **R version 4.6.1** (The R Foundation for Statistical Computing, Vienna, Austria). The core R packages and exact versions used in the analysis pipeline—matching those reported in the Supplementary Materials—are listed below:

| Package | Version | Citation |
|-------------|----------|-----------------------------------------------|
| `caret` | 7.0-1 | Kuhn M. Building Predictive Models in R Using the caret Package. *Journal of Statistical Software*. 2008;28(5):1–26. <doi:10.18637/jss.v028.i05>. |
| `dplyr` | 1.2.1 | Wickham H, François R, Henry L, Müller K, Vaughan D. dplyr: A Grammar of Data Manipulation. R package. 2026. <doi:10.32614/CRAN.package.dplyr>. |
| `ggplot2` | 4.0.3 | Wickham H. *ggplot2: Elegant Graphics for Data Analysis*. New York: Springer-Verlag; 2016. |
| `ggrepel` | 0.9.8 | Slowikowski K. ggrepel: Automatically Position Non-Overlapping Text Labels with 'ggplot2'. R package. 2026. <doi:10.32614/CRAN.package.ggrepel>. |
| `glmnet` | 5.0 | Friedman J, Hastie T, Tibshirani R. Regularization Paths for Generalized Linear Models via Coordinate Descent. *Journal of Statistical Software*. 2010;33(1):1–22. <doi:10.18637/jss.v033.i01>. |
| `gtsummary` | 2.5.1 | Sjoberg DD, Whiting K, Curry M, Lavery JA, Larmarange J. Reproducible Summary Tables with the gtsummary Package. *The R Journal*. 2021;13(1):570–580. <doi:10.32614/RJ-2021-053>. |
| `limma` | 3.68.0 | Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK. limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research*. 2015;43(7):e47. <doi:10.1093/nar/gkv007>. |
| `OlinkAnalyze` | 5.0.2 | Nevola K, Sandin M, Guess J, Forsberg S, Cambronero C, Pucholt P, Zhang B, Sheikhi M, Diamanti K, Kar A, Conze L, Chin K, Topouza D, Pollo S, Dong K, Hodén K. OlinkAnalyze: Facilitate Analysis of Proteomic Data from Olink. R package. 2026. <doi:10.32614/CRAN.package.OlinkAnalyze>. |
| `pROC` | 1.19.0.1 | Robin X, Turck N, Hainard A, Tiberti N, Lisacek F, Sanchez JC, Müller M. pROC: an open-source package for R and S+ to analyze and compare ROC curves. *BMC Bioinformatics*. 2011;12:77. <doi:10.1186/1471-2105-12-77>. |
| `readr` | 2.2.0 | Wickham H, Hester J, Bryan J. readr: Read Rectangular Text Data. R package. 2026. <doi:10.32614/CRAN.package.readr>. |
| `readxl` | 1.5.0 | Wickham H, Bryan J. readxl: Read Excel Files. R package. 2026. <doi:10.32614/CRAN.package.readxl>. |
| `stringr` | 1.6.0 | Wickham H. stringr: Simple, Consistent Wrappers for Common String Operations. R package. 2025. <doi:10.32614/CRAN.package.stringr>. |
| `tibble` | 3.3.1 | Müller K, Wickham H. tibble: Simple Data Frames. R package. 2026. <doi:10.32614/CRAN.package.tibble>. |
| `tidyr` | 1.3.2 | Wickham H, Vaughan D, Girlich M. tidyr: Tidy Messy Data. R package. 2025. <doi:10.32614/CRAN.package.tidyr>. |
| `writexl` | 1.5.4 | Ooms J. writexl: Export Data Frames to Excel 'xlsx' Format. R package. 2025. <doi:10.32614/CRAN.package.writexl>. |
