# RNAseq_using edgeR package
* This RNA-seq pipeline uses edgeR package to perform DEG (differential gene expression) using the Expression matrix table of 3 different plant genotypes (1 wild type and 2 mutants of the C4 model species Setaria viridis) that were exposed to two different regimes of light conditions (fluctuating and constant).
## Load R packages for RNA seq (edgeR, dplyr,readr, ggplot)
1. library(edgeR)
2. library(dplyr)
3. library(readr)
4. library(ggplot2)
5. library(pheatmap)

# 1. Load the Expression matrix table (adjust read.csv / read.delim depending on separator)
```
setwd("~/cousins/zamudio/Data")
raw_df <- read.csv("Expression_matrix.csv", header = TRUE, stringsAsFactors = FALSE)
```
#1a. Extract only the count columns (18 samples)
```
count_cols <- grep("_count$", colnames(raw_df), value = TRUE)
count_mat <- as.matrix(raw_df[, count_cols])
```
#1b. Assign gene_id as row names
```
rownames(count_mat) <- raw_df$gene_id
```
#1c. Ensure counts are integers (DESeq2 requires integer mode)
#Check first if non-integers exist; if from quantification/averaging, round cleanly:
```
count_mat <- round(count_mat)
storage.mode(count_mat) <- "integer"
```
#Quick sanity check
```
dim(count_mat)         #Should be (num_genes, # of samples)
```
# 2. Build a metadata that aligns the matrix data
```
sample_names <- colnames(count_mat)

col_data <- data.frame(
  row.names = sample_names,
  sample_id = sample_names,
  genotype  = factor(c(
    "WT", "WT", "WT",
    "348", "348", "348",
    "357", "357", "357",
    "WT", "WT", "WT",
    "348", "348", "348",
    "357", "357", "357"
  )),
  light = factor(c(
    rep("Fluctuating", 9),
    rep("Constant", 9)
  )),
   group = factor(c(
    rep("Fluctuating_WT", 3),
    rep("Fluctuating_348", 3),
    rep("Fluctuating_357", 3),
    rep("Constant_WT", 3),
    rep("Constant_348", 3),
    rep("Constant_357", 3)
  ))  
)
```
#Verify exact sample alignment
```
stopifnot(all(rownames(col_data) == colnames(count_mat)))
```
# 3. Create DGEList with sample metadata
```
y <- DGEList(counts = count_mat, samples = col_data, group = col_data$group)
head(y)
```
# 4. Filter lowly expressed genes across groups (replaces manual rowSums >= 10, adjust this number as needed)
```
keep <- filterByExpr(y, group = col_data$group, min.count=10, min.total.count = 10)
y <- y[keep, , keep.lib.sizes = FALSE]
y
```
# 5. Calculate trimmed mean of M values (TMM) normalization factors
```
y <- calcNormFactors(y, method = "TMM")
y
```
# 6. PCA plots 
## 6.1 Quick MDS plot colored by group (option 1)
```
plotMDS(y, col = as.numeric(col_data$group), pch = 19, main = "MDS Plot: 18 Setaria Samples")
#legend("topleft", legend = levels(col_data$group), col = seq_along(levels(col_data$group)), pch = 19, cex = 0.5, horiz = FALSE,ncol = 2))
```
## 6.2 PCA plot (option 2)
```
#Compute normalized log2 CPM across all 18 samples and transpose (samples as rows, genes as columns)
logcpm_mat <- cpm(y, log = TRUE, prior.count = 1)
pca_fit <- prcomp(t(logcpm_mat), center = TRUE, scale. = FALSE)

# Extract percentage of variance explained by PC1 and PC2
pct_var <- round(100 * (pca_fit$sdev^2) / sum(pca_fit$sdev^2), 1)

# Build plotting data frame aligned with col_data
pca_df <- data.frame(
  sample_id = rownames(pca_fit$x),
  PC1 = pca_fit$x[, 1],
  PC2 = pca_fit$x[, 2],
  col_data[rownames(pca_fit$x), c("genotype", "light", "group"), drop = FALSE]
)

# Plot PC1 (x-axis) vs PC2 (y-axis)
ggplot(pca_df, aes(x = PC1, y = PC2, color = group, shape = light)) +
  geom_point(size = 3.5, alpha = 0.9) +
  labs(
    title = "PCA Plot: 18 Setaria Samples",
    x = paste0("PC1 (", pct_var[1], "% variance)"),
    y = paste0("PC2 (", pct_var[2], "% variance)"),
    color = "Group",
    shape = "Light"
  ) +
  theme_bw()
```
# 7. Design Matrix, Dispersion Estimation & Quasi-Likelihood GLM
```
# Design without intercept so each group has its own direct parameter
design <- model.matrix(~ 0 + col_data$group)
colnames(design) <- levels(col_data$group)
design
```
# 8. Estimate common, trended, and tagwise dispersions
```
y <- estimateDisp(y, design, robust = TRUE)
names(y)
plotBCV(y) # optional dispersion diagnostic
```
# 9. Fit quasi-likelihood negative binomial GLM (recommended for bulk RNA-seq)
```{r}
fit <- glmQLFit(y, design, robust = TRUE)
# Contrasts: Genotypes, Light Conditions & Light-Response Differences (modify the comparisons as needed)
contrasts_mat <- makeContrasts(
  # Between genotypes within Fluctuating light
  geno_348_vs_wt_fluct   = Fluctuating_348 - Fluctuating_WT,
  geno_357_vs_wt_fluct   = Fluctuating_357 - Fluctuating_WT,
  geno_357_vs_348_fluct  = Fluctuating_357 - Fluctuating_348,
  
  # Between genotypes within Constant light
  geno_348_vs_wt_const   = Constant_348 - Constant_WT,
  geno_357_vs_wt_const   = Constant_357 - Constant_WT,
  
  # Between light conditions within each genotype
  light_fluct_vs_const_wt  = Fluctuating_WT  - Constant_WT,
  light_fluct_vs_const_348 = Fluctuating_348 - Constant_348,
  light_fluct_vs_const_357 = Fluctuating_357 - Constant_357,
  
  # Light-response difference between genotypes:
  # (Fluctuating_348 - Constant_348) - (Fluctuating_WT - Constant_WT)
  light_diff_348_vs_wt   = (Fluctuating_348 - Constant_348) - (Fluctuating_WT - Constant_WT),
  light_diff_357_vs_wt   = (Fluctuating_357 - Constant_357) - (Fluctuating_WT - Constant_WT),
  
  levels = design
)
contrasts_mat
```
# 10. Comparison between genotypes and light conditions


