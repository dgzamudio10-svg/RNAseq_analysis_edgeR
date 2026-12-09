# RNAseq_using edgeR package
* This RNA-seq pipeline uses edgeR package to perform DEG (differential gene expression) using the Expression matrix table of 3 different plant genotypes (1 wild type and 2 mutants of the C4 model species Setaria viridis) that were exposed to two different regimes of light conditions (fluctuating and constant).
## Load R packages for RNA seq (edgeR, dplyr,readr, ggplot)
1. library(edgeR)
2. library(dplyr)
3. library(readr)
4. library(ggplot2)
5. library(pheatmap)

# 1. Load the Expression matrix table (adjust read.csv / read.delim depending on separator)
* The table should have a column gene ID and cpm (count per million) values of each treatment
```
setwd("~/#######") # set your working directory
raw_df <- read.csv("Expression_matrix.csv", header = TRUE, stringsAsFactors = FALSE) #Change the CSV file as needed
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
#1c. Ensure counts are integers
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
* For this dataset, there are 3 different genotypes (WT, 348 and 357), 2 light regimes (constant and fluctuating) and 3 replicates.
```
sample_names <- colnames(count_mat) ### this table include treatment names and number of replicates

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
    rep("Fluctuating_WT", 3), # 3 is the number of replicates per each genotype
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
# 10. Comparison between genotypes within light conditions
## 10.1 WT_fluctuating vs. 348_fluctuating
```{r}
# Run Quasi Likelihood F-test for Mutant 348 vs WT under Fluctuating light
qlf_348_vs_wt_fluct <- glmQLFTest(fit, contrast = contrasts_mat[, "geno_348_vs_wt_fluct"])
tt_348_vs_wt_fluct  <- topTags(qlf_348_vs_wt_fluct, n = Inf)$table
#tt_348_vs_wt_fluct

# Extract full table (FDR is Benjamini-Hochberg adjusted p-value in edgeR)
res_edger_348flu <- topTags(qlf_348_vs_wt_fluct, n = Inf, sort.by = "none")$table

# Inspect significant DEGs (FDR < 0.05)
sig_348_vs_wt_fluct <- subset(tt_348_vs_wt_fluct, FDR < 0.05)
nrow(sig_348_vs_wt_fluct)
head(sig_348_vs_wt_fluct)
```
### 10.1.1 MA Plot of WT_fluctuating vs. 348_fluctuating
* This scatter plot identify genes that are upregulated and downregulated. If log2FC > 0, a gene is upregulated, If log2FC < 0, a gene is downregulated, If log2FC ~ 0,a gene is not differentially expressed.
```{r} 
ma_df <- tt_348_vs_wt_fluct
ma_df$sig <- !is.na(ma_df$FDR) & ma_df$FDR < 0.05 & abs(ma_df$logFC) >= 1

ggplot(ma_df, aes(x = logCPM, y = logFC)) +
  geom_hline(yintercept = 0, color = "grey60", linewidth = 0.6) +
  geom_point(
    data = subset(ma_df, !sig),
    color = "grey50",
    alpha = 0.35,
    size = 1.6
  ) +
  geom_point(
    data = subset(ma_df, sig),
    color = "#8AC926",
    alpha = 0.9,
    size = 2.2
  ) +
  scale_x_continuous(breaks = seq(0, 16, by = 2), limits = c(0, 16)) +
  labs(
    x = expression(log[2]~"Counts per Million"),
    y = expression(log[2]~"Fold Change")
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.line = element_line(color = "grey50"),
    axis.ticks = element_line(color = "grey50")
  )
```
### 10.1.2 Volcano plot of WT_fluctuating vs. 348_fluctuating
* Similar to MA plot, volcano plot also shows the upregiulated and downregulated genes that are stistically significant (p value) 
```{r}
volcano_df <- res_edger_348flu
volcano_df$gene_id <- rownames(volcano_df)
volcano_df$neg_log10_fdr <- -log10(volcano_df$FDR)

lfc_cut = 1.0
fdr_cut = 0.05

volcano_df$status <- "NS"
volcano_df$status[volcano_df$FDR < fdr_cut & volcano_df$logFC >= lfc_cut]  <- "Up"
volcano_df$status[volcano_df$FDR < fdr_cut & volcano_df$logFC <= -lfc_cut] <- "Down"
volcano_df$status <- factor(volcano_df$status, levels = c("Down", "NS", "Up"))

ggplot(volcano_df, aes(x = logFC, y = neg_log10_fdr, color = status)) +
  geom_point(alpha = 0.65, size = 1.6) +
  scale_x_continuous(limits = c(-10,10), breaks = seq(-10,10,2))+
  scale_y_continuous(breaks = seq(0,10,1))+
  scale_color_manual(values = c("Down" = "#1f77b4", "NS" = "grey70", "Up" = "#d62728")) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(fdr_cut), linetype = "dashed", color = "grey40") +
  labs(
    title = "edgeR Volcano Plot: Fluctuating_348 vs Fluctuating_WT",
    x = expression(log[2]~"Fold Change (logFC)"),
    y = expression(-log[10]~"FDR"),
    color = "DEG Status"
  ) +
  theme_bw()
```
## 10.2 WT_constant vs. 348_constant
```{r}
# Run Quasi Likelihood F-test for Mutant 348 vs WT under constant light
qlf_348_vs_wt_const <- glmQLFTest(fit, contrast = contrasts_mat[, "geno_348_vs_wt_const"])
tt_348_vs_wt_const  <- topTags(qlf_348_vs_wt_const, n = Inf)$table
#tt_348_vs_wt_fluct

# Extract full table (FDR is Benjamini-Hochberg adjusted p-value in edgeR)
res_edger_348cons <- topTags(qlf_348_vs_wt_const, n = Inf, sort.by = "none")$table

# Inspect significant DEGs (FDR < 0.05)
sig_348_vs_wt_const <- subset(tt_348_vs_wt_const, FDR < 0.05)
nrow(sig_348_vs_wt_const)
head(sig_348_vs_wt_const)
```
### 10.2.1 MA Plot of WT_constant vs. 348_constant
```{r}
ma_df <- tt_348_vs_wt_const
ma_df$sig <- !is.na(ma_df$FDR) & ma_df$FDR < 0.05 & abs(ma_df$logFC) >= 1

ggplot(ma_df, aes(x = logCPM, y = logFC)) +
  geom_hline(yintercept = 0, color = "grey60", linewidth = 0.6) +
  geom_point(
    data = subset(ma_df, !sig),
    color = "grey50",
    alpha = 0.35,
    size = 1.6
  ) +
  geom_point(
    data = subset(ma_df, sig),
    color = "#8AC926",
    alpha = 0.9,
    size = 2.2
  ) +
  scale_x_continuous(breaks = seq(0, 16, by = 2), limits = c(0, 16)) +
  labs(
    x = expression(log[2]~"Counts per Million"),
    y = expression(log[2]~"Fold Change")
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.line = element_line(color = "grey50"),
    axis.ticks = element_line(color = "grey50")
  )
```
### 10.2.2 Volcano plot of WT_constant vs. 348_constant
```{r}
volcano_df <- res_edger_348cons
volcano_df$gene_id <- rownames(volcano_df)
volcano_df$neg_log10_fdr <- -log10(volcano_df$FDR)

lfc_cut = 1.0
fdr_cut = 0.05

volcano_df$status <- "NS"
volcano_df$status[volcano_df$FDR < fdr_cut & volcano_df$logFC >= lfc_cut]  <- "Up"
volcano_df$status[volcano_df$FDR < fdr_cut & volcano_df$logFC <= -lfc_cut] <- "Down"
volcano_df$status <- factor(volcano_df$status, levels = c("Down", "NS", "Up"))

ggplot(volcano_df, aes(x = logFC, y = neg_log10_fdr, color = status)) +
  geom_point(alpha = 0.65, size = 1.6) +
  scale_x_continuous(limits = c(-10,10), breaks = seq(-10,10,2))+
  scale_y_continuous(breaks = seq(0,10,1))+
  scale_color_manual(values = c("Down" = "#1f77b4", "NS" = "grey70", "Up" = "#d62728")) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(fdr_cut), linetype = "dashed", color = "grey40") +
  labs(
    title = "edgeR Volcano Plot: Constant_348 vs Constant_WT",
    x = expression(log[2]~"Fold Change (logFC)"),
    y = expression(-log[10]~"FDR"),
    color = "DEG Status"
  ) +
  theme_bw()
```
## 10.3 WT_fluctuating vs. 357_fluctuating
```{r}
# Run Quasi Likelihood F-test for Mutant 357 vs WT under Fluctuating light
qlf_357_vs_wt_fluct <- glmQLFTest(fit, contrast = contrasts_mat[, "geno_357_vs_wt_fluct"])
tt_357_vs_wt_fluct  <- topTags(qlf_357_vs_wt_fluct, n = Inf)$table
#tt_348_vs_wt_fluct

# Extract full table (FDR is Benjamini-Hochberg adjusted p-value in edgeR)
res_edger_357flu <- topTags(qlf_357_vs_wt_fluct, n = Inf, sort.by = "none")$table

# Inspect significant DEGs (FDR < 0.05)
sig_357_vs_wt_fluct <- subset(tt_357_vs_wt_fluct, FDR < 0.05)
nrow(sig_357_vs_wt_fluct)
head(sig_357_vs_wt_fluct)
```
### 10.3.1 MA Plot of WT_fluctuating vs. 357_fluctuating
```{r}
ma_df <- tt_357_vs_wt_fluct
ma_df$sig <- !is.na(ma_df$FDR) & ma_df$FDR < 0.05 & abs(ma_df$logFC) >= 1

ggplot(ma_df, aes(x = logCPM, y = logFC)) +
  geom_hline(yintercept = 0, color = "grey60", linewidth = 0.6) +
  geom_point(
    data = subset(ma_df, !sig),
    color = "grey50",
    alpha = 0.35,
    size = 1.6
  ) +
  geom_point(
    data = subset(ma_df, sig),
    color = "#8AC926",
    alpha = 0.9,
    size = 2.2
  ) +
  scale_x_continuous(breaks = seq(0, 16, by = 2), limits = c(0, 16)) +
  labs(
    x = expression(log[2]~"Counts per Million"),
    y = expression(log[2]~"Fold Change")
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.line = element_line(color = "grey50"),
    axis.ticks = element_line(color = "grey50")
  )
```
### 10.3.2 Volcano plot of WT_fluctuating vs. 357_fluctuating
```{r}
volcano_df <- res_edger_357flu
volcano_df$gene_id <- rownames(volcano_df)
volcano_df$neg_log10_fdr <- -log10(volcano_df$FDR)

lfc_cut = 1.0
fdr_cut = 0.05

volcano_df$status <- "NS"
volcano_df$status[volcano_df$FDR < fdr_cut & volcano_df$logFC >= lfc_cut]  <- "Up"
volcano_df$status[volcano_df$FDR < fdr_cut & volcano_df$logFC <= -lfc_cut] <- "Down"
volcano_df$status <- factor(volcano_df$status, levels = c("Down", "NS", "Up"))

ggplot(volcano_df, aes(x = logFC, y = neg_log10_fdr, color = status)) +
  geom_point(alpha = 0.65, size = 1.6) +
  scale_x_continuous(limits = c(-10,10), breaks = seq(-10,10,2))+
  scale_y_continuous(breaks = seq(0,10,1))+
  scale_color_manual(values = c("Down" = "#1f77b4", "NS" = "grey70", "Up" = "#d62728")) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(fdr_cut), linetype = "dashed", color = "grey40") +
  labs(
    title = "edgeR Volcano Plot: Fluctuating_357 vs Fluctuating_WT",
    x = expression(log[2]~"Fold Change (logFC)"),
    y = expression(-log[10]~"FDR"),
    color = "DEG Status"
  ) +
  theme_bw()
```
## 10.4 WT_constant vs. 357_constant
```{r}
# Run Quasi Likelihood F-test for Mutant 348 vs WT under constant light
qlf_357_vs_wt_const <- glmQLFTest(fit, contrast = contrasts_mat[, "geno_357_vs_wt_const"])
tt_357_vs_wt_const  <- topTags(qlf_357_vs_wt_const, n = Inf)$table
#tt_348_vs_wt_fluct

# Extract full table (FDR is Benjamini-Hochberg adjusted p-value in edgeR)
res_edger_357cons <- topTags(qlf_357_vs_wt_const, n = Inf, sort.by = "none")$table

# Inspect significant DEGs (FDR < 0.05)
sig_357_vs_wt_const <- subset(tt_357_vs_wt_const, FDR < 0.05)
nrow(sig_357_vs_wt_const)
head(sig_357_vs_wt_const)
```
### 10.4.1 MA Plot of WT_constant vs. 357_constant
```{r}
ma_df <- tt_357_vs_wt_const
ma_df$sig <- !is.na(ma_df$FDR) & ma_df$FDR < 0.05 & abs(ma_df$logFC) >= 1

ggplot(ma_df, aes(x = logCPM, y = logFC)) +
  geom_hline(yintercept = 0, color = "grey60", linewidth = 0.6) +
  geom_point(
    data = subset(ma_df, !sig),
    color = "grey50",
    alpha = 0.35,
    size = 1.6
  ) +
  geom_point(
    data = subset(ma_df, sig),
    color = "#8AC926",
    alpha = 0.9,
    size = 2.2
  ) +
  scale_x_continuous(breaks = seq(0, 16, by = 2), limits = c(0, 16)) +
  labs(
    x = expression(log[2]~"Counts per Million"),
    y = expression(log[2]~"Fold Change")
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.line = element_line(color = "grey50"),
    axis.ticks = element_line(color = "grey50")
  )
```
### 10.4.2 Volcano plot of WT_constant vs. 357_constant
```{r}
volcano_df <- res_edger_357cons
volcano_df$gene_id <- rownames(volcano_df)
volcano_df$neg_log10_fdr <- -log10(volcano_df$FDR)

lfc_cut = 1.0
fdr_cut = 0.05

volcano_df$status <- "NS"
volcano_df$status[volcano_df$FDR < fdr_cut & volcano_df$logFC >= lfc_cut]  <- "Up"
volcano_df$status[volcano_df$FDR < fdr_cut & volcano_df$logFC <= -lfc_cut] <- "Down"
volcano_df$status <- factor(volcano_df$status, levels = c("Down", "NS", "Up"))

ggplot(volcano_df, aes(x = logFC, y = neg_log10_fdr, color = status)) +
  geom_point(alpha = 0.65, size = 1.6) +
  scale_x_continuous(limits = c(-10,10), breaks = seq(-10,10,2))+
  scale_y_continuous(breaks = seq(0,10,1))+
  scale_color_manual(values = c("Down" = "#1f77b4", "NS" = "grey70", "Up" = "#d62728")) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(fdr_cut), linetype = "dashed", color = "grey40") +
  labs(
    title = "edgeR Volcano Plot: Constant_357 vs Constant_WT",
    x = expression(log[2]~"Fold Change (logFC)"),
    y = expression(-log[10]~"FDR"),
    color = "DEG Status"
  ) +
  theme_bw()
```