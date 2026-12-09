#Load packages for RNA seq using edgeR package
library(edgeR)
library(dplyr)
library(readr)
library(ggplot2)
library(heatmap)
# Load your Expression matrix table (adjust read.csv / read.delim depending on separator)
setwd ("~/###")`
raw_df <- read.csv("Expression_matrix.csv", header = TRUE, stringsAsFactors = FALSE)

# Extract only the count columns (# samples)
count_cols <- grep("_count$", colnames(raw_df), value = TRUE)
count_mat <- as.matrix(raw_df[, count_cols])

# Assign gene_id as row names
rownames(count_mat) <- raw_df$gene_id

# Check first if non-integers exist; if from quantification/averaging, round cleanly:
count_mat <- round(count_mat)
storage.mode(count_mat) <- "integer"

# Quick sanity check
dim(count_mat)         # Should be [num_genes, # of samples]

# Build a metadata that aligns the matrix data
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

# Ensure exact sample alignment
stopifnot(all(rownames(col_data) == colnames(count_mat)))

# Create DGEList with sample metadata
y <- DGEList(counts = count_mat, samples = col_data, group = col_data$group)

# Filter lowly expressed genes across groups (replaces manual rowSums >= 10)
keep <- filterByExpr(y, group = col_data$group)
y <- y[keep, , keep.lib.sizes = FALSE]

# 3. Calculate trimmed mean of M values (TMM) normalization factors
y <- calcNormFactors(y, method = "TMM")
y

# Quick MDS plot colored by group
plotMDS(y, col = as.numeric(col_data$group), pch = 19, main = "MDS Plot: 18 Setaria Samples")
legend("topleft", legend = levels(col_data$group), col = seq_along(levels(col_data$group)), pch = 19, cex = 0.5, horiz = FALSE,ncol = 2)

### PCA plot
# Compute normalized log2 CPM across all 18 samples and transpose (samples as rows, genes as columns)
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

##Design Matrix, Dispersion Estimation & Quasi-Likelihood GLM
# Design without intercept so each group has its own direct parameter
design <- model.matrix(~ 0 + col_data$group)
colnames(design) <- levels(col_data$group)

# Estimate common, trended, and tagwise dispersions
y <- estimateDisp(y, design, robust = TRUE)
names(y)
plotBCV(y) # optional dispersion diagnostic

# Fit quasi-likelihood negative binomial GLM (recommended for bulk RNA-seq)
fit <- glmQLFit(y, design, robust = TRUE)

##Contrasts: Genotypes, Light Conditions & Light-Response Differences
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

# Run Quasi Likelihood F-test for Mutant 348 vs WT under Fluctuating light
qlf_348_vs_wt_fluct <- glmQLFTest(fit, contrast = contrasts_mat[, "geno_348_vs_wt_fluct"])
tt_348_vs_wt_fluct  <- topTags(qlf_348_vs_wt_fluct, n = Inf)$table
#tt_348_vs_wt_fluct

# Extract full table (FDR is Benjamini-Hochberg adjusted p-value in edgeR)
res_edger <- topTags(qlf_348_vs_wt_fluct, n = Inf, sort.by = "none")$table

# Inspect significant DEGs (FDR < 0.05)
sig_348_vs_wt_fluct <- subset(tt_348_vs_wt_fluct, FDR < 0.05)
nrow(sig_348_vs_wt_fluct)
head(sig_348_vs_wt_fluct)

# Example: Light-response difference between 348 gen and WT
qlf_light_diff_348_vs_wt <- glmQLFTest(fit, contrast = contrasts_mat[, "light_diff_348_vs_wt"])
tt_light_diff_348_vs_wt  <- topTags(qlf_light_diff_348_vs_wt, n = Inf)$table

# MA PLOT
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

# VOLCANO PLOT
volcano_df <- res_edger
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

#HEAT MAP
# Compute log2 CPM using TMM-adjusted library sizes
logcpm_all <- cpm(y, log = TRUE, prior.count = 1)

# Select top 50 DEGs (FDR < 0.05) ordered by significance
sig_ordered <- res_edger[order(res_edger$FDR), ]
top_degs <- rownames(subset(sig_ordered, FDR < 0.05))
top_degs <- top_degs[seq_len(min(50, length(top_degs)))]

# Order samples cleanly by light and genotype
ord <- order(col_data$light, col_data$genotype, col_data$sample_id)
hm_mat <- logcpm_all[top_degs, ord, drop = FALSE]
ann_col <- col_data[ord, c("genotype", "light", "group")]

pheatmap(
  hm_mat,
  scale = "row",
  cluster_cols = FALSE,
  cluster_rows = TRUE,
  annotation_col = ann_col,
  show_rownames = (nrow(hm_mat) <= 60),
  fontsize_row = 8,
  main = "edgeR Top DEGs Across All 18 Setaria Samples"
)