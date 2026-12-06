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

