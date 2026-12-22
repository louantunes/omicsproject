#set the working directory


if (!requireNamespace("edgeR", quietly = TRUE)) {
  BiocManager::install("edgeR")
}

library(edgeR)
library(limma)
library(readxl)

#load filtered metadata
meta <- read_excel("data/filtered_data/filtered_metadata.xlsx")

#load filtered gene counts
counts <- read.delim(
  "data/filtered_data/filtered_gene_counts.tsv",
  check.names = FALSE
)

#create count matrix excluding gene name column
count_matrix <- as.matrix(counts[, -1])

#assign gene IDs as row names
rownames(count_matrix) <- counts$Gene

#make sure counts are number values
storage.mode(count_matrix) <- "numeric"

#this to make sure the structure is right, rows = genes and columns = samples

#create a DGEList (Differential Gene Expression List) object
y <- DGEList(counts = count_matrix)

#drop N_unmapped N_multimapping N_noFeature N_ambiguous (first 4) rows
y <- y[-(1:4), , keep.lib.sizes = FALSE]

#use the phase (1 or 2) as the factor
group <- factor(meta$phase)

#create the keep condition to apply the filterByExpr to the genes in the DGE list
keep <- filterByExpr(y, group = group)

#apply the keep condition to the list
yfiltered <- y[keep, , keep.lib.sizes = FALSE]

#normalization
ynormalized <- normLibSizes(yfiltered)


#check the normalization factors
ynormalized$samples


#PLOTS


colours <- c("blue", "red")[group]

# Create MDS plot
plotMDS(
  yfiltered,
  labels = colnames(yfiltered),
  col = colours,
  main = "Before normalization MDS plot - Gene expression"
)


plotMDS(
  ynormalized,
  labels = colnames(ynormalized),
  col = colours,
  main = "After normalization MDS plot - Gene expression"
)

barplot(
  yfiltered$samples$lib.size,
  names.arg = colnames(yfiltered),
  las = 2,
  col = colours,
  main = "Library sizes",
  ylab = "Number of reads",
  xlab = "Samples"
)

plotMDS(ynormalized, col = as.integer(group))

library(ggplot2)
library(tidyr)

# totals before normalization
raw_total <- colSums(ynormalized$counts)

# scale counts by relative effective library size
eff_size <- ynormalized$samples$lib.size * ynormalized$samples$norm.factors
size_factor <- eff_size / exp(mean(log(eff_size)))
norm_counts <- sweep(ynormalized$counts, 2, size_factor, "/")

norm_check <- data.frame(
  sample = colnames(ynormalized),
  raw = raw_total,
  normalized = colSums(norm_counts)
)

norm_check_long <- pivot_longer(
  norm_check,
  cols = c(raw, normalized),
  names_to = "data",
  values_to = "total_counts"
)

ggplot(norm_check_long,
       aes(x = reorder(sample, total_counts), y = total_counts, color = data)) +
  geom_line(aes(group = sample), color = "grey70") +
  geom_point(size = 2) +
  coord_flip() +
  theme_classic() +
  labs(x = "Sample", y = "Total gene counts", color = "",
       title = "Library size before and after normalization")





#=========================
#EXPLORATORY DATA ANALYSIS
#=========================


#PCA

# Calculate log2 counts per million
logCPM <- cpm(ynormalized, log = TRUE, prior.count = 2)

pca <- prcomp(t(logCPM), scale. = FALSE)


# Calculate percentage of variance explained
percentVar <- (pca$sdev^2 / sum(pca$sdev^2)) * 100


# Create data frame with PCA results
pca_data <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  phase = group
)

# Plot PCA
ggplot(pca_data, aes(x = PC1, y = PC2, color = phase)) +
  geom_point(size = 4) +
  labs(
    title = "PCA of Gene Expression Data",
    x = paste0("PC1: ", round(percentVar[1], 2), "%"),
    y = paste0("PC2: ", round(percentVar[2], 2), "%"),
    color = "Phase"
  ) +
  theme_minimal()


# Create data frame with PCA results
pca_data <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  gender = factor(meta$sex)
)

# Plot PCA coloured by gender
ggplot(pca_data, aes(x = PC1, y = PC2, color = gender)) +
  geom_point(size = 4) +
  labs(
    title = "PCA of Gene Expression Data by Gender",
    x = paste0("PC1: ", round(percentVar[1], 2), "%"),
    y = paste0("PC2: ", round(percentVar[2], 2), "%"),
    color = "Gender"
  ) +
  theme_minimal()




#both gender and phase in the same PCA

pca_data <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  gender = factor(meta$sex),
  phase = factor(meta$phase)
)

ggplot(pca_data, aes(
  x = PC1,
  y = PC2,
  color = gender,
  shape = phase
)) +
  geom_point(size = 4) +
  labs(
    title = "PCA of Gene Expression Data",
    x = paste0("PC1: ", round(percentVar[1], 2), "%"),
    y = paste0("PC2: ", round(percentVar[2], 2), "%"),
    color = "Gender",
    shape = "Phase"
  ) +
  theme_minimal()




#============================================
#edgeR DEG's
#============================================


group <- factor(meta$phase, levels = c("pre", "post"))
patient <- factor(meta$patient)

design <- model.matrix(~ patient + group)

# Fit paired model
y <- estimateDisp(ynormalized, design)

fit <- glmQLFit(y, design, robust = TRUE)

qlf <- glmQLFTest(fit, coef = "grouppost")


# Extract all results
results <- topTags(qlf, n = Inf)$table

results$Gene <- rownames(results)


# Top 20 genes by absolute logFC
top_genes_logFC <- results[
  order(abs(results$logFC), decreasing = TRUE),
]

# Top 20 genes by lowest FDR
top_genes_FDR <- results[
  order(results$FDR),
]


# Significantly differentially expressed genes
significant_genes <- results[
  results$FDR < 0.05,
]

results_ordered <- results[
  order(results$PValue, -abs(results$logFC)),
]


# Display results
head(top_genes_logFC, 20)

head(top_genes_FDR, 20)

significant_genes

results_ordered <- head(results_ordered, 20)

write.csv(
  head(results_ordered, 20),
  "results/results_ordered.csv",
  row.names = FALSE
)

#comparing results with limma

limma_results <- read.csv("results/limma_top20_genes.csv")

colnames(limma_results) <- c(
  "Gene",
  "logFC",
  "AveExpr",
  "t",
  "PValue",
  "adj.P.Val",
  "B"
)

common_genes <- merge(
  results_ordered,
  limma_results,
  by = "Gene",
  suffixes = c("_edgeR", "_limma")
)

write.csv(
  common_genes,
  "results/common_genes.csv",
  row.names = FALSE
)


#save all genes (for volacno plot)
write.csv(results, "results/edgeR_all_genes.csv",
          row.names = FALSE)

#volcano plot

ggplot(results, aes(
  x = logFC,
  y = -log10(FDR)
)) +
  geom_point(alpha = 0.6) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "red"
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    color = "blue"
  ) +
  labs(
    title = "Volcano Plot",
    x = "Log2 Fold Change",
    y = "-Log10 FDR"
  ) +
  theme_minimal()
