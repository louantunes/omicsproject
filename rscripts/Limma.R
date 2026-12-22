library(edgeR)
library(limma)
library(readxl)
library(ggplot2)

# Load normalized data and metadata
y <- readRDS("data/filtered_data/normalized_data.rds")

meta <- read_excel(
  "data/filtered_data/filtered_metadata.xlsx"
)

# Match metadata to count matrix
stopifnot(
  !anyDuplicated(meta$sample),
  all(colnames(y) %in% meta$sample)
)

meta <- meta[match(colnames(y), meta$sample), ]

# Define factors
meta$patient <- factor(meta$patient)
meta$phase <- factor(meta$phase, levels = c("pre", "post"))

# Paired experimental design
design <- model.matrix(~ patient + phase, data = meta)

# Check design
colnames(design)

# Check whether the model is full rank
qr(design)$rank == ncol(design)

#VOOM
# Voom transformation
v <- voom(y, design, plot = TRUE)

# Fit linear model
fit <- lmFit(v, design)

# Empirical Bayes moderation
fit <- eBayes(fit)

# Extract all results: post vs pre
results <- topTable(
  fit,
  coef = "phasepost",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

head(results)

# Significant genes after FDR correction
significant <- subset(results, adj.P.Val < 0.05)

# Number of significant genes
nrow(significant)

# Lowest FDR
min(results$adj.P.Val)

# Number of genes with nominal p-value < 0.05
sum(results$P.Value < 0.05)

# Order genes by p-value and absolute logFC
results_ordered <- results[
  order(results$P.Value, -abs(results$logFC)),
]

# Select the top 20 from the ordered results
top20 <- head(results_ordered, 20)

View(top20)

# Save only the top 20 ordered genes
write.csv(top20, "results/limma_top20_genes.csv")

#save all genes
write.csv(results, "results/limma_all_genes.csv")

colnames(results)
