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


install.packages("patchwork")
#=========================================
# EXTENDED PCA ANALYSIS (PC1-PC4)
#=========================================

library(patchwork)

# Match metadata to PCA sample order
stopifnot(
  !anyDuplicated(meta$sample),
  all(rownames(pca$x) %in% meta$sample)
)

pca_meta <- meta[match(rownames(pca$x), meta$sample), ]

# Create data frame with the first four PCs
pca_extended <- data.frame(
  pca$x[, 1:4],
  sex = factor(pca_meta$sex),
  phase = factor(pca_meta$phase, levels = c("pre", "post")),
  batch = factor(pca_meta$batch),
  patient = factor(pca_meta$patient)
)

# All possible combinations of PC1-PC4
pc_pairs <- combn(1:4, 2, simplify = FALSE)

# Function to create combined PCA plots
plot_pca_panel <- function(variable, connect = FALSE) {
  
  plots <- lapply(pc_pairs, function(pair) {
    
    x_pc <- paste0("PC", pair[1])
    y_pc <- paste0("PC", pair[2])
    
    p <- ggplot(
      pca_extended,
      aes(x = .data[[x_pc]], y = .data[[y_pc]])
    )
    
    # Connect samples from the same patient
    if (connect) {
      p <- p +
        geom_line(
          aes(group = patient),
          color = "grey60",
          linewidth = 0.5,
          alpha = 0.7
        )
    }
    
    p +
      geom_point(
        aes(color = .data[[variable]]),
        size = 3
      ) +
      labs(
        x = paste0(x_pc, " (", round(percentVar[pair[1]], 1), "%)"),
        y = paste0(y_pc, " (", round(percentVar[pair[2]], 1), "%)"),
        color = tools::toTitleCase(variable)
      ) +
      theme_classic()
  })
  
  wrap_plots(plots, ncol = 3, guides = "collect") +
    plot_annotation(
      title = paste("PCA by", tools::toTitleCase(variable))
    ) &
    theme(legend.position = "bottom")
}

# PCA by sex
pca_sex <- plot_pca_panel("sex", connect = TRUE)
print(pca_sex)

# PCA by phase
pca_phase <- plot_pca_panel("phase", connect = FALSE)
print(pca_phase)

# PCA by batch
pca_batch <- plot_pca_panel("batch", connect = TRUE)
print(pca_batch)

