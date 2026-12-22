library(ggplot2)
library(patchwork)

#============================================
# LOAD DEA RESULTS
#============================================

limma <- read.csv(
  "results/limma_all_genes.csv",
  row.names = 1
)

edgeR <- read.csv(
  "results/edgeR_all_genes.csv"
)

common <- read.csv(
  "results/common_genes.csv"
)

# Add gene IDs to limma results
limma$Gene <- rownames(limma)

# Identify the 17 overlapping genes
limma$Shared <- limma$Gene %in% common$Gene
edgeR$Shared <- edgeR$Gene %in% common$Gene

# Standardize column names
limma$FDR <- limma$adj.P.Val
edgeR$P.Value <- edgeR$PValue

sum(limma$Shared)
sum(edgeR$Shared)
#============================================
# VOLCANO PLOTS
#============================================

# Use the same axis limits for both methods
xmax <- max(abs(c(limma$logFC, edgeR$logFC)))

ymax <- max(
  -log10(c(limma$P.Value, edgeR$P.Value)),
  na.rm = TRUE
)

# Function for volcano plots
make_volcano <- function(data, title) {
  
  ggplot(data, aes(x = logFC, y = -log10(P.Value))) +
    geom_point(
      color = "grey70",
      alpha = 0.6,
      size = 1.2
    ) +
    geom_point(
      data = subset(data, Shared),
      color = "darkorange",
      size = 2.5
    ) +
    geom_hline(
      yintercept = -log10(0.05),
      linetype = "dashed"
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed"
    ) +
    coord_cartesian(
      xlim = c(-xmax, xmax),
      ylim = c(0, ymax)
    ) +
    theme_classic() +
    labs(
      title = title,
      x = "Log2 fold change",
      y = "-log10(raw p-value)"
    )
}

volcano_limma <- make_volcano(limma, "limma-voom")

volcano_edgeR <- make_volcano(edgeR, "edgeR")


#============================================
# LOGFC CONCORDANCE
#============================================

# Match genes between the two methods
comparison <- merge(
  limma[, c("Gene", "logFC")],
  edgeR[, c("Gene", "logFC")],
  by = "Gene",
  suffixes = c("_limma", "_edgeR")
)

comparison$Shared <- comparison$Gene %in% common$Gene

# Calculate Pearson correlation
r <- cor(
  comparison$logFC_limma,
  comparison$logFC_edgeR,
  method = "pearson"
)

print(r)

# Concordance scatter plot
concordance <- ggplot(
  comparison,
  aes(x = logFC_limma, y = logFC_edgeR)
) +
  geom_point(
    color = "grey70",
    alpha = 0.5,
    size = 1.2
  ) +
  geom_point(
    data = subset(comparison, Shared),
    color = "darkorange",
    size = 2.5
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed"
  ) +
  geom_hline(yintercept = 0, color = "grey85") +
  geom_vline(xintercept = 0, color = "grey85") +
  coord_equal(
    xlim = c(-xmax, xmax),
    ylim = c(-xmax, xmax)
  ) +
  theme_classic() +
  labs(
    title = "Fold change concordance",
    subtitle = paste("Pearson r =", round(r, 3)),
    x = "limma-voom log2FC",
    y = "edgeR log2FC"
  )

#============================================
# COMBINE ALL THREE PLOTS
#============================================

# Improve plot formatting
plot_theme <- theme(
  plot.title = element_text(size = 12, face = "bold"),
  plot.subtitle = element_text(size = 10),
  axis.title = element_text(size = 10),
  axis.text = element_text(size = 9),
  plot.margin = margin(10, 10, 10, 10)
)

volcano_limma <- volcano_limma + plot_theme
volcano_edgeR <- volcano_edgeR + plot_theme
concordance <- concordance + plot_theme

# Combine plots with independent panel widths
DEA_figure <- wrap_plots(
  volcano_limma,
  volcano_edgeR,
  concordance,
  ncol = 3,
  widths = c(1, 1, 1)
) +
  plot_annotation(
    tag_levels = "A",
    caption = "Orange: shared top-ranked genes."
  )

print(DEA_figure)

# Save high-resolution figure
ggsave(
  "results/DEA_comparison.png",
  plot = DEA_figure,
  width = 12,
  height = 4.5,
  dpi = 300
)

#============================================
# SAVE FIGURE
#============================================

ggsave(
  "results/DEA_comparison.png",
  plot = DEA_figure,
  width = 10,
  height = 8,
  dpi = 300
)

nrow(limma)
nrow(edgeR)
nrow(common)

is.numeric(limma$P.Value)
is.numeric(edgeR$PValue)