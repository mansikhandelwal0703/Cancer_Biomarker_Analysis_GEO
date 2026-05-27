# Cancer Biomarker Discovery Project

# Load Libraries

library(limma)
library(pheatmap)

# Load Dataset

data <- read.table(
  "data/GSE15852.txt",
  header = TRUE,
  sep = "\t",
  comment.char = "!",
  fill = TRUE
)

# Set rownames

rownames(data) <- data$ID_REF

# Remove ID_REF column

data <- data[, -1]

# Convert to matrix

counts <- as.matrix(data)

# Load Metadata

sample_info <- read.csv("data/metadata.csv")

# Group Information

group <- factor(sample_info$condition)

# Design Matrix

design <- model.matrix(~group)

# Differential Expression Analysis

fit <- lmFit(counts, design)

fit <- eBayes(fit)

# Top Differential Genes

deg_results <- topTable(
  fit,
  coef = 2,
  number = 20
)

# Significant Genes

sig_genes <- deg_results[
  deg_results$P.Value < 0.05,
]

# Volcano Plot

png("figures/volcano_plot.png")

volcanoplot(fit, coef = 2)

dev.off()

# Heatmap

top_genes <- rownames(sig_genes)[1:20]

heatmap_data <- counts[top_genes, ]

png("figures/heatmap.png")

pheatmap(heatmap_data)

dev.off()

# PCA Plot

pca_data <- prcomp(t(counts))

png("figures/pca_plot.png")

plot(
  pca_data$x[,1],
  pca_data$x[,2],
  col = as.numeric(group),
  pch = 19,
  xlab = "PC1",
  ylab = "PC2",
  main = "PCA Plot"
)

dev.off()

# Save Results

write.csv(
  sig_genes,
  "results/significant_genes.csv"
)
