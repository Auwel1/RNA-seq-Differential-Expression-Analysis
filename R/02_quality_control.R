library(ggplot2)

#Count summary 

sample_summary <- data.frame(
  sample = colnames(counts),
  library_size = colSums(counts),
  detected_genes = colSums(counts > 0),
  median_count = apply(counts, 2, median),
  abs_count = colMeans(counts == 0)
)

sample_summary 

#VST + PCA 

library(DESeq2)
metadata$dex <- relevel(factor(metadata$dex), ref = "untrt")
metadata$cell <- factor(metadata$cell)
dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts)),
  colData = metadata,
  design = ~ cell + dex
)
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]
vsd <- vst(dds, blind = FALSE)
pca_data <- plotPCA(
  vsd,
  intgroup = c("dex", "cell"),
  returnData = TRUE
) 
percentVar <- round(100 * attr(pca_data, "percentVar"))
p <- ggplot(pca_data, aes(PC1, PC2, color = dex, shape = cell)) +
  geom_point(size = 3.5) +
  xlab(paste0("PC1: ", percentVar[1], "%")) +
  ylab(paste0("PC2: ", percentVar[2], "%")) +
  theme_classic()
ggsave("results/figures/pca_plot.png", p, width = 8, height = 6)