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

