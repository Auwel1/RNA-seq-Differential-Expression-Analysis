
# ==========================================
# RNA-seq Analysis - Airway Dataset
# Step 1: Data Import
# ==========================================

# Load libraries
library(airway)
library(SummarizedExperiment)
library(DESeq2)

# Create directories if necessary
dir.create("data/processed",
           recursive = TRUE,
           showWarnings = FALSE)

# Load dataset
data("airway")

# Inspect dataset
print(airway)

# Extract raw count matrix
counts <- assay(airway)

# Extract sample metadata
metadata <- as.data.frame(colData(airway))

# Basic dataset information
cat("Number of genes:", nrow(counts), "\n")
cat("Number of samples:", ncol(counts), "\n")

cat("\nExperimental conditions:\n")
print(table(metadata$dex))

cat("\nCell lines:\n")
print(table(metadata$cell))

# Check sample names
print(colnames(counts))
print(rownames(metadata))

# Check correspondence between counts and metadata
stopifnot(
  identical(colnames(counts), rownames(metadata))
)

# Check count values
stopifnot(
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == round(counts))
)

# Export data for Python analysis
write.csv(
  counts,
  "data/processed/counts.csv"
)

write.csv(
  metadata,
  "data/processed/metadata.csv"
)

cat("\nData successfully imported and exported!\n")
