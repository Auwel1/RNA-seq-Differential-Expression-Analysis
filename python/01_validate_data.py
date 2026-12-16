import pandas as pd
import numpy as np
from pathlib import Path

# File paths
counts_path = Path("data/processed/counts.csv")
metadata_path = Path("data/processed/metadata.csv")

# Check files
assert counts_path.exists(), "Count matrix not found"
assert metadata_path.exists(), "Metadata not found"

# Load data
counts = pd.read_csv(counts_path, index_col=0)
metadata = pd.read_csv(metadata_path, index_col=0)

# Dataset dimensions
print("Count matrix:", counts.shape)
print("Metadata:", metadata.shape)

# Validate count matrix
assert counts.index.is_unique, "Duplicated gene identifiers"
assert counts.columns.is_unique, "Duplicated sample identifiers"

assert counts.notna().all().all(), "Missing values detected"
assert np.isfinite(counts.to_numpy()).all(), "Non-finite values detected"

assert (counts >= 0).all().all(), "Negative counts detected"

assert np.allclose(
    counts.to_numpy(),
    np.round(counts.to_numpy())
), "Non-integer counts detected"

# Validate metadata
assert metadata.index.is_unique, "Duplicated samples in metadata"

assert set(counts.columns) == set(metadata.index), \
    "Sample identifiers do not match"

assert {"dex", "cell"}.issubset(metadata.columns), \
    "Required metadata columns are missing"

print("\nExperimental groups:")
print(metadata["dex"].value_counts())

print("\nCell lines:")
print(metadata["cell"].value_counts())

print("\nAll data integrity checks passed!")
