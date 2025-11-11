"""
Example usage of phospho-velocity for analyzing MaxQuant phosphoproteomics data.

This script demonstrates how to:
1. Load MaxQuant Phospho (STY)Sites.txt into AnnData format
2. Perform basic quality control and filtering
3. Integrate with Scanpy for downstream analysis
4. Prepare data for scVelo-based velocity analysis
"""

import phospho_velocity as pv
import scanpy as sc
import numpy as np
import pandas as pd

# Example 1: Basic usage
# ----------------------
# Load MaxQuant phosphoproteomics data into AnnData format
# Replace with your actual file path
# adata = pv.read_phospho_sty_sites('path/to/Phospho (STY)Sites.txt')

# For demonstration, we'll show the expected workflow
print("Example 1: Basic Loading")
print("=" * 50)
print("""
# Load the data
adata = pv.read_phospho_sty_sites('Phospho (STY)Sites.txt')

# Check the structure
print(f"Shape: {adata.shape}")  # (n_samples, n_phosphosites)
print(f"Samples: {adata.obs.index.tolist()}")
print(f"Available layers: {list(adata.layers.keys())}")

# Access different data representations
raw_intensities = adata.layers['raw']      # Raw intensity values
log2_intensities = adata.layers['log2']    # Log2-transformed values
X_matrix = adata.X                         # Main matrix (log2 by default)

# View phosphosite metadata
print(adata.var.head())
""")

# Example 2: Custom filtering
# ----------------------------
print("\n\nExample 2: Custom Filtering")
print("=" * 50)
print("""
# Only keep phosphosites detected in at least 5 samples
adata = pv.read_phospho_sty_sites(
    'Phospho (STY)Sites.txt',
    min_valid_values=5,
    log2_transform=True,
    filter_reverse=True,
    filter_potential_contaminant=True
)

# Specify specific samples
adata = pv.read_phospho_sty_sites(
    'Phospho (STY)Sites.txt',
    intensity_columns=[
        'Intensity Control_1',
        'Intensity Control_2',
        'Intensity Treatment_1',
        'Intensity Treatment_2',
    ]
)
""")

# Example 3: Integration with Scanpy
# -----------------------------------
print("\n\nExample 3: Scanpy Integration")
print("=" * 50)
print("""
import scanpy as sc

# Load data
adata = pv.read_phospho_sty_sites('Phospho (STY)Sites.txt')

# Add experimental conditions to obs
adata.obs['condition'] = ['Control', 'Control', 'Treatment', 'Treatment']

# Basic QC and filtering
sc.pp.filter_genes(adata, min_cells=3)  # Keep phosphosites in >= 3 samples

# Normalize and scale (optional, depends on your analysis)
# Note: Data is already log2-transformed
sc.pp.scale(adata, max_value=10)

# PCA for dimensionality reduction
sc.tl.pca(adata, svd_solver='arpack')

# Compute neighborhood graph
sc.pp.neighbors(adata, n_neighbors=10, n_pcs=10)

# UMAP visualization
sc.tl.umap(adata)

# Clustering
sc.tl.leiden(adata, resolution=0.5)

# Visualization
sc.pl.umap(adata, color=['condition', 'leiden'])

# Differential phosphorylation analysis
sc.tl.rank_genes_groups(adata, 'condition', method='t-test')
sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False)

# Get top differentially phosphorylated sites
result = adata.uns['rank_genes_groups']
groups = result['names'].dtype.names
top_sites = pd.DataFrame({
    group + '_' + key: result[key][group]
    for group in groups for key in ['names', 'pvals', 'logfoldchanges']
})
print(top_sites.head(20))
""")

# Example 4: Preparing for scVelo-style velocity analysis
# --------------------------------------------------------
print("\n\nExample 4: Velocity Analysis Setup")
print("=" * 50)
print("""
# Load data with both raw and log2 layers
adata = pv.read_phospho_sty_sites('Phospho (STY)Sites.txt', log2_transform=True)

# For time-series phosphoproteomics, you can set up temporal information
# Assuming samples are ordered by time
adata.obs['timepoint'] = [0, 0, 1, 1, 2, 2]  # hours or appropriate unit

# For dynamic modeling similar to scVelo:
# - Use 'raw' layer as "unspliced" analog (immediate phosphorylation state)
# - Use 'log2' layer as "spliced" analog (processed/stable state)
# - Or implement custom kinetic models for phosphorylation dynamics

# scVelo workflow (adapt for phosphoproteomics dynamics):
# import scvelo as scv
# scv.pp.filter_and_normalize(adata)
# scv.pp.moments(adata, n_pcs=30, n_neighbors=30)
# scv.tl.velocity(adata)
# scv.tl.velocity_graph(adata)
# scv.pl.velocity_embedding_stream(adata, basis='umap')

# Note: The exact application of velocity concepts to phosphoproteomics
# depends on your experimental design and biological question
""")

# Example 5: Accessing and exporting data
# ----------------------------------------
print("\n\nExample 5: Data Access and Export")
print("=" * 50)
print("""
# Access phosphosite information
phosphosites = adata.var[['Protein', 'Amino acid', 'Position', 'Gene names']]
print(phosphosites)

# Get intensity values for specific phosphosites
site_of_interest = 'PROT1_S10'
intensities = adata[:, site_of_interest].X.flatten()
print(f"Intensities for {site_of_interest}: {intensities}")

# Export to other formats
# CSV
intensity_matrix = pd.DataFrame(
    adata.X,
    index=adata.obs.index,
    columns=adata.var.index
)
intensity_matrix.to_csv('phosphosite_intensities.csv')

# Excel
with pd.ExcelWriter('phosphoproteomics_analysis.xlsx') as writer:
    intensity_matrix.to_excel(writer, sheet_name='Intensities')
    adata.obs.to_excel(writer, sheet_name='Samples')
    adata.var.to_excel(writer, sheet_name='Phosphosites')

# Save AnnData object for later use
adata.write_h5ad('phosphoproteomics.h5ad')

# Load it back
# adata = sc.read_h5ad('phosphoproteomics.h5ad')
""")

print("\n\n" + "=" * 50)
print("For more information, visit:")
print("https://github.com/bibymaths/phospho-velocity")
print("=" * 50)
