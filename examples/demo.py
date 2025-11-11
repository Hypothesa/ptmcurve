"""
Demo script to show phospho-velocity functionality with synthetic data.
"""

import pandas as pd
import numpy as np
import tempfile
import os
import phospho_velocity as pv

# Create synthetic MaxQuant Phospho (STY)Sites.txt data
print("Creating synthetic MaxQuant phosphoproteomics data...")
synthetic_data = {
    'Protein': ['MAPK1', 'MAPK3', 'AKT1', 'GSK3B', 'EGFR', 'TP53', 'RAF1', 'MTOR'],
    'Gene names': ['MAPK1', 'MAPK3', 'AKT1', 'GSK3B', 'EGFR', 'TP53', 'RAF1', 'MTOR'],
    'Protein names': [
        'Mitogen-activated protein kinase 1',
        'Mitogen-activated protein kinase 3',
        'RAC-alpha serine/threonine-protein kinase',
        'Glycogen synthase kinase-3 beta',
        'Epidermal growth factor receptor',
        'Tumor protein p53',
        'RAF proto-oncogene serine/threonine-protein kinase',
        'Serine/threonine-protein kinase mTOR',
    ],
    'Amino acid': ['T', 'Y', 'S', 'S', 'Y', 'S', 'S', 'S'],
    'Position': [185, 204, 473, 9, 1068, 15, 259, 2448],
    'Sequence window': [
        '___HTGFLTEY___',
        '___ADPEHDHT___',
        '___KRPHFPQS___',
        '___RSGEPNVS___',
        '___EYVRAKLTA___',
        '___MEEPQSDP___',
        '___VQHPWFKS___',
        '___SSEMNTST___',
    ],
    'Localization prob': [1.0, 0.999, 0.995, 1.0, 0.998, 0.992, 1.0, 0.997],
    'Score': [120.5, 115.3, 108.7, 125.8, 130.2, 95.4, 118.9, 110.6],
    'PEP': [0.001, 0.002, 0.005, 0.001, 0.001, 0.008, 0.002, 0.003],
    'Charge': [2, 2, 2, 2, 2, 2, 2, 2],
    # Intensity columns for 3 control and 3 treatment samples
    'Intensity Control_1': [15000, 22000, 18000, 12000, 25000, 8000, 14000, 19000],
    'Intensity Control_2': [16000, 23000, 17500, 11500, 26000, 7500, 14500, 20000],
    'Intensity Control_3': [14500, 21000, 18500, 12500, 24000, 8500, 13500, 18500],
    'Intensity Treatment_1': [28000, 19000, 32000, 20000, 21000, 15000, 22000, 28000],
    'Intensity Treatment_2': [30000, 18000, 35000, 22000, 20000, 16000, 24000, 30000],
    'Intensity Treatment_3': [27000, 20000, 31000, 19000, 22000, 14500, 21000, 27000],
    'Reverse': ['', '', '', '', '', '', '', ''],
    'Potential contaminant': ['', '', '', '', '', '', '', ''],
}

df = pd.DataFrame(synthetic_data)

# Save to temporary file
with tempfile.NamedTemporaryFile(mode='w', suffix='.txt', delete=False) as f:
    df.to_csv(f, sep='\t', index=False)
    temp_file = f.name

print(f"Saved synthetic data to: {temp_file}\n")

# Load data using phospho-velocity
print("=" * 70)
print("Loading data with phospho-velocity...")
print("=" * 70)
adata = pv.read_phospho_sty_sites(temp_file)

print("\n" + "=" * 70)
print("AnnData Object Summary")
print("=" * 70)
print(f"Shape: {adata.shape[0]} samples × {adata.shape[1]} phosphosites")
print(f"Sample names: {list(adata.obs.index)}")
print(f"Available layers: {list(adata.layers.keys())}")
print(f"Phosphosite ID example: {adata.var.index[0]}")

print("\n" + "=" * 70)
print("Phosphosite Metadata (first 5 sites)")
print("=" * 70)
print(adata.var[['Protein', 'Gene names', 'Amino acid', 'Position', 'Localization prob']].head())

print("\n" + "=" * 70)
print("Sample Metadata")
print("=" * 70)
print(adata.obs)

print("\n" + "=" * 70)
print("Intensity Matrix (X - log2 transformed)")
print("=" * 70)
print("Shape:", adata.X.shape)
print("First 3 samples, first 4 phosphosites:")
print(adata.X[:3, :4])

print("\n" + "=" * 70)
print("Raw Intensity Layer")
print("=" * 70)
print("First 3 samples, first 4 phosphosites:")
print(adata.layers['raw'][:3, :4])

print("\n" + "=" * 70)
print("Integration with Scanpy")
print("=" * 70)
import scanpy as sc

# Add condition metadata
adata.obs['condition'] = ['Control'] * 3 + ['Treatment'] * 3
print("Added condition metadata:")
print(adata.obs)

# Basic filtering
print("\nFiltering phosphosites present in at least 3 samples...")
sc.pp.filter_genes(adata, min_cells=3)
print(f"Shape after filtering: {adata.shape}")

# Compute basic statistics
print("\nComputing means per condition...")
control_mean = adata[adata.obs['condition'] == 'Control'].X.mean(axis=0)
treatment_mean = adata[adata.obs['condition'] == 'Treatment'].X.mean(axis=0)

print(f"Control mean intensity (log2): {control_mean[:3]}")
print(f"Treatment mean intensity (log2): {treatment_mean[:3]}")

# Calculate fold changes
fold_changes = treatment_mean - control_mean
print(f"\nFold changes (log2): {fold_changes[:3]}")

# Find top regulated phosphosites
top_up = np.argsort(fold_changes)[-3:][::-1]
top_down = np.argsort(fold_changes)[:3]

print("\n" + "=" * 70)
print("Top Up-regulated Phosphosites")
print("=" * 70)
for idx in top_up:
    site = adata.var.index[idx]
    fc = fold_changes[idx]
    protein = adata.var.iloc[idx]['Protein']
    aa = adata.var.iloc[idx]['Amino acid']
    pos = adata.var.iloc[idx]['Position']
    print(f"{protein} {aa}{pos} ({site}): {fc:.2f} log2 FC")

print("\n" + "=" * 70)
print("Top Down-regulated Phosphosites")
print("=" * 70)
for idx in top_down:
    site = adata.var.index[idx]
    fc = fold_changes[idx]
    protein = adata.var.iloc[idx]['Protein']
    aa = adata.var.iloc[idx]['Amino acid']
    pos = adata.var.iloc[idx]['Position']
    print(f"{protein} {aa}{pos} ({site}): {fc:.2f} log2 FC")

print("\n" + "=" * 70)
print("Demo completed successfully!")
print("=" * 70)

# Cleanup
os.unlink(temp_file)
