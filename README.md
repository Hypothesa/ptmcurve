# phospho-velocity

Convert MaxQuant LC–MS/MS phosphoproteomics output into an AnnData-compatible format for downstream analysis with Scanpy and scVelo.

## Overview

`phospho-velocity` builds AnnData-compatible datasets from MaxQuant phosphoproteomics output (`Phospho (STY)Sites.txt`). It extracts phosphosite metadata and per-sample intensities to construct structured objects with:

- **`adata.X`**: Main intensity matrix (log2-transformed by default)
- **`adata.obs`**: Sample metadata (one row per sample)
- **`adata.var`**: Phosphosite metadata (protein, position, amino acid, localization probability, etc.)
- **`adata.layers`**: Multiple data representations (raw intensities, log2-transformed)

This enables Scanpy-style analysis workflows and scVelo-based dynamic recovery of phosphorylation velocity for systems-level modeling.

## Installation

```bash
pip install phospho-velocity
```

For development:

```bash
git clone https://github.com/bibymaths/phospho-velocity.git
cd phospho-velocity
pip install -e .
```

## Quick Start

```python
import phospho_velocity as pv

# Load MaxQuant phosphoproteomics data
adata = pv.read_phospho_sty_sites('Phospho (STY)Sites.txt')

# Inspect the data
print(adata)
# AnnData object with n_obs × n_vars
#     obs: 'sample_name'
#     var: 'Protein', 'Gene names', 'Position', 'Amino acid', ...
#     layers: 'raw', 'log2'

# Access data
raw_intensities = adata.layers['raw']      # Raw intensities
log2_intensities = adata.layers['log2']    # Log2-transformed
phosphosite_info = adata.var               # Phosphosite metadata
sample_info = adata.obs                    # Sample metadata
```

## Features

### Data Import and Preprocessing

- **Automatic intensity column detection**: Identifies `Intensity` columns from MaxQuant output
- **Flexible filtering**:
  - Remove reverse hits (decoy database matches)
  - Remove potential contaminants
  - Filter by minimum valid values per phosphosite
- **Multiple data layers**: Stores both raw and log2-transformed intensities
- **Comprehensive metadata**: Extracts protein, gene, position, localization probability, and more

### Integration with Scanpy

```python
import scanpy as sc
import phospho_velocity as pv

# Load data
adata = pv.read_phospho_sty_sites('Phospho (STY)Sites.txt')

# Add experimental metadata
adata.obs['condition'] = ['Control', 'Control', 'Treatment', 'Treatment']

# Standard Scanpy workflow
sc.pp.filter_genes(adata, min_cells=3)
sc.pp.scale(adata)
sc.tl.pca(adata)
sc.pp.neighbors(adata)
sc.tl.umap(adata)
sc.tl.leiden(adata)

# Differential analysis
sc.tl.rank_genes_groups(adata, 'condition', method='t-test')
sc.pl.rank_genes_groups(adata, n_genes=20)
```

### scVelo-Compatible for Velocity Analysis

For time-series phosphoproteomics experiments, the dual-layer structure (raw/log2) can be adapted for dynamic modeling similar to RNA velocity:

```python
# Set up temporal information
adata.obs['timepoint'] = [0, 0, 1, 1, 2, 2]

# The raw and log2 layers can represent different phosphorylation states
# enabling kinetic modeling of phosphorylation dynamics
```

## API Reference

### `read_phospho_sty_sites()`

```python
read_phospho_sty_sites(
    filepath: str,
    intensity_columns: Optional[List[str]] = None,
    log2_transform: bool = True,
    min_valid_values: int = 1,
    filter_reverse: bool = True,
    filter_potential_contaminant: bool = True,
) -> AnnData
```

**Parameters:**

- **`filepath`** (str): Path to MaxQuant `Phospho (STY)Sites.txt` file
- **`intensity_columns`** (list, optional): Specific intensity columns to extract. Auto-detected if not provided.
- **`log2_transform`** (bool, default=True): Whether to log2-transform intensities
- **`min_valid_values`** (int, default=1): Minimum non-zero values required per phosphosite
- **`filter_reverse`** (bool, default=True): Remove reverse hits
- **`filter_potential_contaminant`** (bool, default=True): Remove contaminants

**Returns:**

- **`AnnData`**: Object with intensity matrix, sample metadata, phosphosite metadata, and layers

## Examples

See [`examples/example_usage.py`](examples/example_usage.py) for detailed usage examples including:

- Basic data loading and inspection
- Custom filtering options
- Integration with Scanpy for analysis
- Preparing data for velocity analysis
- Data export and visualization

## Use Cases

1. **Differential phosphorylation analysis**: Compare phosphosite abundance between conditions
2. **Temporal dynamics**: Model phosphorylation changes over time
3. **Systems-level modeling**: Integrate with signaling pathway databases
4. **Velocity inference**: Apply scVelo-inspired methods to phosphoproteomics
5. **Quality control**: Assess data quality and reproducibility

## Requirements

- Python ≥ 3.8
- anndata ≥ 0.8.0
- pandas ≥ 1.3.0
- numpy ≥ 1.20.0
- scanpy ≥ 1.9.0

## Contributing

Contributions are welcome! Please feel free to submit issues or pull requests.

## License

BSD 3-Clause License. See [LICENSE](LICENSE) for details.

## Citation

If you use `phospho-velocity` in your research, please cite:

```
[Citation information to be added]
```

## Acknowledgments

Built on the excellent tools:
- [AnnData](https://anndata.readthedocs.io/)
- [Scanpy](https://scanpy.readthedocs.io/)
- [scVelo](https://scvelo.readthedocs.io/)
