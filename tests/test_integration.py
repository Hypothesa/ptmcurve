"""
Integration tests for phospho-velocity with Scanpy.
"""

import pytest
import pandas as pd
import numpy as np
import tempfile
import os

from phospho_velocity import read_phospho_sty_sites


@pytest.fixture
def comprehensive_phospho_data():
    """Create a comprehensive Phospho (STY)Sites.txt dataset for integration testing."""
    np.random.seed(42)
    n_sites = 50
    n_control = 4
    n_treatment = 4
    
    data = {
        'Protein': [f'PROT{i}' for i in range(n_sites)],
        'Gene names': [f'GENE{i}' for i in range(n_sites)],
        'Amino acid': np.random.choice(['S', 'T', 'Y'], n_sites),
        'Position': np.random.randint(1, 1000, n_sites),
        'Localization prob': np.random.uniform(0.95, 1.0, n_sites),
        'Score': np.random.uniform(80, 150, n_sites),
        'PEP': np.random.uniform(0.001, 0.01, n_sites),
        'Reverse': [''] * n_sites,
        'Potential contaminant': [''] * n_sites,
    }
    
    # Add intensity columns with biological variation
    for i in range(n_control):
        # Control samples - baseline expression
        intensities = np.random.lognormal(10, 0.5, n_sites)
        # Add some zeros (missing values)
        intensities[np.random.random(n_sites) < 0.1] = 0
        data[f'Intensity Control_{i+1}'] = intensities
    
    for i in range(n_treatment):
        # Treatment samples - some sites upregulated, some downregulated
        intensities = np.random.lognormal(10, 0.5, n_sites)
        # Simulate differential phosphorylation
        upregulated = np.random.random(n_sites) < 0.2
        downregulated = np.random.random(n_sites) < 0.2
        intensities[upregulated] *= 2.5
        intensities[downregulated] *= 0.4
        # Add some zeros
        intensities[np.random.random(n_sites) < 0.1] = 0
        data[f'Intensity Treatment_{i+1}'] = intensities
    
    return pd.DataFrame(data)


@pytest.fixture
def comprehensive_file(comprehensive_phospho_data):
    """Create a temporary file with comprehensive data."""
    with tempfile.NamedTemporaryFile(mode='w', suffix='.txt', delete=False) as f:
        comprehensive_phospho_data.to_csv(f, sep='\t', index=False)
        filepath = f.name
    yield filepath
    os.unlink(filepath)


def test_full_workflow(comprehensive_file):
    """Test complete workflow from loading to analysis."""
    # Load data
    adata = read_phospho_sty_sites(comprehensive_file, min_valid_values=3)
    
    # Check basic structure
    assert adata.shape[0] == 8  # 4 control + 4 treatment
    assert adata.shape[1] > 0  # Should have some phosphosites
    
    # Check layers
    assert 'raw' in adata.layers
    assert 'log2' in adata.layers
    
    # Add experimental design
    adata.obs['condition'] = ['Control'] * 4 + ['Treatment'] * 4
    adata.obs['replicate'] = [1, 2, 3, 4, 1, 2, 3, 4]
    
    # Check that metadata was added correctly
    assert 'condition' in adata.obs.columns
    assert 'replicate' in adata.obs.columns
    assert len(adata.obs['condition'].unique()) == 2
    
    # Test basic computations
    control_mask = adata.obs['condition'] == 'Control'
    treatment_mask = adata.obs['condition'] == 'Treatment'
    
    control_mean = adata[control_mask].X.mean(axis=0)
    treatment_mean = adata[treatment_mask].X.mean(axis=0)
    
    # Check that means are different (should have differential sites)
    assert not np.allclose(control_mean, treatment_mean, rtol=0.1)


def test_scanpy_integration(comprehensive_file):
    """Test integration with Scanpy functions."""
    import scanpy as sc
    
    # Load data
    adata = read_phospho_sty_sites(comprehensive_file, min_valid_values=2)
    
    # Add condition
    adata.obs['condition'] = ['Control'] * 4 + ['Treatment'] * 4
    
    # Filter
    initial_shape = adata.shape
    sc.pp.filter_genes(adata, min_cells=3)
    
    # Should have filtered some phosphosites
    assert adata.shape[1] <= initial_shape[1]
    
    # Normalization and scaling should work
    # Note: Data is already log2-transformed
    try:
        sc.pp.scale(adata, max_value=10)
        assert True  # If no error, scaling worked
    except Exception as e:
        pytest.fail(f"Scanpy scaling failed: {e}")


def test_data_export(comprehensive_file):
    """Test exporting data to various formats."""
    adata = read_phospho_sty_sites(comprehensive_file)
    
    # Test saving as h5ad
    with tempfile.NamedTemporaryFile(suffix='.h5ad', delete=False) as f:
        h5ad_path = f.name
    
    try:
        adata.write_h5ad(h5ad_path)
        assert os.path.exists(h5ad_path)
        
        # Test loading back
        import scanpy as sc
        adata_loaded = sc.read_h5ad(h5ad_path)
        
        # Check that data is preserved
        assert adata_loaded.shape == adata.shape
        assert list(adata_loaded.obs.index) == list(adata.obs.index)
        assert list(adata_loaded.var.index) == list(adata.var.index)
        assert np.allclose(adata_loaded.X, adata.X)
    finally:
        if os.path.exists(h5ad_path):
            os.unlink(h5ad_path)


def test_metadata_richness(comprehensive_file):
    """Test that all metadata is properly extracted and stored."""
    adata = read_phospho_sty_sites(comprehensive_file)
    
    # Check var metadata
    expected_var_cols = ['Protein', 'Gene names', 'Amino acid', 'Position', 
                         'Localization prob', 'Score', 'PEP', 'phosphosite_id']
    for col in expected_var_cols:
        assert col in adata.var.columns, f"Missing var column: {col}"
    
    # Check obs metadata
    assert 'sample_name' in adata.obs.columns
    
    # Check uns metadata
    assert 'phospho_velocity' in adata.uns
    metadata = adata.uns['phospho_velocity']
    assert 'n_samples' in metadata
    assert 'n_phosphosites' in metadata
    assert 'log2_transformed' in metadata


def test_missing_value_handling(comprehensive_file):
    """Test that missing values (zeros) are handled correctly."""
    adata = read_phospho_sty_sites(comprehensive_file, min_valid_values=1)
    
    # Check that zeros in raw data are converted to 0 in raw layer
    raw_layer = adata.layers['raw']
    assert np.all(raw_layer >= 0), "Raw intensities should be non-negative"
    
    # Check that log2 transformation handles zeros properly
    log2_layer = adata.layers['log2']
    # log2(0+1) = 0, so there should be zeros in log2 layer
    assert np.all(np.isfinite(log2_layer)), "Log2 values should be finite"


def test_differential_analysis_workflow(comprehensive_file):
    """Test a typical differential phosphorylation analysis workflow."""
    import scanpy as sc
    
    # Load and prepare data
    adata = read_phospho_sty_sites(comprehensive_file, min_valid_values=3)
    adata.obs['condition'] = ['Control'] * 4 + ['Treatment'] * 4
    
    # Filter
    sc.pp.filter_genes(adata, min_cells=3)
    
    if adata.shape[1] < 2:
        pytest.skip("Not enough phosphosites for differential analysis")
    
    # Perform t-test
    sc.tl.rank_genes_groups(adata, 'condition', method='t-test')
    
    # Check that results are stored
    assert 'rank_genes_groups' in adata.uns
    result = adata.uns['rank_genes_groups']
    assert 'names' in result
    assert 'pvals' in result
    assert 'logfoldchanges' in result
    
    # Check that we can access results
    groups = result['names'].dtype.names
    assert len(groups) > 0
