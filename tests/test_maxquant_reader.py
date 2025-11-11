"""
Tests for MaxQuant phosphoproteomics data reader.
"""

import pytest
import pandas as pd
import numpy as np
import tempfile
import os
from pathlib import Path

from phospho_velocity import read_phospho_sty_sites


@pytest.fixture
def sample_phospho_data():
    """Create a sample Phospho (STY)Sites.txt file for testing."""
    data = {
        'Protein': ['PROT1', 'PROT2', 'PROT3', 'PROT4', 'PROT5'],
        'Gene names': ['GENE1', 'GENE2', 'GENE3', 'GENE4', 'GENE5'],
        'Amino acid': ['S', 'T', 'Y', 'S', 'T'],
        'Position': [10, 20, 30, 40, 50],
        'Sequence window': ['___AAASAAA___', '___BBBTBBB___', '___CCCYCCC___', 
                            '___DDDSAAA___', '___EEETBBB___'],
        'Localization prob': [1.0, 0.99, 0.98, 1.0, 0.97],
        'Score': [100, 95, 90, 98, 92],
        'PEP': [0.01, 0.02, 0.03, 0.01, 0.02],
        'Intensity Sample1': [1000, 2000, 0, 3000, 4000],
        'Intensity Sample2': [1100, 2200, 3300, 0, 4400],
        'Intensity Sample3': [1200, 0, 3600, 3900, 0],
        'Reverse': ['', '', '', '', ''],
        'Potential contaminant': ['', '', '', '', ''],
    }
    return pd.DataFrame(data)


@pytest.fixture
def sample_file(sample_phospho_data):
    """Create a temporary file with sample data."""
    with tempfile.NamedTemporaryFile(mode='w', suffix='.txt', delete=False) as f:
        sample_phospho_data.to_csv(f, sep='\t', index=False)
        filepath = f.name
    yield filepath
    os.unlink(filepath)


def test_read_basic(sample_file):
    """Test basic reading of phospho data."""
    adata = read_phospho_sty_sites(sample_file)
    
    # Check shape: 3 samples x 5 phosphosites
    assert adata.shape == (3, 5)
    
    # Check that obs contains sample names
    assert len(adata.obs) == 3
    assert 'sample_name' in adata.obs.columns
    
    # Check that var contains phosphosite metadata
    assert len(adata.var) == 5
    assert 'Protein' in adata.var.columns
    assert 'Position' in adata.var.columns
    assert 'Amino acid' in adata.var.columns


def test_layers(sample_file):
    """Test that layers are created correctly."""
    adata = read_phospho_sty_sites(sample_file, log2_transform=True)
    
    # Check that both raw and log2 layers exist
    assert 'raw' in adata.layers
    assert 'log2' in adata.layers
    
    # Check that X contains log2-transformed data
    assert np.allclose(adata.X, adata.layers['log2'])
    
    # Check that log2 values are computed correctly (with pseudocount)
    raw_values = adata.layers['raw']
    expected_log2 = np.log2(raw_values + 1)
    assert np.allclose(adata.layers['log2'], expected_log2)


def test_no_log2_transform(sample_file):
    """Test reading without log2 transformation."""
    adata = read_phospho_sty_sites(sample_file, log2_transform=False)
    
    # Check that raw layer exists
    assert 'raw' in adata.layers
    
    # Check that log2 layer does not exist
    assert 'log2' not in adata.layers
    
    # Check that X contains raw data
    assert np.allclose(adata.X, adata.layers['raw'])


def test_filter_reverse():
    """Test filtering of reverse hits."""
    data = pd.DataFrame({
        'Protein': ['PROT1', 'PROT2', 'PROT3'],
        'Amino acid': ['S', 'T', 'Y'],
        'Position': [10, 20, 30],
        'Intensity Sample1': [1000, 2000, 3000],
        'Reverse': ['', '+', ''],
        'Potential contaminant': ['', '', ''],
    })
    
    with tempfile.NamedTemporaryFile(mode='w', suffix='.txt', delete=False) as f:
        data.to_csv(f, sep='\t', index=False)
        filepath = f.name
    
    try:
        adata = read_phospho_sty_sites(filepath, filter_reverse=True)
        # Should filter out the reverse hit
        assert adata.shape[1] == 2
    finally:
        os.unlink(filepath)


def test_filter_contaminants():
    """Test filtering of contaminants."""
    data = pd.DataFrame({
        'Protein': ['PROT1', 'PROT2', 'PROT3'],
        'Amino acid': ['S', 'T', 'Y'],
        'Position': [10, 20, 30],
        'Intensity Sample1': [1000, 2000, 3000],
        'Reverse': ['', '', ''],
        'Potential contaminant': ['', '+', ''],
    })
    
    with tempfile.NamedTemporaryFile(mode='w', suffix='.txt', delete=False) as f:
        data.to_csv(f, sep='\t', index=False)
        filepath = f.name
    
    try:
        adata = read_phospho_sty_sites(filepath, filter_potential_contaminant=True)
        # Should filter out the contaminant
        assert adata.shape[1] == 2
    finally:
        os.unlink(filepath)


def test_min_valid_values(sample_file):
    """Test filtering based on minimum valid values."""
    # With min_valid_values=3, sites with less than 3 non-zero values should be filtered
    adata = read_phospho_sty_sites(sample_file, min_valid_values=3)
    
    # From the sample data:
    # PROT1: 3 valid values (1000, 1100, 1200) - keep
    # PROT2: 2 valid values (2000, 2200) - filter
    # PROT3: 2 valid values (3300, 3600) - filter
    # PROT4: 2 valid values (3000, 3900) - filter
    # PROT5: 2 valid values (4000, 4400) - filter
    assert adata.shape[1] == 1


def test_phosphosite_id(sample_file):
    """Test that phosphosite IDs are created correctly."""
    adata = read_phospho_sty_sites(sample_file)
    
    # Check that phosphosite_id is in var
    assert 'phosphosite_id' in adata.var.columns
    
    # Check format: should be like PROT1_S10
    assert adata.var['phosphosite_id'].iloc[0] == 'PROT1_S10'
    assert adata.var['phosphosite_id'].iloc[1] == 'PROT2_T20'


def test_metadata_storage(sample_file):
    """Test that metadata is stored in uns."""
    adata = read_phospho_sty_sites(sample_file)
    
    # Check that phospho_velocity metadata exists
    assert 'phospho_velocity' in adata.uns
    
    metadata = adata.uns['phospho_velocity']
    assert 'source_file' in metadata
    assert 'n_samples' in metadata
    assert 'n_phosphosites' in metadata
    assert metadata['n_samples'] == 3
    assert metadata['n_phosphosites'] == 5


def test_no_intensity_columns():
    """Test error handling when no intensity columns are found."""
    data = pd.DataFrame({
        'Protein': ['PROT1'],
        'Amino acid': ['S'],
        'Position': [10],
        'SomeOtherColumn': [1000],
    })
    
    with tempfile.NamedTemporaryFile(mode='w', suffix='.txt', delete=False) as f:
        data.to_csv(f, sep='\t', index=False)
        filepath = f.name
    
    try:
        with pytest.raises(ValueError, match="No intensity columns found"):
            read_phospho_sty_sites(filepath)
    finally:
        os.unlink(filepath)


def test_custom_intensity_columns(sample_file):
    """Test specifying custom intensity columns."""
    # Specify only Sample1 and Sample2
    adata = read_phospho_sty_sites(
        sample_file, 
        intensity_columns=['Intensity Sample1', 'Intensity Sample2']
    )
    
    # Should have only 2 samples
    assert adata.shape[0] == 2
    assert list(adata.obs['sample_name']) == ['Sample1', 'Sample2']
