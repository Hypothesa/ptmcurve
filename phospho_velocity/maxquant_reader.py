"""
MaxQuant Phospho (STY)Sites.txt reader for AnnData conversion.

This module provides functionality to parse MaxQuant phosphoproteomics output
and convert it into AnnData objects compatible with Scanpy and scVelo.
"""

import pandas as pd
import numpy as np
from anndata import AnnData
from typing import Optional, List, Union


def read_phospho_sty_sites(
    filepath: str,
    intensity_columns: Optional[List[str]] = None,
    log2_transform: bool = True,
    min_valid_values: int = 1,
    filter_reverse: bool = True,
    filter_potential_contaminant: bool = True,
) -> AnnData:
    """
    Read MaxQuant Phospho (STY)Sites.txt and convert to AnnData format.
    
    Parameters
    ----------
    filepath : str
        Path to the MaxQuant Phospho (STY)Sites.txt file.
    intensity_columns : list of str, optional
        List of intensity column prefixes to extract. If None, will auto-detect
        columns starting with 'Intensity ' (excluding 'Intensity_' normalized columns).
        Example: ['Intensity Sample1', 'Intensity Sample2']
    log2_transform : bool, default=True
        Whether to log2-transform the intensity values and store in a separate layer.
    min_valid_values : int, default=1
        Minimum number of valid (non-zero, non-NaN) intensity values required
        per phosphosite to be included.
    filter_reverse : bool, default=True
        Whether to filter out reverse hits (decoy database matches).
    filter_potential_contaminant : bool, default=True
        Whether to filter out potential contaminants.
    
    Returns
    -------
    AnnData
        AnnData object with:
        - X: log2-transformed intensities (if log2_transform=True) or raw intensities
        - obs: sample metadata (one row per sample)
        - var: phosphosite metadata (protein, position, amino acid, etc.)
        - layers['raw']: raw intensity values
        - layers['log2']: log2-transformed values (if log2_transform=True)
    
    Examples
    --------
    >>> adata = read_phospho_sty_sites('Phospho (STY)Sites.txt')
    >>> adata.shape
    (10, 5000)  # 10 samples, 5000 phosphosites
    >>> print(adata.var.head())  # View phosphosite metadata
    >>> print(adata.obs.head())  # View sample metadata
    """
    # Read the MaxQuant output file
    df = pd.read_csv(filepath, sep='\t', low_memory=False)
    
    # Filter reverse hits and contaminants if requested
    initial_count = len(df)
    if filter_reverse and 'Reverse' in df.columns:
        df = df[df['Reverse'] != '+']
    if filter_potential_contaminant and 'Potential contaminant' in df.columns:
        df = df[df['Potential contaminant'] != '+']
    
    filtered_count = initial_count - len(df)
    if filtered_count > 0:
        print(f"Filtered out {filtered_count} entries (reverse hits and/or contaminants)")
    
    # Auto-detect intensity columns if not provided
    if intensity_columns is None:
        # Find columns starting with 'Intensity ' but not 'Intensity_' (normalized)
        intensity_columns = [
            col for col in df.columns 
            if col.startswith('Intensity ') and not col.startswith('Intensity_')
        ]
    
    if len(intensity_columns) == 0:
        raise ValueError(
            "No intensity columns found. Please specify intensity_columns parameter "
            "or ensure the file contains columns starting with 'Intensity '."
        )
    
    print(f"Found {len(intensity_columns)} intensity columns")
    
    # Extract intensity matrix
    intensity_df = df[intensity_columns].copy()
    
    # Replace zeros and NaN with NaN for proper handling
    intensity_df = intensity_df.replace(0, np.nan)
    
    # Filter phosphosites based on minimum valid values
    valid_counts = intensity_df.notna().sum(axis=1)
    mask = valid_counts >= min_valid_values
    df = df[mask].reset_index(drop=True)
    intensity_df = intensity_df[mask].reset_index(drop=True)
    
    filtered_sites = (~mask).sum()
    if filtered_sites > 0:
        print(f"Filtered out {filtered_sites} phosphosites with fewer than {min_valid_values} valid values")
    
    print(f"Retained {len(df)} phosphosites")
    
    # Extract sample names from intensity column names
    # Typically 'Intensity SampleName' -> 'SampleName'
    sample_names = [col.replace('Intensity ', '') for col in intensity_columns]
    
    # Build the intensity matrix (samples x phosphosites)
    X_raw = intensity_df.values.T  # Transpose to get samples as rows
    
    # Replace remaining NaN with 0 for computation
    X_raw_filled = np.nan_to_num(X_raw, nan=0.0)
    
    # Log2 transformation
    if log2_transform:
        # Add pseudocount to avoid log(0)
        X_log2 = np.log2(X_raw_filled + 1)
        X_main = X_log2
    else:
        X_main = X_raw_filled
    
    # Create var (phosphosite metadata)
    var_data = {}
    
    # Common MaxQuant columns for phosphosite metadata
    metadata_columns = [
        'Protein', 'Gene names', 'Fasta headers', 'Protein names',
        'Position', 'Amino acid', 'Sequence window',
        'Localization prob', 'Score', 'Score diff',
        'PEP', 'Charge', 'Mass', 'Sequence',
        'Positions within proteins', 'Leading proteins',
    ]
    
    for col in metadata_columns:
        if col in df.columns:
            var_data[col] = df[col].values
    
    # Create a unique identifier for each phosphosite
    if 'Protein' in df.columns and 'Position' in df.columns and 'Amino acid' in df.columns:
        var_data['phosphosite_id'] = df.apply(
            lambda row: f"{row.get('Protein', 'Unknown')}_{row.get('Amino acid', 'X')}{row.get('Position', '0')}", 
            axis=1
        ).values
    elif 'id' in df.columns:
        var_data['phosphosite_id'] = df['id'].values
    else:
        var_data['phosphosite_id'] = [f"site_{i}" for i in range(len(df))]
    
    var_df = pd.DataFrame(var_data, index=var_data['phosphosite_id'])
    
    # Create obs (sample metadata)
    obs_df = pd.DataFrame(
        {'sample_name': sample_names},
        index=sample_names
    )
    
    # Create AnnData object
    adata = AnnData(
        X=X_main,
        obs=obs_df,
        var=var_df,
        dtype=np.float32
    )
    
    # Add layers
    adata.layers['raw'] = X_raw_filled.astype(np.float32)
    if log2_transform:
        adata.layers['log2'] = X_log2.astype(np.float32)
    
    # Add metadata
    adata.uns['phospho_velocity'] = {
        'source_file': filepath,
        'n_samples': len(sample_names),
        'n_phosphosites': len(df),
        'log2_transformed': log2_transform,
        'filtered_reverse': filter_reverse,
        'filtered_contaminants': filter_potential_contaminant,
    }
    
    print(f"Created AnnData object: {adata.shape[0]} samples × {adata.shape[1]} phosphosites")
    
    return adata
