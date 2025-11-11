"""
phospho-velocity: Convert MaxQuant LC–MS/MS phosphoproteomics output into AnnData format.

This package provides tools to build AnnData-compatible datasets from MaxQuant
phosphoproteomics output (Phospho (STY)Sites.txt), enabling Scanpy-style analysis
and scVelo-based dynamic recovery of phosphorylation velocity.
"""

__version__ = "0.1.0"

from .maxquant_reader import read_phospho_sty_sites

__all__ = ["read_phospho_sty_sites"]
