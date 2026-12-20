"""
Abstract base class for phosphoproteomics input adapters.

All adapters must return a long-format DataFrame with canonical columns so
that the rest of the pipeline (preprocessing, GP fitting, velocity estimation)
is independent of the upstream data source or software.
"""

from abc import ABC, abstractmethod
from typing import List

import pandas as pd

#: Canonical column names that every adapter must produce.
CANONICAL_COLUMNS: List[str] = [
    "site_id",
    "gene",
    "cell_line",
    "replicate",
    "intensity",
    "localization_probability",
]


class PhosphoInputAdapter(ABC):
    """Abstract base class for phosphoproteomics input adapters.

    Concrete sub-classes must implement :meth:`parse` and
    :meth:`validate_columns`.
    """

    @abstractmethod
    def parse(self, path: str) -> pd.DataFrame:
        """Parse a phosphoproteomics data file into canonical long format.

        Parameters
        ----------
        path : str
            Path to the input file.

        Returns
        -------
        pd.DataFrame
            Long-format DataFrame with at minimum the columns:
            ``site_id``, ``gene``, ``cell_line``, ``replicate``,
            ``intensity``, ``localization_probability``.
        """
        ...

    @abstractmethod
    def validate_columns(self, df: pd.DataFrame) -> List[str]:
        """Return a list of missing required columns in *df*.

        Parameters
        ----------
        df : pd.DataFrame
            DataFrame to validate.

        Returns
        -------
        list of str
            Names of missing required columns; empty if all are present.
        """
        ...
