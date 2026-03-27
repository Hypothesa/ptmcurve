"""
Generic long-format input adapter.

Allows any phosphoproteomics output (as a CSV/TSV) to be used with
phospho-velocity by specifying a column-name mapping via
:class:`~phospho_velocity.config.GenericInputSchema`.
"""

import logging
from typing import List, Optional

import pandas as pd
import numpy as np

from .base import CANONICAL_COLUMNS, PhosphoInputAdapter
from ..config import GenericInputSchema

logger = logging.getLogger(__name__)


class GenericLongFormatAdapter(PhosphoInputAdapter):
    """Adapter for any CSV/TSV already in long format.

    Column names in the source file are remapped to the canonical set via
    a :class:`~phospho_velocity.config.GenericInputSchema`.

    Parameters
    ----------
    schema : GenericInputSchema
        Column-name mapping configuration.
    sep : str
        Field separator (default ``","``).
    """

    def __init__(
        self,
        schema: Optional[GenericInputSchema] = None,
        sep: str = ",",
    ) -> None:
        self.schema = schema or GenericInputSchema()
        self.sep = sep

    # ------------------------------------------------------------------
    def parse(self, path: str) -> pd.DataFrame:
        """Parse a generic long-format file into canonical long format.

        Parameters
        ----------
        path : str
            Path to the CSV/TSV file.

        Returns
        -------
        pd.DataFrame
            Long-format DataFrame with canonical columns.
        """
        logger.info("GenericLongFormatAdapter: reading %s", path)
        df = pd.read_csv(path, sep=self.sep, low_memory=False)

        rename_map = {
            self.schema.site_id_col: "site_id",
            self.schema.gene_col: "gene",
            self.schema.cell_line_col: "cell_line",
            self.schema.replicate_col: "replicate",
            self.schema.intensity_col: "intensity",
        }
        if self.schema.locprob_col is not None:
            rename_map[self.schema.locprob_col] = "localization_probability"

        # Only rename columns that actually exist; locprob_col is optional
        required_cols = {
            self.schema.site_id_col,
            self.schema.gene_col,
            self.schema.cell_line_col,
            self.schema.replicate_col,
            self.schema.intensity_col,
        }
        existing_rename = {k: v for k, v in rename_map.items() if k in df.columns}
        missing = [k for k in required_cols if k not in df.columns]
        if missing:
            raise ValueError(
                f"GenericLongFormatAdapter: required source columns missing: {missing}. "
                f"Available columns: {list(df.columns)}"
            )

        df = df.rename(columns=existing_rename)

        # If no locprob column, fill with NaN
        if "localization_probability" not in df.columns:
            df["localization_probability"] = np.nan

        # Ensure numeric types
        df["intensity"] = pd.to_numeric(df["intensity"], errors="coerce")
        df["replicate"] = pd.to_numeric(df["replicate"], errors="coerce").astype(
            "Int64"
        )
        df["localization_probability"] = pd.to_numeric(
            df["localization_probability"], errors="coerce"
        )

        logger.info("Parsed %d rows from generic adapter.", len(df))
        return df.reset_index(drop=True)

    # ------------------------------------------------------------------
    def validate_columns(self, df: pd.DataFrame) -> List[str]:
        """Return missing canonical columns from *df*.

        Parameters
        ----------
        df : pd.DataFrame

        Returns
        -------
        list of str
        """
        return [c for c in CANONICAL_COLUMNS if c not in df.columns]
