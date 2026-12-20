"""
MaxQuant Phospho(STY)Sites.txt parser.

Parses the wide-format MaxQuant phosphoproteomics output into a tidy long-format
DataFrame suitable for downstream GP-based time-course reconstruction and velocity
modeling.
"""

import re
import logging
from typing import List, Tuple
import pandas as pd
import numpy as np

logger = logging.getLogger(__name__)

# Columns to carry through as metadata
_META_COLS = [
    "Leading proteins",
    "Amino acid",
    "Positions within proteins",
    "Sequence window",
    "Localization prob",
    "Potential contaminant",
    "Reverse",
]


def make_site_id(row: pd.Series) -> str:
    """Build a stable site ID from MaxQuant phosphosite row.

    The ``Leading proteins`` field from MaxQuant may optionally carry
    colon-delimited genomic annotation appended by external tools, giving the
    following full site_id schema (all parts colon-separated within the
    leading-proteins segment, underscore before the phosphosite suffix)::

        <protein_id>:<genomic_mapping>:<aa_substitution>:<nucleotide_change>
            :<codon_change>:<sift_prediction>:<polyphen_score>_<phosphosite>

    Example::

        ENSP00000263026:map.16/22269867/G,T:p.Q361R:n.A1556G:c.cAa/cGa
            :SIFTprediction.tolerated:PolyPhenScore.0_S74

    For unannotated entries the simpler form is used::

        ENSP00000001146_S460

    Component descriptions:

    - ``protein_id`` – Ensembl protein accession, e.g. ``ENSP00000263026``.
    - ``genomic_mapping`` – chromosome/position/ref,alt, e.g.
      ``map.16/22269867/G,T``.  Note: contains a literal comma.
    - ``aa_substitution`` – HGVS protein change, e.g. ``p.Q361R``.
    - ``nucleotide_change`` – transcript-level HGVS, e.g. ``n.A1556G``.
    - ``codon_change`` – codon-level notation, e.g. ``c.cAa/cGa``.
    - ``sift_prediction`` – e.g. ``SIFTprediction.tolerated``.
    - ``polyphen_score`` – e.g. ``PolyPhenScore.0``.
    - ``phosphosite`` – single amino-acid + position code, e.g. ``S74``
      (only the *first* position from ``Positions within proteins`` is used
      to avoid repeated entries like ``S74;74;385;269``).

    Parameters
    ----------
    row : pd.Series
        A row from Phospho(STY)Sites.txt.

    Returns
    -------
    str
        Opaque but human-readable site identifier.  Downstream code must
        treat this as an opaque string; use
        :func:`~phospho_velocity.io.formatter.split_site_id` to recover
        individual annotation fields.
    """
    protein = str(row.get("Leading proteins", "unknown")).split(";")[0].strip()
    aa = str(row.get("Amino acid", "X"))
    # Use only the first position to avoid repeated entries like "74;74;385;269"
    positions = str(row.get("Positions within proteins", "0")).split(";")[0].strip()
    return f"{protein}_{aa}{positions}"


def find_intensity_columns(cols: List[str]) -> List[str]:
    """
    Strictly match ONLY raw intensity columns:
    'Intensity ES2_1', NOT:
    - Intensity L
    - Intensity H
    - Intensity normalized
    """
    pattern = re.compile(r"^Intensity\s+[A-Z0-9]+_\d+$")

    matched = [c for c in cols if pattern.match(c)]

    # Defensive filtering: exclude known bad patterns
    bad_tokens = [" L ", " H ", "normalized", "___"]
    matched = [c for c in matched if not any(tok in c for tok in bad_tokens)]

    logger.info("Using %d clean intensity columns", len(matched))

    return matched


def parse_sample_meta(colname: str) -> Tuple[str, int]:
    """Parse ``Intensity ES2_1`` → ``(cell_line='ES2', replicate=1)``.

    Parameters
    ----------
    colname : str
        Column name such as ``Intensity ES2_1``.

    Returns
    -------
    tuple of (str, int)
        ``(cell_line, replicate)``

    Raises
    ------
    ValueError
        If the column name does not match the expected pattern.
    """
    m = re.match(r"^Intensity\s+([A-Z0-9]+)_(\d+)$", colname)
    if not m:
        raise ValueError(f"Cannot parse sample meta from column: {colname!r}")
    cell_line = m.group(1)
    replicate = int(m.group(2))
    return cell_line, replicate


def parse_phosphosites(
    filepath: str,
    sep: str = "\t",
) -> pd.DataFrame:
    """Parse MaxQuant Phospho(STY)Sites.txt into tidy long-format DataFrame.

    Rows corresponding to contaminants (``Potential contaminant == "+"`` ) and
    reverse decoy hits (``Reverse == "+"`` ) are removed.  Rows with NaN
    intensity are **kept** to preserve the missingness structure.

    Parameters
    ----------
    filepath : str
        Path to ``Phospho (STY)Sites.txt`` (or equivalent).
    sep : str
        Column separator (default ``\\t``).

    Returns
    -------
    pd.DataFrame
        Tidy long-format table with columns:
        ``site_id``, ``cell_line``, ``replicate``, ``intensity``,
        plus all metadata columns found in the file.
    """
    logger.info("Reading phosphosite file: %s", filepath)
    df = pd.read_csv(filepath, sep=sep, low_memory=False)
    logger.info("Loaded %d rows × %d columns", *df.shape)

    # Filter contaminants and reverse hits
    if "Potential contaminant" in df.columns:
        mask_cont = df["Potential contaminant"].eq("+")
        n_cont = mask_cont.sum()
        df = df[~mask_cont]
        logger.info("Removed %d contaminant rows", n_cont)

    if "Reverse" in df.columns:
        mask_rev = df["Reverse"].eq("+")
        n_rev = mask_rev.sum()
        df = df[~mask_rev]
        logger.info("Removed %d reverse rows", n_rev)

    df = df.reset_index(drop=True)

    # Build site IDs
    df = df.copy()
    df["site_id"] = df.apply(make_site_id, axis=1)

    # Find intensity columns
    intensity_cols = find_intensity_columns(df.columns.tolist())
    if not intensity_cols:
        raise ValueError("No intensity columns found in the phosphosite file.")

    # Determine which meta columns are present
    present_meta = [c for c in _META_COLS if c in df.columns]

    # Melt to long format — keep NaN values (do NOT dropna)
    id_vars = ["site_id"] + present_meta
    long = df[id_vars + intensity_cols].melt(
        id_vars=id_vars,
        value_vars=intensity_cols,
        var_name="sample_col",
        value_name="intensity",
    )

    # Parse cell_line and replicate
    meta = long["sample_col"].apply(
        lambda c: pd.Series(parse_sample_meta(c), index=["cell_line", "replicate"])
    )
    long = pd.concat([long.drop(columns=["sample_col"]), meta], axis=1)

    # Replace 0 intensities with NaN (MaxQuant uses 0 for missing)
    long["intensity"] = long["intensity"].replace(0, np.nan)

    # Drop rows with no sample assignment (parsing failures)
    long = long.dropna(subset=["cell_line", "replicate"])

    # Ensure numeric intensity
    long["intensity"] = pd.to_numeric(long["intensity"], errors="coerce")

    # Drop rows where everything is NaN for a site
    valid_counts = long.groupby(["site_id", "cell_line"])["intensity"].transform(
        lambda x: x.notna().sum()
    )

    long = long[valid_counts >= 1]

    logger.info("Long-format table: %d rows", len(long))
    return long.reset_index(drop=True)


# ---------------------------------------------------------------------------
# Adapter class
# ---------------------------------------------------------------------------


class MaxQuantAdapter:
    """Adapter for MaxQuant ``Phospho(STY)Sites.txt`` files.

    Wraps the module-level parsing functions as a
    :class:`~phospho_velocity.io.base.PhosphoInputAdapter`-compatible object.
    The module-level functions are kept for backward compatibility.
    """

    def parse(self, path: str) -> pd.DataFrame:
        """Parse a MaxQuant Phospho(STY)Sites.txt file.

        Delegates to :func:`parse_phosphosites`.

        Parameters
        ----------
        path : str
            Path to the file.

        Returns
        -------
        pd.DataFrame
            Canonical long-format DataFrame.  ``localization_probability``
            is aliased from ``Localization prob`` when present.
        """
        df = parse_phosphosites(path)
        # Ensure canonical column name
        if (
            "Localization prob" in df.columns
            and "localization_probability" not in df.columns
        ):
            df = df.rename(columns={"Localization prob": "localization_probability"})
        # Ensure gene column exists (use first part of site_id as fallback)
        if "gene" not in df.columns:
            if "Leading proteins" in df.columns:
                df["gene"] = df["Leading proteins"].str.split(";").str[0]
            else:
                df["gene"] = df["site_id"].str.split("_").str[0]
        return df

    def validate_columns(self, df: pd.DataFrame):
        """Return missing canonical columns from *df*.

        Parameters
        ----------
        df : pd.DataFrame

        Returns
        -------
        list of str
        """
        from .base import CANONICAL_COLUMNS

        return [c for c in CANONICAL_COLUMNS if c not in df.columns]
