"""
Velocity output formatter.

Provides a Python helper (not AWK) to split the opaque ``site_id`` string
produced by :func:`~phospho_velocity.io.maxquant.make_site_id` into
structured annotation columns.

Site-ID schema
--------------
The full site_id has the form::

    <annotation_string>_<phosphosite>

Where ``<annotation_string>`` is the ``Leading proteins`` value from MaxQuant
(colon-delimited) and ``<phosphosite>`` is the single amino-acid + position
code (e.g. ``S74``).  For unannotated entries the annotation string is just
the protein accession.

The colon-delimited fields within ``<annotation_string>`` are, in order:

1. ``protein_id``      – e.g. ``ENSP00000263026``
2. ``genomic_mapping`` – e.g. ``map.16/22269867/G,T`` (contains a literal comma)
3. ``aa_substitution`` – e.g. ``p.Q361R``
4. ``nucleotide_change`` – e.g. ``n.A1556G``
5. ``codon_change``    – e.g. ``c.cAa/cGa``
6. ``sift_prediction`` – e.g. ``SIFTprediction.tolerated``
7. ``polyphen_score``  – e.g. ``PolyPhenScore.0``

Fields are identified by their prefix, so the exact number and order in the
annotation string can vary; missing fields are returned as empty strings.
"""

import re
from typing import Dict

import pandas as pd


# Prefix → column name mapping used for robust field identification
_PREFIX_MAP: Dict[str, str] = {
    "map.": "genomic_mapping",
    "p.": "aa_substitution",
    "n.": "nucleotide_change",
    "c.": "codon_change",
    "SIFTprediction.": "sift_prediction",
    "PolyPhenScore.": "polyphen_score",
}

# Regex for a single-letter amino-acid + integer (e.g. S74, T200, Y55)
_PHOSPHOSITE_RE = re.compile(r"^[A-Z]\d+$")


def split_site_id(site_id: str) -> Dict[str, str]:
    """Split an opaque ``site_id`` into its structured annotation fields.

    Parameters
    ----------
    site_id : str
        The site identifier as produced by
        :func:`~phospho_velocity.io.maxquant.make_site_id`, e.g.::

            ENSP00000263026:map.16/22269867/G,T:p.Q361R:n.A1556G:c.cAa/cGa
                :SIFTprediction.tolerated:PolyPhenScore.0_S74

    Returns
    -------
    dict
        Keys: ``protein_id``, ``genomic_mapping``, ``aa_substitution``,
        ``nucleotide_change``, ``codon_change``, ``sift_prediction``,
        ``polyphen_score``, ``phosphosite``.
        Missing fields are empty strings.

    Examples
    --------
    >>> from phospho_velocity.io.formatter import split_site_id
    >>> result = split_site_id("ENSP00000001146_S460")
    >>> result["protein_id"]
    'ENSP00000001146'
    >>> result["phosphosite"]
    'S460'

    >>> result2 = split_site_id(
    ...     "ENSP00000263026:map.16/22269867/G,T:p.Q361R:n.A1556G"
    ...     ":c.cAa/cGa:SIFTprediction.tolerated:PolyPhenScore.0_S74"
    ... )
    >>> result2["protein_id"]
    'ENSP00000263026'
    >>> result2["genomic_mapping"]
    'map.16/22269867/G,T'
    >>> result2["phosphosite"]
    'S74'
    """
    result: Dict[str, str] = {
        "protein_id": "",
        "genomic_mapping": "",
        "aa_substitution": "",
        "nucleotide_change": "",
        "codon_change": "",
        "sift_prediction": "",
        "polyphen_score": "",
        "phosphosite": "",
    }

    # Split annotation_string from phosphosite suffix on the *last* underscore
    # (the underscore separator was inserted by make_site_id)
    if "_" not in site_id:
        # Malformed or trivially short; treat entire string as protein_id
        result["protein_id"] = site_id
        return result

    annotation_string, phosphosite_suffix = site_id.rsplit("_", 1)
    result["phosphosite"] = phosphosite_suffix

    # Split annotation string on ":" to get individual fields
    parts = annotation_string.split(":")

    if not parts:
        return result

    # First part is always protein_id
    result["protein_id"] = parts[0]

    # Remaining parts: identify by prefix
    for part in parts[1:]:
        for prefix, col in _PREFIX_MAP.items():
            if part.startswith(prefix):
                result[col] = part
                break
        # Unrecognized fields are silently ignored

    return result


def format_velocity_csv(
    velocity_df: pd.DataFrame,
    site_col: str = "site_id",
) -> pd.DataFrame:
    """Expand ``site_id`` into structured annotation columns.

    Takes a velocity DataFrame (as produced by
    :meth:`~phospho_velocity.velocity.compute.VelocityEstimator.estimate_all_sites`)
    and adds per-row annotation columns derived from splitting ``site_id``.

    Parameters
    ----------
    velocity_df : pd.DataFrame
        DataFrame containing at least a ``site_id`` (or *site_col*) column.
    site_col : str
        Name of the column containing site identifiers.

    Returns
    -------
    pd.DataFrame
        Copy of *velocity_df* with additional columns prepended:
        ``protein_id``, ``genomic_mapping``, ``aa_substitution``,
        ``nucleotide_change``, ``codon_change``, ``sift_prediction``,
        ``polyphen_score``, ``phosphosite``.
    """
    annotation_cols = [
        "protein_id",
        "genomic_mapping",
        "aa_substitution",
        "nucleotide_change",
        "codon_change",
        "sift_prediction",
        "polyphen_score",
        "phosphosite",
    ]

    parsed = velocity_df[site_col].apply(split_site_id).apply(pd.Series)

    # Reset both frames to the same default integer index before concatenating
    # so that rows align correctly regardless of velocity_df's original index.
    df_out = pd.concat(
        [
            parsed[annotation_cols].reset_index(drop=True),
            velocity_df.reset_index(drop=True),
        ],
        axis=1,
    )
    return df_out
