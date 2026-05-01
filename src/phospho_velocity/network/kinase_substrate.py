"""
Kinase-substrate network prior.

Provides a data structure and utilities for incorporating kinase–substrate
network knowledge (e.g. from KinomeXplorer / NetworKIN / Creixell et al. 2015)
as regularization priors into the velocity model.
"""

import logging
from collections import defaultdict
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


class KinaseSubstrateNetwork:
    """Kinase–substrate interaction network.

    Stores directed kinase → substrate-site edges with optional scores.

    Parameters
    ----------
    None
    """

    def __init__(self) -> None:
        self._kinase_to_substrates: Dict[str, List[str]] = defaultdict(list)
        self._site_to_kinases: Dict[str, List[str]] = defaultdict(list)
        self._scores: Dict[tuple, float] = {}

    # ------------------------------------------------------------------
    def load_from_file(
        self, filepath: str, sep: str = "\t"
    ) -> "KinaseSubstrateNetwork":
        """Load kinase–substrate pairs from a tab-delimited file.

        Two column layouts are accepted:

        * **Legacy format**: ``kinase``, ``substrate_site``, (``score``).
        * **Current format** (produced by ``make_network_file.py``):
          ``kinase``, ``substrate``, ``site``, (``score``).
          ``substrate_site`` is derived as ``"{substrate}_{site}"`` so that it
          matches the ``site_id`` keys produced by the MaxQuant parser.

        Parameters
        ----------
        filepath : str
            Path to the network file.
        sep : str
            Column separator.

        Returns
        -------
        self

        Raises
        ------
        ValueError
            If neither the legacy nor the current column layout is detected.
        """
        df = pd.read_csv(filepath, sep=sep)
        cols = set(df.columns)

        if "substrate_site" in cols and "kinase" in cols:
            # Legacy format: substrate_site column already present
            pass
        elif {"kinase", "substrate", "site"}.issubset(cols):
            # Current format: combine substrate + site into substrate_site so
            # the resulting key matches the "<protein>_<aa><position>" site_id
            # convention used throughout the pipeline.
            df = df.assign(
                substrate_site=df["substrate"].astype(str)
                + "_"
                + df["site"].astype(str)
            )
        else:
            raise ValueError(
                "Network file must contain either {'kinase', 'substrate_site'} "
                "(legacy format) or {'kinase', 'substrate', 'site'} "
                "(current format); "
                f"found {cols}"
            )

        for _, row in df.iterrows():
            kinase = str(row["kinase"])
            site = str(row["substrate_site"])
            score = float(row.get("score", 1.0)) if "score" in row.index else 1.0

            if site not in self._kinase_to_substrates[kinase]:
                self._kinase_to_substrates[kinase].append(site)
            if kinase not in self._site_to_kinases[site]:
                self._site_to_kinases[site].append(kinase)
            self._scores[(kinase, site)] = score

        logger.info(
            "Loaded %d kinase–substrate pairs for %d kinases and %d sites",
            len(self._scores),
            len(self._kinase_to_substrates),
            len(self._site_to_kinases),
        )
        return self

    # ------------------------------------------------------------------
    def get_substrates(self, kinase: str) -> List[str]:
        """Return substrate sites for *kinase*.

        Parameters
        ----------
        kinase : str

        Returns
        -------
        list of str
        """
        return list(self._kinase_to_substrates.get(kinase, []))

    # ------------------------------------------------------------------
    def get_kinases(self, site: str) -> List[str]:
        """Return kinases for *site*.

        Parameters
        ----------
        site : str

        Returns
        -------
        list of str
        """
        return list(self._site_to_kinases.get(site, []))

    # ------------------------------------------------------------------
    def pssm_weight(
        self,
        site_sequence: str,
        pssm_matrix: np.ndarray,
        aa_order: str = "ACDEFGHIKLMNPQRSTVWY",
    ) -> float:
        """Score a sequence window against a position-specific scoring matrix.

        Parameters
        ----------
        site_sequence : str
            Amino-acid sequence window (e.g. 15-mers centered on phosphosite).
        pssm_matrix : ndarray, shape (L, 20)
            PSSM scores; rows = positions, columns = amino acids in *aa_order*.
        aa_order : str
            Amino acid ordering for PSSM columns.

        Returns
        -------
        float
            Cumulative log-odds score.
        """
        aa_index = {aa: i for i, aa in enumerate(aa_order)}
        score = 0.0
        for pos, aa in enumerate(site_sequence):
            if pos >= pssm_matrix.shape[0]:
                break
            idx = aa_index.get(aa.upper(), -1)
            if idx >= 0:
                score += pssm_matrix[pos, idx]
        return score

    # ------------------------------------------------------------------
    def regularization_prior(
        self,
        site_id: str,
        sites_df: Optional[pd.DataFrame] = None,
    ) -> float:
        """Compute regularization weight based on network connectivity.

        Sites with more kinase connections receive lower regularization
        (stronger prior towards the network-implied trajectory).

        Parameters
        ----------
        site_id : str
        sites_df : pd.DataFrame, optional
            Not currently used; reserved for future extensions.

        Returns
        -------
        float
            Regularization weight in (0, 1].
        """
        n_kinases = len(self._site_to_kinases.get(site_id, []))
        # Sigmoid-like decay: well-connected sites get lower regularization
        weight = 1.0 / (1.0 + n_kinases)
        return float(weight)


def build_default_network() -> KinaseSubstrateNetwork:
    """Return an empty :class:`KinaseSubstrateNetwork`.

    Serves as a placeholder when no network file is available.

    Returns
    -------
    KinaseSubstrateNetwork
    """
    logger.info("Building empty default kinase–substrate network.")
    return KinaseSubstrateNetwork()
