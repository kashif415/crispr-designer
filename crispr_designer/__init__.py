"""CRISPR Designer — guide RNA design, on-target scoring, off-target search."""

from .designer import GuideDesigner, Guide
from .cas_variants import CAS_VARIANTS, CasVariant
from .scoring.doench2016 import doench2016_score
from .scoring.cfd import cfd_score

__version__ = "0.1.0"
__all__ = [
    "GuideDesigner",
    "Guide",
    "CAS_VARIANTS",
    "CasVariant",
    "doench2016_score",
    "cfd_score",
]
