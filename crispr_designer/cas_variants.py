"""
Parameters for different Cas variants.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass
class CasParameters:
    """Configuration for a CRISPR-Cas variant."""

    name: str
    guide_length: int
    pam: str
    pam_length: int
    pam_position: str  # "3prime" (SpCas9) or "5prime" (Cas12a)
    cut_offset: int    # Distance from PAM to cut site
    cut_type: str      # "blunt" (Cas9) or "staggered" (Cas12a)


CAS_VARIANTS = {
    "SpCas9": CasParameters(
        name="SpCas9",
        guide_length=20,
        pam="NGG",
        pam_length=3,
        pam_position="3prime",
        cut_offset=-3,    # 3 bp upstream of PAM
        cut_type="blunt",
    ),
    "SpCas9-NAG": CasParameters(
        name="SpCas9-NAG",
        guide_length=20,
        pam="NAG",
        pam_length=3,
        pam_position="3prime",
        cut_offset=-3,
        cut_type="blunt",
    ),
    "SaCas9": CasParameters(
        name="SaCas9",
        guide_length=21,
        pam="NNGRRT",
        pam_length=6,
        pam_position="3prime",
        cut_offset=-3,
        cut_type="blunt",
    ),
    "Cas12a": CasParameters(
        name="Cas12a (Cpf1)",
        guide_length=23,
        pam="TTTV",
        pam_length=4,
        pam_position="5prime",
        cut_offset=18,    # Staggered cut 18-23 bp downstream
        cut_type="staggered",
    ),
    "Cas13a": CasParameters(
        name="Cas13a",
        guide_length=28,
        pam="H",          # RNA target, single-base "PFS"
        pam_length=1,
        pam_position="3prime",
        cut_offset=0,
        cut_type="rna",
    ),
    "xCas9": CasParameters(
        name="xCas9",
        guide_length=20,
        pam="NG",
        pam_length=2,
        pam_position="3prime",
        cut_offset=-3,
        cut_type="blunt",
    ),
}
