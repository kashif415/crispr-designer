"""
CRISPR guide RNA designer with scoring, off-target search, and
library design utilities.
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal, Optional

from .cas_variants import CAS_VARIANTS, CasParameters

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------
@dataclass
class Guide:
    """A single guide RNA with position, sequence, and scores."""

    sequence: str
    pam: str
    chromosome: str
    start: int
    end: int
    strand: str
    on_target_score: float = 0.0
    specificity_score: float = 0.0
    off_targets: list = field(default_factory=list)
    gene: Optional[str] = None
    exon: Optional[int] = None

    @property
    def gc_content(self) -> float:
        seq = self.sequence
        gc = seq.count("G") + seq.count("C")
        return gc / len(seq) if seq else 0.0

    @property
    def has_polyT(self) -> bool:
        """Check for poly-T runs (transcription terminator for U6 promoter)."""
        return "TTTT" in self.sequence

    def __repr__(self) -> str:
        return (
            f"Guide({self.sequence}|{self.pam} @ {self.chromosome}:"
            f"{self.start}-{self.end}{self.strand}, "
            f"on={self.on_target_score:.2f}, spec={self.specificity_score:.1f})"
        )


@dataclass
class GuideCollection:
    """Ranked collection of guides with convenience filters."""

    guides: list[Guide]

    def top(self, n: int = 10) -> list[Guide]:
        return self.guides[:n]

    def filter(
        self,
        min_on_target: float = 0.0,
        min_specificity: float = 0.0,
        gc_range: tuple = (0.0, 1.0),
        exclude_polyT: bool = True,
    ) -> "GuideCollection":
        filtered = [
            g for g in self.guides
            if g.on_target_score >= min_on_target
            and g.specificity_score >= min_specificity
            and gc_range[0] <= g.gc_content <= gc_range[1]
            and not (exclude_polyT and g.has_polyT)
        ]
        return GuideCollection(filtered)

    def __len__(self) -> int:
        return len(self.guides)

    def __iter__(self):
        return iter(self.guides)


# ---------------------------------------------------------------------
# GuideDesigner
# ---------------------------------------------------------------------
class GuideDesigner:
    """
    Main class for CRISPR guide design.

    Example
    -------
    >>> designer = GuideDesigner(genome="GRCh38", cas_variant="SpCas9")
    >>> guides = designer.design_from_sequence(target_seq)
    >>> ranked = designer.rank(guides, on_target_model="doench2016")
    """

    def __init__(
        self,
        genome: str = "GRCh38",
        cas_variant: str = "SpCas9",
        pam: Optional[str] = None,
    ):
        self.genome = genome
        self.cas: CasParameters = CAS_VARIANTS[cas_variant]
        self.pam = pam or self.cas.pam
        self._pam_regex = self._pam_to_regex(self.pam)

    # ------------------------------------------------------------------
    # Design
    # ------------------------------------------------------------------
    def design_from_sequence(
        self,
        sequence: str,
        chromosome: str = "chr1",
        start: int = 0,
        include_both_strands: bool = True,
    ) -> GuideCollection:
        """Extract all candidate guides matching the PAM from a sequence."""
        seq = sequence.upper()
        guides: list[Guide] = []

        # Forward strand
        guides.extend(self._find_guides(seq, chromosome, start, "+"))

        # Reverse strand
        if include_both_strands:
            rc = self._reverse_complement(seq)
            rc_guides = self._find_guides(rc, chromosome, start, "-")
            # Remap coords
            for g in rc_guides:
                rel_start = g.start
                g.start = start + len(seq) - g.end
                g.end = start + len(seq) - rel_start
            guides.extend(rc_guides)

        return GuideCollection(guides)

    def _find_guides(
        self, seq: str, chrom: str, offset: int, strand: str
    ) -> list[Guide]:
        """Find all N-mer + PAM matches on the given strand."""
        guides = []
        gl = self.cas.guide_length
        pl = self.cas.pam_length
        pam_side = self.cas.pam_position  # "3prime" or "5prime"

        for m in re.finditer(self._pam_regex, seq):
            if pam_side == "3prime":
                pam_start = m.start()
                guide_start = pam_start - gl
                if guide_start < 0:
                    continue
                guide_seq = seq[guide_start:pam_start]
                pam_seq = seq[pam_start:pam_start + pl]
                g_start_genome = offset + guide_start
                g_end_genome = offset + pam_start
            else:  # 5'-PAM (Cas12a)
                pam_start = m.start()
                guide_start = pam_start + pl
                if guide_start + gl > len(seq):
                    continue
                guide_seq = seq[guide_start:guide_start + gl]
                pam_seq = seq[pam_start:pam_start + pl]
                g_start_genome = offset + guide_start
                g_end_genome = offset + guide_start + gl

            if "N" in guide_seq:
                continue

            guides.append(Guide(
                sequence=guide_seq,
                pam=pam_seq,
                chromosome=chrom,
                start=g_start_genome,
                end=g_end_genome,
                strand=strand,
            ))
        return guides

    # ------------------------------------------------------------------
    # Scoring & ranking
    # ------------------------------------------------------------------
    def rank(
        self,
        guides: GuideCollection,
        on_target_model: Literal["doench2016", "deepcrispr"] = "doench2016",
    ) -> GuideCollection:
        """Score guides and sort by combined score."""
        from .scoring.doench2016 import score as doench_score

        for g in guides:
            if on_target_model == "doench2016":
                g.on_target_score = doench_score(g.sequence, g.pam)
            else:
                raise NotImplementedError(on_target_model)

        ranked = sorted(
            guides.guides,
            key=lambda g: (g.on_target_score, g.specificity_score),
            reverse=True,
        )
        return GuideCollection(ranked)

    def find_off_targets(
        self, guide: Guide, max_mismatches: int = 4
    ) -> list:
        """Search the genome for off-target sites."""
        from .off_targets.seed_search import search_off_targets

        hits = search_off_targets(
            guide.sequence,
            self.genome,
            max_mismatches=max_mismatches,
            pam=self.pam,
        )
        guide.off_targets = hits

        # CFD specificity score
        from .scoring.cfd import aggregate_cfd

        guide.specificity_score = aggregate_cfd(guide.sequence, hits)
        return hits

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------
    @staticmethod
    def _pam_to_regex(pam: str) -> str:
        """Convert IUPAC PAM to a regex pattern."""
        iupac = {
            "A": "A", "C": "C", "G": "G", "T": "T",
            "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]",
            "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]",
            "H": "[ACT]", "V": "[ACG]", "N": "[ACGT]",
        }
        return "".join(iupac.get(b, b) for b in pam.upper())

    @staticmethod
    def _reverse_complement(seq: str) -> str:
        complement = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}
        return "".join(complement.get(b, b) for b in reversed(seq.upper()))
