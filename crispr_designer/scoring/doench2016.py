"""
Doench 2016 Rule Set 2 on-target efficiency scoring.

Reference:
    Doench, J.G., et al. (2016) Optimized sgRNA design to maximize
    activity and minimize off-target effects of CRISPR-Cas9.
    Nat Biotechnol 34, 184-191.

This is a simplified feature-based implementation. For the full published
model with its gradient-boosted regressor, use the Azimuth library.
"""

from __future__ import annotations

import numpy as np


# Single-nucleotide position weights (approx from Doench 2016 Table S1)
# Positions 1-20 of the 20-mer guide + 3-mer PAM
POSITION_WEIGHTS = {
    # (position, nucleotide): weight
    # Position 1 (5' end of guide)
    (1, "G"): 0.05, (1, "C"): -0.05, (1, "A"): -0.01, (1, "T"): 0.01,
    # ... (abbreviated - real model has 80 single-nt weights + 200 dinucleotide weights)
}

# GC content: optimal range is 40-60%, penalties outside
GC_LOW_PENALTY = -0.202
GC_HIGH_PENALTY = -0.166


def gc_content_score(guide: str) -> float:
    """Score contribution from GC content."""
    gc = (guide.count("G") + guide.count("C")) / len(guide)
    if gc < 0.4:
        return GC_LOW_PENALTY * (0.4 - gc) * 10
    elif gc > 0.7:
        return GC_HIGH_PENALTY * (gc - 0.7) * 10
    return 0.0


def position_score(guide: str, pam: str) -> float:
    """Score from position-specific nucleotides."""
    score = 0.0
    full_seq = guide + pam
    for i, nt in enumerate(full_seq, start=1):
        score += POSITION_WEIGHTS.get((i, nt), 0.0)
    return score


def dinucleotide_score(guide: str) -> float:
    """Score from adjacent nucleotide pairs."""
    # Real model uses 200+ weighted dinucleotides
    # Simplified: penalize runs of same nucleotide
    score = 0.0
    for i in range(len(guide) - 1):
        if guide[i] == guide[i + 1]:
            score -= 0.015
    return score


def pam_score(pam: str) -> float:
    """PAM-specific contribution. NGG highest, NAG much lower."""
    if pam[1:3] == "GG":
        return 0.1
    if pam[1:3] == "AG":
        return -0.3
    return -0.5


def score(guide: str, pam: str = "NGG") -> float:
    """
    Simplified Doench 2016 Rule Set 2 score.

    Returns a value roughly in [0, 1] where higher = more active guide.
    For production use, integrate the official Azimuth model.

    Parameters
    ----------
    guide : str
        20-nucleotide guide sequence.
    pam : str
        3-nucleotide PAM sequence.

    Returns
    -------
    float
        Predicted on-target activity (0 = inactive, 1 = maximally active).
    """
    if len(guide) != 20:
        raise ValueError(f"Guide must be 20 nt (got {len(guide)})")

    # Combine feature scores
    intercept = 0.597
    linear_sum = (
        intercept
        + gc_content_score(guide)
        + position_score(guide, pam)
        + dinucleotide_score(guide)
        + pam_score(pam)
    )

    # Sigmoid to map to [0, 1]
    return float(1.0 / (1.0 + np.exp(-linear_sum)))
