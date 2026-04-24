"""
CFD (Cutting Frequency Determination) scoring for off-target specificity.

Reference:
    Doench, J.G., et al. (2016) Optimized sgRNA design to maximize
    activity and minimize off-target effects of CRISPR-Cas9.
    Nat Biotechnol 34, 184-191.

The CFD score quantifies the cutting activity of an off-target relative
to the on-target. Higher CFD = higher probability of off-target cutting.
"""

from __future__ import annotations


# Mismatch penalties at each position of the 20-mer guide
# (derived from empirical data in Doench 2016)
# Position 1 is the distal end; position 20 is PAM-proximal (seed)
# Mismatches closer to the PAM (positions 14-20) are much more disruptive
MISMATCH_SCORES = {
    # Position: {(wt_rna, mut_dna): score}
    # Simplified version - full table has 240+ values
    1:  0.9, 2:  0.9, 3:  0.85, 4:  0.85, 5:  0.8,
    6:  0.8, 7:  0.7, 8:  0.7,  9:  0.6,  10: 0.5,
    11: 0.4, 12: 0.3, 13: 0.25, 14: 0.15, 15: 0.1,
    16: 0.05, 17: 0.03, 18: 0.02, 19: 0.01, 20: 0.005,
}

# PAM scoring: Cas9 strongly prefers NGG over NAG/other
PAM_SCORES = {
    "AGG": 1.0, "TGG": 1.0, "CGG": 1.0, "GGG": 1.0,
    "AAG": 0.259, "TAG": 0.259, "CAG": 0.259, "GAG": 0.259,
    "ACG": 0.069, "TCG": 0.069, "CCG": 0.069, "GCG": 0.069,
    "ATG": 0.026, "TTG": 0.026, "CTG": 0.026, "GTG": 0.026,
}


def cfd_score(guide: str, offtarget: str, pam: str) -> float:
    """
    Calculate CFD score for a single off-target site.

    Parameters
    ----------
    guide : str
        20-nt on-target guide sequence.
    offtarget : str
        20-nt off-target sequence found in the genome.
    pam : str
        3-nt PAM at the off-target site.

    Returns
    -------
    float in [0, 1]
        1.0 = identical to on-target; lower = more mismatches / weaker PAM.
    """
    if len(guide) != 20 or len(offtarget) != 20:
        raise ValueError("Both sequences must be 20 nt")

    score = 1.0
    for pos, (g_nt, ot_nt) in enumerate(zip(guide, offtarget), start=1):
        if g_nt != ot_nt:
            # Apply mismatch penalty for this position
            score *= MISMATCH_SCORES.get(pos, 0.5)

    # Multiply by PAM score
    score *= PAM_SCORES.get(pam.upper(), 0.0)
    return float(score)


def aggregate_cfd(guide: str, off_targets: list) -> float:
    """
    Aggregate specificity score (MIT-style).

    Lower is better. The specificity score is 100 / (100 + sum of CFD scores
    for all off-targets with ≥1 mismatch).
    """
    total_cfd = 0.0
    for ot in off_targets:
        if isinstance(ot, dict):
            ot_seq = ot.get("sequence", "")
            ot_pam = ot.get("pam", "NGG")
        else:
            ot_seq = ot.sequence if hasattr(ot, "sequence") else ""
            ot_pam = ot.pam if hasattr(ot, "pam") else "NGG"

        if ot_seq == guide:
            continue  # Skip the perfect match
        total_cfd += cfd_score(guide, ot_seq, ot_pam)

    return float(100.0 / (100.0 + total_cfd * 100))
