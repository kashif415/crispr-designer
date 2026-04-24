"""
Seed-and-extend off-target search.

For production use at genome scale, use Bowtie/BWA with appropriate
mismatch settings. This module provides in-memory search for smaller
genomes and testing.
"""

from __future__ import annotations

from typing import Optional


def hamming_distance(s1: str, s2: str) -> int:
    """Count positional mismatches between two equal-length strings."""
    if len(s1) != len(s2):
        raise ValueError("Sequences must be equal length")
    return sum(a != b for a, b in zip(s1, s2))


def search_off_targets(
    guide: str,
    genome: str,
    max_mismatches: int = 4,
    pam: str = "NGG",
    seed_length: int = 8,
) -> list[dict]:
    """
    Search for off-target sites of a guide in a reference genome.

    Uses a seed-first approach: the PAM-proximal 'seed' region (last
    `seed_length` nt) must match perfectly, then the rest of the guide is
    allowed up to `max_mismatches` mismatches.

    Parameters
    ----------
    guide : str
        20-nt guide sequence.
    genome : str or Path
        Path to indexed genome or raw sequence string.
    max_mismatches : int
        Maximum mismatches allowed in the full guide.
    pam : str
        IUPAC PAM pattern (e.g., "NGG").
    seed_length : int
        Length of the PAM-proximal seed that must match perfectly.

    Returns
    -------
    list of dict
        Each dict has keys: sequence, pam, chromosome, position, strand,
        mismatches.
    """
    import re

    # This is a simplified implementation for teaching purposes.
    # Real genome-scale search should use Bowtie/BWA or similar.

    if isinstance(genome, str) and len(genome) < 10_000_000:
        genome_seq = genome.upper()
    else:
        # For real genomes, delegate to Bowtie
        return _bowtie_search(guide, genome, max_mismatches, pam)

    guide = guide.upper()
    seed = guide[-seed_length:]
    off_targets = []

    # Build PAM regex
    iupac = {"N": "[ACGT]", "R": "[AG]", "Y": "[CT]", "S": "[GC]",
             "W": "[AT]", "K": "[GT]", "M": "[AC]", "V": "[ACG]"}
    pam_pattern = "".join(iupac.get(b, b) for b in pam.upper())

    # Find all positions matching seed + PAM on forward strand
    pattern = re.compile(f"({seed})({pam_pattern})")
    for m in pattern.finditer(genome_seq):
        seed_start = m.start()
        ot_start = seed_start - (len(guide) - seed_length)
        if ot_start < 0:
            continue
        candidate = genome_seq[ot_start:seed_start + seed_length]
        candidate_pam = genome_seq[m.start(2):m.end(2)]

        mismatches = hamming_distance(guide, candidate)
        if mismatches <= max_mismatches:
            off_targets.append({
                "sequence": candidate,
                "pam": candidate_pam,
                "chromosome": "chrX",  # placeholder
                "position": ot_start,
                "strand": "+",
                "mismatches": mismatches,
            })

    return off_targets


def _bowtie_search(
    guide: str, genome_index: str, max_mismatches: int, pam: str
) -> list[dict]:
    """Delegate large-genome search to Bowtie (requires bowtie binary)."""
    # Placeholder — real implementation would:
    # 1. Write guide + NGG/NAG variants to FASTA
    # 2. Call: bowtie -v {max_mismatches} -a --best {index} reads.fa
    # 3. Parse SAM output
    raise NotImplementedError(
        "Large-genome search requires bowtie. "
        "Install via `conda install -c bioconda bowtie` and retry."
    )
