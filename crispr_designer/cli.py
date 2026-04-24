"""
Command-line interface for CRISPR guide RNA design.

Usage:
    crispr-design --fasta target.fa --cas cas9 --output guides.tsv
    crispr-design --fasta target.fa --cas cpf1 --genome hg38 --output guides.tsv
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from .cas_variants import CAS_VARIANTS
from .designer import GuideDesigner

logger = logging.getLogger(__name__)
logging.basicConfig(level=logging.INFO, format="%(asctime)s | %(levelname)s | %(message)s")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Design CRISPR guide RNAs with on-target and off-target scoring."
    )
    parser.add_argument("--fasta", required=True, type=Path, help="Target FASTA file")
    parser.add_argument(
        "--cas",
        choices=list(CAS_VARIANTS.keys()),
        default="cas9",
        help="Cas variant (default: cas9)",
    )
    parser.add_argument(
        "--genome",
        type=Path,
        help="Path to genome FASTA or BWA/bowtie2 index for off-target search",
    )
    parser.add_argument(
        "--max-off-targets",
        type=int,
        default=100,
        help="Maximum off-targets to report per guide (default: 100)",
    )
    parser.add_argument(
        "--min-on-target",
        type=float,
        default=0.4,
        help="Minimum on-target score to keep (default: 0.4)",
    )
    parser.add_argument(
        "--max-off-target-cfd",
        type=float,
        default=0.2,
        help="Maximum off-target CFD sum to keep (default: 0.2)",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("guides.tsv"),
        help="Output TSV file (default: guides.tsv)",
    )
    parser.add_argument(
        "--top",
        type=int,
        default=10,
        help="Report top N guides ranked by composite score",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    if not args.fasta.exists():
        logger.error(f"FASTA not found: {args.fasta}")
        sys.exit(1)

    cas = CAS_VARIANTS[args.cas]
    logger.info(f"Using Cas variant: {cas.name} (PAM={cas.pam}, spacer={cas.spacer_length}nt)")

    designer = GuideDesigner(cas=cas, genome_path=args.genome)
    logger.info(f"Scanning {args.fasta} for guide sites...")

    guides = designer.design(
        fasta=args.fasta,
        min_on_target=args.min_on_target,
        max_off_target_cfd=args.max_off_target_cfd,
        max_off_targets=args.max_off_targets,
    )

    logger.info(f"Found {len(guides)} candidate guides; ranking...")
    ranked = designer.rank(guides)[: args.top]

    # Write TSV
    with open(args.output, "w") as f:
        f.write(
            "rank\tsequence\tpam\tstrand\tstart\tend\t"
            "on_target_score\toff_target_count\tcfd_sum\tcomposite_score\n"
        )
        for i, g in enumerate(ranked, 1):
            f.write(
                f"{i}\t{g.sequence}\t{g.pam}\t{g.strand}\t{g.start}\t{g.end}\t"
                f"{g.on_target_score:.3f}\t{len(g.off_targets)}\t"
                f"{g.cfd_sum:.3f}\t{g.composite_score:.3f}\n"
            )

    logger.info(f"Wrote top {len(ranked)} guides to {args.output}")


if __name__ == "__main__":
    main()
