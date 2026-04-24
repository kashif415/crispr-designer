"""Smoke tests for crispr-designer."""

import pytest


def test_imports():
    from crispr_designer import GuideDesigner, CAS_VARIANTS, doench2016_score, cfd_score

    assert GuideDesigner is not None
    assert "cas9" in CAS_VARIANTS


def test_cas_variants_have_expected_fields():
    from crispr_designer import CAS_VARIANTS

    for name, variant in CAS_VARIANTS.items():
        assert variant.name
        assert variant.pam
        assert variant.spacer_length > 0


def test_doench2016_returns_float_in_range():
    from crispr_designer.scoring.doench2016 import doench2016_score

    # 30-nt sequence (4nt upstream + 20nt guide + 3nt PAM + 3nt downstream)
    seq = "AAAAGCTGAGTCCGTATCGTACGTAGTCGAAA"
    score = doench2016_score(seq[:30])
    assert isinstance(score, float)
    assert 0.0 <= score <= 1.0


def test_cfd_score_perfect_match_is_one():
    from crispr_designer.scoring.cfd import cfd_score

    guide = "GCTGAGTCCGTATCGTACGT"
    score = cfd_score(guide, guide, pam="AGG")
    assert score == pytest.approx(1.0, abs=1e-6)


def test_cfd_score_mismatch_decreases():
    from crispr_designer.scoring.cfd import cfd_score

    guide = "GCTGAGTCCGTATCGTACGT"
    mismatch = "CCTGAGTCCGTATCGTACGT"  # 1 mismatch
    assert cfd_score(guide, mismatch, pam="AGG") < 1.0
