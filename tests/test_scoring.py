import pytest

from crisprkit.scoring import score_guide

GOOD = "GACGTTACCGATAGCTAGCA"  # 50% GC, no flags


def test_clean_guide_scores_100():
    score, flags = score_guide(GOOD)
    assert score == 100.0
    assert flags == []


def test_three_prime_t_is_penalised():
    score, _ = score_guide(GOOD[:-1] + "T")
    assert score == pytest.approx(92.0)


def test_poly_t_terminator_is_flagged():
    score, flags = score_guide("ACGTTTTACGCGATCAGCTA")
    assert any("TTTT" in f for f in flags)
    assert score <= 60


def test_low_gc_is_flagged():
    score, flags = score_guide("AATATAAATATAAATATAAT")
    assert any("low GC" in f for f in flags)
    assert score < 50


def test_high_gc_is_flagged():
    score, flags = score_guide("GCCGCGGCCGCGGCGCCGGC")
    assert any("high GC" in f for f in flags)


def test_homopolymer_and_gggg():
    _, flags = score_guide("ACGTACGGGGGATCGATCGA")
    assert any("homopolymer" in f for f in flags)
    assert "GGGG" in flags


def test_score_is_bounded():
    for seq in ("TTTTTTTTTTTTTTTTTTTT", "GGGGGGGGGGGGGGGGGGGG", GOOD):
        score, _ = score_guide(seq)
        assert 0.0 <= score <= 100.0
