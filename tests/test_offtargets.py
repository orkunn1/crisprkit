import random

import pytest

from crisprkit.fasta import FastaRecord
from crisprkit.offtargets import (
    MIT_WEIGHTS,
    OffTargetHit,
    aggregate_specificity,
    count_by_mismatch,
    drop_on_target,
    find_off_targets,
    mit_hit_score,
)
from crisprkit.sequence import reverse_complement

GUIDE = "GACGTTACCGATAGCTAGCA"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def mutate(seq, positions):
    chars = list(seq)
    for p in positions:
        chars[p] = COMP[chars[p]]
    return "".join(chars)


def test_weights_shape_and_seed_bias():
    assert len(MIT_WEIGHTS) == 20
    assert all(0.0 <= w < 1.0 for w in MIT_WEIGHTS)
    # PAM-proximal half must matter more than the PAM-distal half
    assert sum(MIT_WEIGHTS[10:]) > sum(MIT_WEIGHTS[:10])


def test_mit_hit_score_structure():
    assert mit_hit_score(GUIDE, GUIDE) == 100.0

    one = mutate(GUIDE, [19])
    assert mit_hit_score(GUIDE, one) == pytest.approx(100 * (1 - MIT_WEIGHTS[19]))

    # two mismatches at the extremes: product of weights * distance term (=1 at gap 19) * 1/4
    two = mutate(GUIDE, [0, 19])
    expected = (1 - MIT_WEIGHTS[0]) * (1 - MIT_WEIGHTS[19]) * 1.0 * 0.25 * 100
    assert mit_hit_score(GUIDE, two) == pytest.approx(expected)

    # adjacent mismatches (mean gap 1): distance term = 1 / (((19 - 1) / 19) * 4 + 1)
    clustered = mutate(GUIDE, [14, 15])
    expected = (1 - MIT_WEIGHTS[14]) * (1 - MIT_WEIGHTS[15]) / (((19 - 1) / 19) * 4 + 1) * 0.25 * 100
    assert mit_hit_score(GUIDE, clustered) == pytest.approx(expected)

    # three mismatches: mean gap = (last - first) / (m - 1)
    three = mutate(GUIDE, [2, 8, 18])
    mean_gap = (18 - 2) / 2
    expected3 = (
        (1 - MIT_WEIGHTS[2]) * (1 - MIT_WEIGHTS[8]) * (1 - MIT_WEIGHTS[18])
        / (((19 - mean_gap) / 19) * 4 + 1)
        / 9
        * 100
    )
    assert mit_hit_score(GUIDE, three) == pytest.approx(expected3)

    # more mismatches never score higher than fewer in this example
    assert mit_hit_score(GUIDE, GUIDE) > mit_hit_score(GUIDE, one) > mit_hit_score(GUIDE, two)


def test_mit_hit_score_requires_20mers():
    with pytest.raises(ValueError):
        mit_hit_score("ACGT", "ACGT")


def hit(n_mm, score):
    return OffTargetHit("s", "+", 0, 20, GUIDE, "TGG", tuple(range(n_mm)), score)


def test_aggregate_specificity():
    assert aggregate_specificity([]) == pytest.approx(100.0)
    # the single perfect hit is the on-target and is ignored
    assert aggregate_specificity([hit(0, 100.0)]) == pytest.approx(100.0)
    # a second perfect match is a real off-target: 100*100/(100+100) = 50
    assert aggregate_specificity([hit(0, 100.0), hit(0, 100.0)]) == pytest.approx(50.0)
    assert aggregate_specificity([hit(2, 10.0)], exclude_on_target=False) == pytest.approx(10000 / 110)
    assert aggregate_specificity([hit(1, None)]) is None


def test_drop_and_count():
    hits = [hit(0, 100.0), hit(1, 40.0), hit(1, 30.0), hit(3, 1.0)]
    assert len(drop_on_target(hits)) == 3
    assert count_by_mismatch(hits, 3) == (0, 2, 0, 1)
    assert count_by_mismatch(hits, 3, exclude_on_target=False) == (1, 2, 0, 1)


def make_reference(site, pam="CGG"):
    return FastaRecord("ref", "", "TTAACC" + site + pam + "GGTTAA")


def test_find_off_target_forward_strand():
    site = mutate(GUIDE, [2, 10])
    ref = make_reference(site)
    hits = find_off_targets(GUIDE, [ref], "SpCas9", max_mismatches=3)
    assert len(hits) == 1
    h = hits[0]
    assert h.mismatches == (2, 10)
    assert h.strand == "+" and h.start == 6 and h.end == 26
    assert h.pam == "CGG"
    assert h.annotated_site()[2].islower() and h.annotated_site()[10].islower()
    assert h.mit_score is not None and 0 < h.mit_score < 100


def test_max_mismatches_and_pam_are_respected():
    ref = make_reference(mutate(GUIDE, [2, 10]))
    assert find_off_targets(GUIDE, [ref], "SpCas9", max_mismatches=1) == []
    bad_pam = make_reference(mutate(GUIDE, [2, 10]), pam="CAG")
    assert find_off_targets(GUIDE, [bad_pam], "SpCas9", max_mismatches=3) == []
    assert len(find_off_targets(GUIDE, [bad_pam], "SpCas9", max_mismatches=3, extra_pams=["NAG"])) == 1


def test_find_off_target_reverse_strand():
    site = mutate(GUIDE, [4, 12, 17])
    ref = make_reference(site)
    rc_ref = FastaRecord("rc", "", reverse_complement(ref.sequence))
    hits = find_off_targets(GUIDE, [rc_ref], "SpCas9", max_mismatches=3)
    assert len(hits) == 1
    h = hits[0]
    assert h.strand == "-"
    assert h.site == site
    assert reverse_complement(rc_ref.sequence[h.start : h.end]) == site


def test_guide_length_is_validated():
    with pytest.raises(ValueError):
        find_off_targets("ACGT", [make_reference(GUIDE)], "SpCas9")


def test_matches_naive_scan_on_random_reference():
    rng = random.Random(3)
    seq = "".join(rng.choice("ACGT") for _ in range(4000))
    # plant a few near-copies so the result is not trivially empty
    for pos, muts in ((500, [3]), (1500, [1, 7]), (2500, [0, 10, 18])):
        seq = seq[:pos] + mutate(GUIDE, muts) + "AGG" + seq[pos + 23 :]
    ref = FastaRecord("r", "", seq)
    k = 3

    hits = find_off_targets(GUIDE, [ref], "SpCas9", max_mismatches=k)
    got = {(h.start, h.n_mismatches) for h in hits if h.strand == "+"}

    expected = set()
    for i in range(len(seq) - 22):
        proto, pam = seq[i : i + 20], seq[i + 20 : i + 23]
        if pam[1:] != "GG":
            continue
        n = sum(a != b for a, b in zip(GUIDE, proto))
        if n <= k:
            expected.add((i, n))
    assert got == expected
    assert {500, 1500, 2500} <= {start for start, _ in got}
