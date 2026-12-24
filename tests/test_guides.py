import random
import re

import pytest

from crisprkit.guides import find_guides
from crisprkit.nucleases import get_nuclease
from crisprkit.sequence import iupac_regex, reverse_complement

PROTO = "GACGTTACCGATAGCTAGCA"  # 20 nt, 50% GC


def test_single_forward_site():
    seq = "ACGTAC" + PROTO + "TGG" + "ACGTAC"
    forward = [g for g in find_guides(seq, "SpCas9") if g.strand == "+"]
    assert len(forward) == 1
    g = forward[0]
    assert g.protospacer == PROTO
    assert g.pam == "TGG"
    assert (g.start, g.end) == (6, 26)
    assert g.cut_site == 23  # 3 bp upstream of the PAM
    assert seq[g.start : g.cut_site] == PROTO[:17]
    assert g.gc == pytest.approx(0.5)


def test_reverse_strand_site():
    forward_seq = reverse_complement("ACGTAC" + PROTO + "TGG" + "ACGTAC")
    matches = [g for g in find_guides(forward_seq, "SpCas9") if g.protospacer == PROTO]
    assert len(matches) == 1
    g = matches[0]
    assert g.strand == "-"
    assert g.pam == "TGG"
    assert reverse_complement(forward_seq[g.start : g.end]) == PROTO
    assert reverse_complement(forward_seq[g.pam_start : g.pam_end]) == "TGG"
    assert g.cut_site == g.start + 3


def test_cas12a_five_prime_pam():
    proto = "ACGTACGATCGATCGTAGCTAGC"  # 23 nt
    seq = "GG" + "TTTA" + proto + "CC"
    guides = [g for g in find_guides(seq, "Cas12a") if g.strand == "+"]
    assert len(guides) == 1
    g = guides[0]
    assert g.protospacer == proto
    assert g.pam == "TTTA"
    assert g.start == 6
    assert g.cut_site == 6 + 18


def test_sites_running_off_the_end_are_skipped():
    assert find_guides("ACGTACGGT", "SpCas9") == []


def test_boundaries_are_exact_for_three_prime_pam():
    # protospacer flush with the start of the sequence is allowed ...
    fits = [g for g in find_guides(PROTO + "TGG", "SpCas9") if g.strand == "+"]
    assert [(g.start, g.end) for g in fits] == [(0, 20)]
    # ... but one base short is not
    assert not [g for g in find_guides(PROTO[1:] + "TGG", "SpCas9") if g.strand == "+"]


def test_boundaries_are_exact_for_five_prime_pam():
    proto = "ACGTACGATCGATCGTAGCTAGC"  # 23 nt
    fits = [g for g in find_guides("TTTA" + proto, "Cas12a") if g.strand == "+"]
    assert [(g.start, g.end) for g in fits] == [(4, 27)]
    assert not [g for g in find_guides("TTTA" + proto[:-1], "Cas12a") if g.strand == "+"]


def test_n_in_protospacer_is_skipped():
    seq = "ACGTAC" + PROTO[:10] + "N" + PROTO[11:] + "TGG" + "ACGTAC"
    assert not [g for g in find_guides(seq, "SpCas9") if g.strand == "+"]


def test_overlapping_pams_are_all_found():
    # "TGGG" contains two overlapping NGG PAMs (TGG and GGG)
    seq = "A" * 20 + "TGGG" + "A" * 5
    pams = sorted(g.pam for g in find_guides(seq, "SpCas9") if g.strand == "+")
    assert pams == ["GGG", "TGG"]


@pytest.mark.parametrize("name", ["SpCas9", "SpCas9-NG", "SaCas9", "Cas12a"])
def test_invariants_on_random_sequence(name):
    nuc = get_nuclease(name)
    rng = random.Random(1)
    seq = "".join(rng.choice("ACGT") for _ in range(3000))
    guides = find_guides(seq, nuc)
    assert guides
    pam_re = re.compile(iupac_regex(nuc.pam))
    for g in guides:
        fwd = seq[g.start : g.end]
        pam_fwd = seq[g.pam_start : g.pam_end]
        if g.strand == "+":
            assert g.protospacer == fwd and g.pam == pam_fwd
        else:
            assert g.protospacer == reverse_complement(fwd)
            assert g.pam == reverse_complement(pam_fwd)
        assert len(g.protospacer) == nuc.guide_length
        assert pam_re.fullmatch(g.pam)
        assert g.start < g.cut_site < g.end

        # PAM sits right next to the protospacer, on the correct side
        if nuc.pam_side == "3prime":
            assert (g.pam_start == g.end) if g.strand == "+" else (g.pam_end == g.start)
            assert g.cut_site == (g.end - nuc.cut_offset if g.strand == "+" else g.start + nuc.cut_offset)
        else:
            assert (g.pam_end == g.start) if g.strand == "+" else (g.pam_start == g.end)
            assert g.cut_site == (g.start + nuc.cut_offset if g.strand == "+" else g.end - nuc.cut_offset)


def test_guides_are_sorted_by_position():
    rng = random.Random(7)
    seq = "".join(rng.choice("ACGT") for _ in range(500))
    guides = find_guides(seq)
    assert [(g.start, g.strand) for g in guides] == sorted((g.start, g.strand) for g in guides)


def test_guide_name():
    seq = "ACGTAC" + PROTO + "TGG" + "ACGTAC"
    g = [g for g in find_guides(seq, "SpCas9", seq_id="gene") if g.strand == "+"][0]
    assert g.name == "gene_7-26(+)"


def test_unknown_nuclease():
    with pytest.raises(ValueError):
        get_nuclease("Cas99")
    assert get_nuclease("spcas9").name == "SpCas9"
    assert get_nuclease("cpf1").name == "Cas12a"
