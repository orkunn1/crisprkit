import re

import pytest

from crisprkit.sequence import (
    CODON_TABLE,
    STOP_CODONS,
    clean_sequence,
    gc_content,
    has_hairpin,
    iupac_regex,
    longest_run,
    reverse_complement,
    translate,
)


def test_reverse_complement_basic():
    assert reverse_complement("ATGC") == "GCAT"
    assert reverse_complement("AACCGGTT") == "AACCGGTT"  # palindromic
    assert reverse_complement(reverse_complement("GATTACA")) == "GATTACA"


def test_reverse_complement_iupac():
    assert reverse_complement("NGG") == "CCN"
    assert reverse_complement("TTTV") == "BAAA"


def test_gc_content():
    assert gc_content("") == 0.0
    assert gc_content("ACGT") == pytest.approx(0.5)
    assert gc_content("ggcc") == pytest.approx(1.0)
    assert gc_content("AATT") == 0.0


def test_clean_sequence():
    assert clean_sequence(" acgu 12\nn ") == "ACGTN"
    with pytest.raises(ValueError):
        clean_sequence("ACGTX")


def test_longest_run():
    assert longest_run("") == 0
    assert longest_run("AATTTTCG") == 4
    assert longest_run("AATTTTCGGG", base="G") == 3
    assert longest_run("AATTTTCGGG", base="A") == 2


def test_has_hairpin():
    assert has_hairpin("GGGGAAAACCCC")  # GGGG ... CCCC with a 4-nt loop
    assert not has_hairpin("ACACACACACAC")
    assert not has_hairpin("GGGGCCCC")  # no room for a loop


def test_translate_and_codon_table():
    assert len(CODON_TABLE) == 64
    assert STOP_CODONS == {"TAA", "TAG", "TGA"}
    assert translate("ATGGCTTAA") == "MA*"
    assert translate("ATGGCTTAAGGG", to_stop=True) == "MA"
    assert translate("ATGNNNGCT") == "MXA"
    assert translate("ATGGC") == "M"  # trailing partial codon ignored


def test_iupac_regex():
    rx = re.compile(iupac_regex("NGG"))
    assert rx.fullmatch("AGG") and rx.fullmatch("TGG")
    assert not rx.fullmatch("AGA")
    assert not rx.fullmatch("NGG")  # N in data never matches
    with pytest.raises(ValueError):
        iupac_regex("NGX")
