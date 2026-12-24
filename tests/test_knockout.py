import pytest

from crisprkit.fasta import FastaRecord
from crisprkit.knockout import analyze_cut, rank_knockout_guides, validate_cds

CDS = "ATG" + "GCT" * 40 + "TAA"  # 126 nt, 42 codons


def test_validate_cds():
    validate_cds(CDS)
    with pytest.raises(ValueError):
        validate_cds(CDS + "A")  # length
    with pytest.raises(ValueError):
        validate_cds("GCT" + CDS[3:])  # no ATG
    with pytest.raises(ValueError):
        validate_cds(CDS[:-3] + "GCT")  # no stop
    with pytest.raises(ValueError):
        validate_cds("ATG" + "GCT" * 3 + "TAA" + "GCT" * 3 + "TAA")  # internal stop


def test_event_count_and_frame_logic():
    report = analyze_cut(CDS, 63, max_deletion=12, max_insertion=2)
    # sum_{d=1..12} (d + 1) deletion windows + 4 one-base + 16 two-base insertions
    assert report.n_events == 110
    for a in report.alleles:
        net = -a.size if a.kind == "deletion" else a.size
        assert a.frameshift == (net % 3 != 0)
    assert 0.0 <= report.frameshift_fraction <= 1.0
    assert report.lof_fraction >= max(report.frameshift_fraction, report.ptc_fraction) - 1e-12
    assert report.cut_aa == 21  # base 63 is the last base of codon 21
    assert report.cut_fraction == pytest.approx(0.5)


def test_in_frame_deletion_is_not_premature():
    report = analyze_cut(CDS, 63)
    in_frame = [a for a in report.alleles if a.kind == "deletion" and a.size == 3]
    assert in_frame
    assert all(not a.frameshift and not a.premature_stop for a in in_frame)


def test_insertion_creating_a_stop_codon_is_detected():
    cds = "ATG" + "AAA" + "GCT" * 10 + "TAA"
    report = analyze_cut(cds, 3, max_deletion=1, max_insertion=2)
    ta = [a for a in report.alleles if a.kind == "insertion" and a.inserted == "TA"]
    assert len(ta) == 1
    assert ta[0].frameshift and ta[0].premature_stop
    assert ta[0].ptc_aa == 2  # ATG TAA ...
    assert any("first 10 codons" in w for w in report.warnings)


def test_warning_for_cut_near_the_3_prime_end():
    report = analyze_cut(CDS, len(CDS) - 6)
    assert any("last 20%" in w for w in report.warnings)
    assert not analyze_cut(CDS, 63).warnings


def test_microhomology_model_reweights_deletions():
    uniform = analyze_cut(CDS, 63, model="uniform")
    micro = analyze_cut(CDS, 63, model="microhomology")
    assert sum(a.weight for a in uniform.alleles) == pytest.approx(uniform.n_events)
    assert sum(a.weight for a in micro.alleles) > micro.n_events  # GCT repeats = lots of microhomology


def test_invalid_arguments():
    with pytest.raises(ValueError):
        analyze_cut(CDS, 0)
    with pytest.raises(ValueError):
        analyze_cut(CDS, 63, model="bogus")


def test_rank_knockout_guides_on_example():
    from pathlib import Path

    from crisprkit.fasta import read_fasta

    example = Path(__file__).resolve().parent.parent / "examples" / "example_cds.fa"
    record = read_fasta(str(example))[0]
    ranked = rank_knockout_guides(record, "SpCas9")
    assert ranked
    priorities = [c.priority for c in ranked]
    assert priorities == sorted(priorities, reverse=True)
    for c in ranked:
        assert 0 < c.guide.cut_site < len(record.sequence)


def test_rank_rejects_non_cds():
    with pytest.raises(ValueError):
        rank_knockout_guides(FastaRecord("x", "", "ACGT" * 20), "SpCas9")
