import json
from pathlib import Path

import pytest

from crisprkit.cli import main
from crisprkit.design import design_guides
from crisprkit.fasta import read_fasta

EXAMPLES = Path(__file__).resolve().parent.parent / "examples"
CDS_FA = str(EXAMPLES / "example_cds.fa")
REF_FA = str(EXAMPLES / "example_reference.fa")


@pytest.fixture(scope="module")
def records():
    return read_fasta(CDS_FA)


@pytest.fixture(scope="module")
def reference():
    return read_fasta(REF_FA)


def test_design_without_reference_has_no_specificity(records):
    guides = design_guides(records)
    assert guides
    assert all(g.specificity is None and g.offtarget_counts is None for g in guides)
    scores = [g.score for g in guides]
    assert scores == sorted(scores, reverse=True)


def test_gc_filter(records):
    guides = design_guides(records, min_gc=0.6)
    assert guides
    assert all(g.gc >= 0.6 for g in guides)


def test_sort_by_position(records):
    guides = design_guides(records, sort_by="position")
    keys = [(g.start, g.strand) for g in guides]
    assert keys == sorted(keys)
    with pytest.raises(ValueError):
        design_guides(records, sort_by="nonsense")


def test_design_with_reference_scores_specificity(records, reference):
    guides = design_guides(records, reference=reference, offtarget_top=0, max_mismatches=3)
    assert all(g.specificity is not None for g in guides)
    assert all(0 < g.specificity <= 100 for g in guides)
    # at least one guide shares a site with the diverged paralog in the reference
    assert any(sum(g.offtarget_counts) > 0 for g in guides)
    ranked = [g.specificity for g in guides]
    assert max(ranked) == pytest.approx(100.0)


def test_target_absent_counts_perfect_match_as_offtarget(records, reference):
    guides = design_guides(
        records, reference=reference, offtarget_top=0, target_in_reference=False
    )
    # the reference contains the target locus, so every guide has a perfect hit
    assert all(g.offtarget_counts[0] >= 1 for g in guides)
    assert all(g.specificity <= 50.0 + 1e-9 for g in guides)


def test_offtarget_top_limits_evaluated_guides(records, reference):
    guides = design_guides(records, reference=reference, offtarget_top=5)
    assert sum(g.specificity is not None for g in guides) == 5
    # evaluated guides are listed first
    assert all(g.specificity is not None for g in guides[:5])


def test_include_nag_only_for_spcas9(records, reference):
    with pytest.raises(ValueError):
        design_guides(records, "Cas12a", reference=reference, include_nag=True)


# ----------------------------------------------------------------------- CLI

def run(capsys, *argv):
    rc = main(list(argv))
    captured = capsys.readouterr()
    return rc, captured.out, captured.err


def test_cli_design_json(capsys):
    rc, out, _ = run(capsys, "design", CDS_FA, "--top", "3", "--format", "json")
    data = json.loads(out)
    assert rc == 0 and len(data) == 3
    assert {"protospacer", "pam", "score", "cut_after_nt", "guide_id"} <= set(data[0])


def test_cli_design_table_and_csv(capsys):
    rc, out, err = run(capsys, "design", CDS_FA, "--top", "2")
    assert rc == 0 and "protospacer" in out and "candidate guide" in err
    rc, out, _ = run(capsys, "design", CDS_FA, "--top", "2", "--format", "csv")
    assert out.splitlines()[0].startswith("rank,guide_id")
    assert len(out.splitlines()) == 3


def test_cli_design_writes_output_file(capsys, tmp_path):
    target = tmp_path / "guides.csv"
    rc, out, _ = run(capsys, "design", CDS_FA, "--format", "csv", "-o", str(target))
    assert rc == 0 and out == ""
    assert target.read_text().startswith("rank,guide_id")


def test_cli_offtargets_finds_the_target_locus(capsys):
    _, out, _ = run(capsys, "design", CDS_FA, "--top", "1", "--format", "json")
    guide = json.loads(out)[0]["protospacer"]
    rc, out, err = run(capsys, "offtargets", "-g", guide, "-r", REF_FA, "--format", "json")
    hits = json.loads(out)
    assert rc == 0
    assert any(h["n_mismatches"] == 0 and h["seq_id"] == "target_locus" for h in hits)
    assert "specificity" in err


def test_cli_knockout_json(capsys):
    rc, out, _ = run(capsys, "knockout", CDS_FA, "--top", "3", "--format", "json")
    data = json.loads(out)
    assert rc == 0 and len(data) == 3
    assert {"lof_percent", "cut_aa", "priority"} <= set(data[0])
    assert data[0]["priority"] >= data[1]["priority"] >= data[2]["priority"]


def test_cli_knockout_rejects_non_cds(capsys, tmp_path):
    bad = tmp_path / "bad.fa"
    bad.write_text(">x\n" + "ACGT" * 30 + "\n")
    rc, _, err = run(capsys, "knockout", str(bad))
    assert rc == 2 and "error" in err


def test_cli_nucleases_and_errors(capsys):
    rc, out, _ = run(capsys, "nucleases")
    assert rc == 0 and "SpCas9" in out and "Cas12a" in out
    rc, _, err = run(capsys, "design", "does_not_exist.fa")
    assert rc == 2 and "error" in err
    rc, _, err = run(capsys, "design", CDS_FA, "-n", "Cas99")
    assert rc == 2 and "Unknown nuclease" in err
