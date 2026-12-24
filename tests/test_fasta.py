import io

import pytest

from crisprkit.fasta import FastaRecord, parse_fasta_string, read_fasta, write_fasta

TEXT = """\
; a comment
>seq1 first sequence
ACGT
acgt

>seq2
GGGG
CCCC
"""


def test_parse_multi_record():
    records = parse_fasta_string(TEXT)
    assert [r.id for r in records] == ["seq1", "seq2"]
    assert records[0].description == "first sequence"
    assert records[0].sequence == "ACGTACGT"
    assert records[1].description == ""
    assert records[1].sequence == "GGGGCCCC"
    assert len(records[1]) == 8


def test_sequence_before_header_is_an_error():
    with pytest.raises(ValueError):
        parse_fasta_string("ACGT\n>x\nACGT")


def test_empty_record_is_an_error():
    with pytest.raises(ValueError):
        parse_fasta_string(">x\n>y\nACGT")


def test_invalid_characters_are_an_error():
    with pytest.raises(ValueError):
        parse_fasta_string(">x\nACGTZZ")


def test_roundtrip_and_wrapping():
    rec = FastaRecord("a", "desc here", "ACGT" * 40)
    buffer = io.StringIO()
    write_fasta([rec], buffer, width=50)
    lines = buffer.getvalue().splitlines()
    assert lines[0] == ">a desc here"
    assert all(len(line) <= 50 for line in lines[1:])
    assert parse_fasta_string(buffer.getvalue()) == [rec]


def test_read_fasta_empty_file(tmp_path):
    path = tmp_path / "empty.fa"
    path.write_text("")
    with pytest.raises(ValueError):
        read_fasta(str(path))


def test_read_fasta(tmp_path):
    path = tmp_path / "x.fa"
    path.write_text(TEXT)
    assert len(read_fasta(str(path))) == 2
