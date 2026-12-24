"""Minimal FASTA reader/writer (no Biopython needed)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import IO, Iterable, Iterator, List

from .sequence import clean_sequence


@dataclass(frozen=True)
class FastaRecord:
    """One FASTA entry: first header token = ``id``, remainder = ``description``."""

    id: str
    description: str
    sequence: str

    def __len__(self) -> int:
        return len(self.sequence)


def _make_record(header: str, chunks: List[str], ordinal: int) -> FastaRecord:
    parts = header.split(None, 1)
    rec_id = parts[0] if parts else f"record{ordinal}"
    description = parts[1] if len(parts) > 1 else ""
    sequence = clean_sequence("".join(chunks))
    if not sequence:
        raise ValueError(f"FASTA record {rec_id!r} has no sequence")
    return FastaRecord(rec_id, description, sequence)


def parse_fasta(lines: Iterable[str]) -> Iterator[FastaRecord]:
    """Parse FASTA text given as an iterable of lines (file handle, list, ...)."""
    header = None
    chunks: List[str] = []
    ordinal = 0
    for lineno, raw in enumerate(lines, 1):
        line = raw.strip()
        if not line or line.startswith(";"):
            continue
        if line.startswith(">"):
            if header is not None:
                yield _make_record(header, chunks, ordinal)
            ordinal += 1
            header = line[1:].strip()
            chunks = []
        else:
            if header is None:
                raise ValueError(f"line {lineno}: sequence data before the first '>' header")
            chunks.append(line)
    if header is not None:
        yield _make_record(header, chunks, ordinal)


def parse_fasta_string(text: str) -> List[FastaRecord]:
    """Convenience wrapper: parse FASTA held in a string."""
    return list(parse_fasta(text.splitlines()))


def read_fasta(path: str) -> List[FastaRecord]:
    """Read all records from a FASTA file. Raises ``ValueError`` if it has none."""
    with open(path, encoding="utf-8") as handle:
        records = list(parse_fasta(handle))
    if not records:
        raise ValueError(f"No FASTA records found in {path}")
    return records


def write_fasta(records: Iterable[FastaRecord], handle: IO[str], width: int = 70) -> None:
    """Write records to an open text handle, wrapping sequence lines at ``width``."""
    for rec in records:
        header = rec.id if not rec.description else f"{rec.id} {rec.description}"
        handle.write(f">{header}\n")
        for i in range(0, len(rec.sequence), width):
            handle.write(rec.sequence[i : i + width] + "\n")
