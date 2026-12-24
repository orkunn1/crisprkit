"""Low-level DNA helpers (pure standard library)."""

from __future__ import annotations

import re
from typing import Optional

# Complement table covering the full IUPAC alphabet.
_COMPLEMENT = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
)

#: IUPAC nucleotide codes -> the concrete bases they stand for.
IUPAC_CODES = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "AG",
    "Y": "CT",
    "S": "CG",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}

_VALID_DNA = re.compile(r"^[ACGTN]*$")


def clean_sequence(seq: str) -> str:
    """Normalise a DNA string.

    Upper-cases, removes whitespace and digits (as found in GenBank-style
    listings), converts ``U`` to ``T`` and rejects anything that is not
    ``A, C, G, T`` or ``N``.
    """
    cleaned = re.sub(r"[\s\d]", "", seq).upper().replace("U", "T")
    if not _VALID_DNA.match(cleaned):
        bad = "".join(sorted(set(cleaned) - set("ACGTN")))
        raise ValueError(f"Invalid character(s) in DNA sequence: {bad!r}")
    return cleaned


def reverse_complement(seq: str) -> str:
    """Reverse complement of a DNA string (IUPAC-aware)."""
    return seq.translate(_COMPLEMENT)[::-1]


def gc_content(seq: str) -> float:
    """Fraction of G/C bases (0.0 for an empty string)."""
    if not seq:
        return 0.0
    s = seq.upper()
    return (s.count("G") + s.count("C")) / len(s)


def iupac_regex(pattern: str) -> str:
    """Translate an IUPAC pattern such as ``NGG`` into a regex character-class string.

    ``N`` expands to ``[ACGT]`` – it never matches a literal ``N`` in the data,
    so sites overlapping ambiguous bases are skipped automatically.
    """
    try:
        return "".join("[" + IUPAC_CODES[c] + "]" for c in pattern.upper())
    except KeyError as exc:
        raise ValueError(f"Invalid IUPAC code in pattern {pattern!r}: {exc}") from None


def longest_run(seq: str, base: Optional[str] = None) -> int:
    """Length of the longest homopolymer run (optionally restricted to ``base``)."""
    best = run = 0
    prev = ""
    for ch in seq:
        run = run + 1 if ch == prev else 1
        prev = ch
        if base is None or ch == base:
            best = max(best, run)
    return best


def has_hairpin(seq: str, stem: int = 4, min_loop: int = 3) -> bool:
    """True if ``seq`` can fold back on itself with a ``stem``-bp perfect stem.

    A very crude proxy for guide-internal secondary structure: some k-mer must
    have its reverse complement further downstream, separated by at least
    ``min_loop`` unpaired bases.
    """
    for i in range(len(seq) - stem + 1):
        rc = reverse_complement(seq[i : i + stem])
        if seq.find(rc, i + stem + min_loop) != -1:
            return True
    return False


# ---------------------------------------------------------------------------
# Translation (standard genetic code, NCBI table 1)
# ---------------------------------------------------------------------------

_BASES = "TCAG"
_AMINO_ACIDS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"

CODON_TABLE = {
    a + b + c: _AMINO_ACIDS[16 * i + 4 * j + k]
    for i, a in enumerate(_BASES)
    for j, b in enumerate(_BASES)
    for k, c in enumerate(_BASES)
}

STOP_CODONS = frozenset(c for c, aa in CODON_TABLE.items() if aa == "*")


def translate(cds: str, to_stop: bool = False) -> str:
    """Translate a coding sequence. Codons containing ``N`` become ``X``.

    A trailing partial codon is ignored. With ``to_stop=True`` translation ends
    at (and excludes) the first stop codon; otherwise stops are written as ``*``.
    """
    protein = []
    for i in range(0, len(cds) - len(cds) % 3, 3):
        aa = CODON_TABLE.get(cds[i : i + 3], "X")
        if aa == "*" and to_stop:
            break
        protein.append(aa)
    return "".join(protein)
