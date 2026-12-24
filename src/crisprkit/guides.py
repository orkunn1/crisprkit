"""Finding PAM sites and extracting guide RNA candidates."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Iterator, List, NamedTuple, Optional, Sequence, Tuple, Union

from .nucleases import Nuclease, get_nuclease
from .sequence import gc_content, iupac_regex, reverse_complement


class Site(NamedTuple):
    """A protospacer + PAM pair located on one strand of a sequence.

    All coordinates are 0-based, half-open and always expressed on the
    **forward** strand of the sequence that was scanned. ``protospacer`` and
    ``pam`` are written 5'->3' on the strand that carries them, i.e. the
    protospacer string is exactly the guide's DNA-letter spacer.

    ``cut_site`` is a boundary index: the cut falls between forward positions
    ``cut_site - 1`` and ``cut_site``; equivalently, ``cut_site`` bases lie 5' of
    the cut (the 1-based position of the last base before the cut).
    """

    strand: str
    start: int
    end: int
    pam_start: int
    pam_end: int
    cut_site: int
    protospacer: str
    pam: str


def iter_sites(
    seq: str,
    nuclease: Union[str, Nuclease],
    pam_patterns: Optional[Sequence[str]] = None,
) -> Iterator[Site]:
    """Yield every PAM-adjacent protospacer on both strands of ``seq``.

    Parameters
    ----------
    seq:
        Upper-case DNA (A/C/G/T/N).
    nuclease:
        Nuclease name or :class:`~crisprkit.nucleases.Nuclease`.
    pam_patterns:
        Optional list of IUPAC PAM patterns (all the same length as the
        nuclease PAM) that replace the nuclease default, e.g. ``["NGG", "NAG"]``.

    Sites whose protospacer would run off either end of ``seq`` or that contain
    ``N`` are skipped.
    """
    nuc = get_nuclease(nuclease)
    patterns = [nuc.pam] if pam_patterns is None else list(pam_patterns)
    plen = nuc.pam_length
    if any(len(p) != plen for p in patterns):
        raise ValueError("All PAM patterns must have the same length as the nuclease PAM")
    # A zero-width look-ahead lets us find *overlapping* PAMs (e.g. NGG in "TGGG").
    regex = re.compile("(?=(" + "|".join(iupac_regex(p) for p in patterns) + "))")
    n = len(seq)
    length = nuc.guide_length

    for strand, s in (("+", seq), ("-", reverse_complement(seq))):
        for match in regex.finditer(s):
            pam_a = match.start()
            pam_b = pam_a + plen
            if nuc.pam_side == "3prime":
                a, b = pam_a - length, pam_a
                cut = b - nuc.cut_offset
            else:
                a, b = pam_b, pam_b + length
                cut = a + nuc.cut_offset
            if a < 0 or b > n:
                continue
            protospacer = s[a:b]
            if "N" in protospacer:
                continue
            pam = s[pam_a:pam_b]
            if strand == "+":
                yield Site("+", a, b, pam_a, pam_b, cut, protospacer, pam)
            else:
                # Position k of the reverse complement is position n-1-k on the
                # forward strand, so intervals flip: [a, b) -> [n-b, n-a).
                yield Site("-", n - b, n - a, n - pam_b, n - pam_a, n - cut, protospacer, pam)


@dataclass
class Guide:
    """A candidate guide RNA together with its annotations."""

    seq_id: str
    nuclease: str
    strand: str
    start: int
    end: int
    pam_start: int
    pam_end: int
    cut_site: int
    protospacer: str
    pam: str
    gc: float
    score: float = 0.0
    flags: List[str] = field(default_factory=list)
    specificity: Optional[float] = None
    offtarget_counts: Optional[Tuple[int, ...]] = None

    @property
    def name(self) -> str:
        """Stable identifier: ``<seq>_<start1>_<end>(<strand>)`` (1-based, inclusive)."""
        return f"{self.seq_id}_{self.start + 1}-{self.end}({self.strand})"


def find_guides(
    seq: str,
    nuclease: Union[str, Nuclease] = "SpCas9",
    seq_id: str = "sequence",
) -> List[Guide]:
    """Return all candidate guides in ``seq`` (both strands), sorted by position."""
    nuc = get_nuclease(nuclease)
    guides = [
        Guide(
            seq_id=seq_id,
            nuclease=nuc.name,
            strand=site.strand,
            start=site.start,
            end=site.end,
            pam_start=site.pam_start,
            pam_end=site.pam_end,
            cut_site=site.cut_site,
            protospacer=site.protospacer,
            pam=site.pam,
            gc=gc_content(site.protospacer),
        )
        for site in iter_sites(seq, nuc)
    ]
    guides.sort(key=lambda g: (g.start, g.strand))
    return guides
