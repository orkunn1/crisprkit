"""Knockout analysis: what can NHEJ repair of a Cas9 cut do to a coding sequence?

For a cut position inside a CDS the module enumerates small candidate indels
around the cut, translates each mutated sequence and asks

* is the reading frame shifted (net length change not a multiple of 3)?
* does the indel create a premature stop codon (PTC)?

and summarises the answers per guide.

Honest limitations
------------------
* With the default ``uniform`` model every candidate event is equally likely.
  Real repair outcomes depend strongly on sequence context (microhomology,
  the base next to the cut, ...). Use inDelphi, FORECasT or Lindel for
  realistic indel spectra.
* The ``microhomology`` model up-weights deletions that are flanked by short
  repeats (a well-documented bias of NHEJ/MMEJ). Its weights are hand-set and
  illustrative.
* No exon/intron structure is known, so nonsense-mediated decay (NMD) cannot
  be modelled.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Union

from .design import design_guides
from .guides import Guide
from .nucleases import Nuclease
from .sequence import STOP_CODONS, translate

MODELS = ("uniform", "microhomology")


@dataclass
class Allele:
    """One candidate repair outcome."""

    kind: str  # "deletion" or "insertion"
    start: int  # 0-based position in the CDS where the event begins
    size: int
    inserted: str
    weight: float
    frameshift: bool
    premature_stop: bool
    ptc_aa: Optional[int]  # 1-based amino-acid position of the first stop in the mutant, if any


@dataclass
class KnockoutReport:
    cut_site: int
    cds_length: int
    cut_aa: int  # 1-based codon number containing the base 5' of the cut
    cut_fraction: float  # cut_site / cds_length
    n_events: int
    frameshift_fraction: float
    ptc_fraction: float
    lof_fraction: float  # frameshift or premature stop
    warnings: List[str] = field(default_factory=list)
    alleles: List[Allele] = field(default_factory=list, repr=False)


@dataclass
class KnockoutCandidate:
    guide: Guide
    report: KnockoutReport
    priority: float


def validate_cds(cds: str) -> None:
    """Raise ``ValueError`` unless ``cds`` is a clean ATG...stop open reading frame."""
    if len(cds) % 3 != 0:
        raise ValueError(f"CDS length {len(cds)} is not a multiple of 3")
    if not cds.startswith("ATG"):
        raise ValueError("CDS does not start with ATG")
    codons = [cds[i : i + 3] for i in range(0, len(cds), 3)]
    if codons[-1] not in STOP_CODONS:
        raise ValueError("CDS does not end with a stop codon")
    for i, codon in enumerate(codons[:-1], 1):
        if codon in STOP_CODONS:
            raise ValueError(f"Internal stop codon at codon {i}")


def _first_stop_index(seq: str) -> Optional[int]:
    """0-based codon index of the first stop codon, or ``None``."""
    for i in range(0, len(seq) - len(seq) % 3, 3):
        if seq[i : i + 3] in STOP_CODONS:
            return i // 3
    return None


def _microhomology(cds: str, start: int, size: int, max_len: int = 10) -> int:
    """Length of the repeat shared by the start of the deleted segment and the sequence after it."""
    m = 0
    while m < min(size, max_len) and start + size + m < len(cds) and cds[start + m] == cds[start + size + m]:
        m += 1
    return m


def _make_allele(cds: str, kind: str, start: int, size: int, inserted: str, weight: float) -> Allele:
    if kind == "deletion":
        mutant = cds[:start] + cds[start + size :]
        net = -size
    else:
        mutant = cds[:start] + inserted + cds[start:]
        net = size
    frameshift = net % 3 != 0
    stop = _first_stop_index(mutant)
    original_stop = len(cds) // 3 - 1
    expected = len(mutant) // 3 if frameshift else original_stop + net // 3
    premature = stop is not None and stop < expected
    return Allele(
        kind=kind,
        start=start,
        size=size,
        inserted=inserted,
        weight=weight,
        frameshift=frameshift,
        premature_stop=premature,
        ptc_aa=None if stop is None else stop + 1,
    )


def analyze_cut(
    cds: str,
    cut_site: int,
    *,
    max_deletion: int = 12,
    max_insertion: int = 2,
    model: str = "uniform",
) -> KnockoutReport:
    """Simulate small indels at ``cut_site`` (boundary index into ``cds``).

    Deletions of 1..``max_deletion`` bp are enumerated over every window that
    touches the cut; insertions of 1..``max_insertion`` bp enumerate all
    possible inserted sequences.
    """
    if model not in MODELS:
        raise ValueError(f"model must be one of {MODELS}")
    validate_cds(cds)
    if not 0 < cut_site < len(cds):
        raise ValueError("cut_site must lie inside the CDS")

    alleles: List[Allele] = []
    for size in range(1, max_deletion + 1):
        for start in range(cut_site - size, cut_site + 1):
            if start < 0 or start + size > len(cds):
                continue
            weight = 1.0
            if model == "microhomology":
                weight += 4.0 * _microhomology(cds, start, size)
            alleles.append(_make_allele(cds, "deletion", start, size, "", weight))
    for size in range(1, max_insertion + 1):
        for bases in itertools.product("ACGT", repeat=size):
            alleles.append(_make_allele(cds, "insertion", cut_site, size, "".join(bases), 1.0))

    total = sum(a.weight for a in alleles)

    def fraction(predicate) -> float:
        return sum(a.weight for a in alleles if predicate(a)) / total

    cut_fraction = cut_site / len(cds)
    warnings: List[str] = []
    if cut_fraction > 0.8:
        warnings.append("cut in last 20% of CDS: truncated protein may stay functional")
    if cut_site <= 30:
        warnings.append("cut within first 10 codons: downstream ATG may rescue expression")

    return KnockoutReport(
        cut_site=cut_site,
        cds_length=len(cds),
        cut_aa=(cut_site - 1) // 3 + 1,
        cut_fraction=cut_fraction,
        n_events=len(alleles),
        frameshift_fraction=fraction(lambda a: a.frameshift),
        ptc_fraction=fraction(lambda a: a.premature_stop),
        lof_fraction=fraction(lambda a: a.frameshift or a.premature_stop),
        warnings=warnings,
        alleles=alleles,
    )


def knockout_priority(guide: Guide, report: KnockoutReport) -> float:
    """Heuristic 0-100 priority mixing guide quality with loss-of-function likelihood.

    ``0.5 * guide score + 0.5 * 100 * LoF fraction``, minus 20 for cuts in the
    last 20% of the CDS and minus 10 for cuts in the first 10 codons.
    """
    value = 0.5 * guide.score + 50.0 * report.lof_fraction
    if report.cut_fraction > 0.8:
        value -= 20.0
    if report.cut_site <= 30:
        value -= 10.0
    return max(0.0, value)


def rank_knockout_guides(
    record,
    nuclease: Union[str, Nuclease] = "SpCas9",
    *,
    model: str = "uniform",
    max_deletion: int = 12,
    max_insertion: int = 2,
    **design_kwargs,
) -> List[KnockoutCandidate]:
    """Design guides on a CDS record and rank them for gene knockout."""
    validate_cds(record.sequence)
    candidates: List[KnockoutCandidate] = []
    for guide in design_guides([record], nuclease, **design_kwargs):
        if not 0 < guide.cut_site < len(record.sequence):
            continue
        report = analyze_cut(
            record.sequence,
            guide.cut_site,
            max_deletion=max_deletion,
            max_insertion=max_insertion,
            model=model,
        )
        candidates.append(KnockoutCandidate(guide, report, knockout_priority(guide, report)))
    candidates.sort(key=lambda c: (-c.priority, c.guide.start, c.guide.strand))
    return candidates
