"""Off-target search and MIT-style specificity scoring.

The search is a brute-force scan (every PAM site on both strands, mismatches
counted with early exit). That is perfectly fine for a gene, a plasmid or a
bacterial genome, but too slow for a mammalian genome - use Cas-OFFinder,
CRISPOR or an index-based tool for that.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, List, Optional, Sequence, Tuple, Union

from .guides import iter_sites
from .nucleases import Nuclease, get_nuclease

# Per-position mismatch penalties of the Hsu et al. (2013) "MIT" specificity
# score for SpCas9 20-mers. Index 0 is the PAM-DISTAL (5') end of the protospacer
# and index 19 the PAM-PROXIMAL (3') end, so mismatches in the seed region weigh
# most.
#
# NOTE: these 20 numbers were transcribed from the published scheme and were not
# numerically cross-checked against a reference implementation inside this
# project. The *structure* of the formula (below) was checked against the
# crisprScore implementation. Compare a few guides with CRISPOR before relying
# on absolute values.
MIT_WEIGHTS: Tuple[float, ...] = (
    0.0, 0.0, 0.014, 0.0, 0.0, 0.395, 0.317, 0.0, 0.389, 0.079,
    0.445, 0.508, 0.613, 0.851, 0.732, 0.828, 0.615, 0.804, 0.685, 0.583,
)


@dataclass
class OffTargetHit:
    """A genomic site similar to the guide."""

    seq_id: str
    strand: str
    start: int  # 0-based, half-open, forward-strand coordinates
    end: int
    site: str  # protospacer-length sequence, 5'->3' in guide orientation
    pam: str
    mismatches: Tuple[int, ...]  # 0-based positions along the guide (0 = 5' end)
    mit_score: Optional[float] = None

    @property
    def n_mismatches(self) -> int:
        return len(self.mismatches)

    def annotated_site(self) -> str:
        """Site sequence with mismatched bases in lower case."""
        mm = set(self.mismatches)
        return "".join(c.lower() if i in mm else c for i, c in enumerate(self.site))


def mit_hit_score(guide: str, site: str) -> float:
    """MIT single-hit score (0-100) of an off-target ``site`` for ``guide``.

    Both strings must be 20 nt long. A perfect match scores 100.
    """
    if len(guide) != 20 or len(site) != 20:
        raise ValueError("The MIT score is defined for 20-nt guides only")
    mismatches = [i for i, (a, b) in enumerate(zip(guide, site)) if a != b]
    m = len(mismatches)
    if m == 0:
        return 100.0
    term_weights = 1.0
    for i in mismatches:
        term_weights *= 1.0 - MIT_WEIGHTS[i]
    if m == 1:
        term_distance = 1.0
    else:
        mean_gap = (mismatches[-1] - mismatches[0]) / (m - 1)
        term_distance = 1.0 / (((19 - mean_gap) / 19) * 4 + 1)
    term_count = 1.0 / (m * m)
    return 100.0 * term_weights * term_distance * term_count


def _mismatch_positions(guide: str, site: str, limit: int) -> Optional[Tuple[int, ...]]:
    found: List[int] = []
    for i, (a, b) in enumerate(zip(guide, site)):
        if a != b:
            found.append(i)
            if len(found) > limit:
                return None
    return tuple(found)


def find_off_targets(
    guide: str,
    references: Iterable,
    nuclease: Union[str, Nuclease] = "SpCas9",
    max_mismatches: int = 3,
    extra_pams: Sequence[str] = (),
) -> List[OffTargetHit]:
    """Scan ``references`` for PAM-adjacent sites within ``max_mismatches`` of ``guide``.

    ``references`` is any iterable of objects with ``.id`` and ``.sequence``
    (e.g. :class:`~crisprkit.fasta.FastaRecord`). ``extra_pams`` adds PAM
    patterns of the same length as the nuclease PAM (e.g. ``["NAG"]`` for SpCas9,
    whose NAG PAM is weakly tolerated). The returned hits include the intended
    target if it is present in the references (0 mismatches).
    """
    nuc = get_nuclease(nuclease)
    guide = guide.upper()
    if len(guide) != nuc.guide_length:
        raise ValueError(f"{nuc.name} guides are {nuc.guide_length} nt long, got {len(guide)}")
    if max_mismatches < 0:
        raise ValueError("max_mismatches must be >= 0")
    patterns = [nuc.pam, *extra_pams]
    score_hits = nuc.pam_side == "3prime" and nuc.guide_length == 20

    hits: List[OffTargetHit] = []
    for rec in references:
        for site in iter_sites(rec.sequence, nuc, pam_patterns=patterns):
            mm = _mismatch_positions(guide, site.protospacer, max_mismatches)
            if mm is None:
                continue
            hits.append(
                OffTargetHit(
                    seq_id=rec.id,
                    strand=site.strand,
                    start=site.start,
                    end=site.end,
                    site=site.protospacer,
                    pam=site.pam,
                    mismatches=mm,
                    mit_score=mit_hit_score(guide, site.protospacer) if score_hits else None,
                )
            )
    hits.sort(key=lambda h: (h.n_mismatches, h.seq_id, h.start, h.strand))
    return hits


def drop_on_target(hits: Sequence[OffTargetHit]) -> List[OffTargetHit]:
    """Remove one perfect-match hit (assumed to be the intended target)."""
    out = list(hits)
    for i, hit in enumerate(out):
        if hit.n_mismatches == 0:
            del out[i]
            break
    return out


def aggregate_specificity(hits: Sequence[OffTargetHit], exclude_on_target: bool = True) -> Optional[float]:
    """MIT-style guide specificity (0-100, higher is better).

    ``100 * 100 / (100 + sum of single-hit scores)``. With ``exclude_on_target``
    one perfect-match hit is treated as the intended target and ignored; any
    further perfect matches count as (very bad) off-targets. Returns ``None``
    if the hits carry no MIT scores (non-20-nt or 5'-PAM nucleases).
    """
    used = drop_on_target(hits) if exclude_on_target else list(hits)
    total = 0.0
    for hit in used:
        if hit.mit_score is None:
            return None
        total += hit.mit_score
    return 100.0 * 100.0 / (100.0 + total)


def count_by_mismatch(
    hits: Sequence[OffTargetHit],
    max_mismatches: int,
    exclude_on_target: bool = True,
) -> Tuple[int, ...]:
    """Number of hits with 0, 1, ..., ``max_mismatches`` mismatches."""
    used = drop_on_target(hits) if exclude_on_target else list(hits)
    counts = [0] * (max_mismatches + 1)
    for hit in used:
        counts[hit.n_mismatches] += 1
    return tuple(counts)
