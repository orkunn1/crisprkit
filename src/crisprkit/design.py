"""High-level guide design pipeline: find -> score -> filter -> (off-target) -> rank."""

from __future__ import annotations

from typing import Callable, Iterable, List, Optional, Sequence, Tuple, Union

from .guides import Guide, find_guides
from .nucleases import Nuclease, get_nuclease
from .offtargets import aggregate_specificity, count_by_mismatch, drop_on_target, find_off_targets
from .scoring import score_guide

SORT_MODES = ("combined", "score", "specificity", "position")

Scorer = Callable[[str], Tuple[float, List[str]]]


def _sort_key(guide: Guide, mode: str):
    has_spec = guide.specificity is not None
    tail = (guide.seq_id, guide.start, guide.strand)
    if mode == "position":
        return tail
    if mode == "score":
        return (-guide.score,) + tail
    if mode == "specificity":
        return (0 if has_spec else 1, -(guide.specificity if has_spec else 0.0), -guide.score) + tail
    # combined: evaluated guides first, ranked by the mean of on-target score and specificity
    value = (guide.score + guide.specificity) / 2 if has_spec else guide.score
    return (0 if has_spec else 1, -value) + tail


def design_guides(
    records: Iterable,
    nuclease: Union[str, Nuclease] = "SpCas9",
    *,
    min_gc: float = 0.30,
    max_gc: float = 0.80,
    min_score: float = 0.0,
    scorer: Scorer = score_guide,
    reference: Optional[Sequence] = None,
    max_mismatches: int = 3,
    include_nag: bool = False,
    target_in_reference: bool = True,
    offtarget_top: int = 50,
    sort_by: str = "combined",
) -> List[Guide]:
    """Design and rank guide RNAs for every record in ``records``.

    Parameters
    ----------
    records:
        Iterable of objects with ``.id`` and ``.sequence`` (e.g. FASTA records).
    nuclease:
        Nuclease name or object (default SpCas9).
    min_gc, max_gc:
        Hard GC-content filters (fractions). Gentler preferences are handled by
        the scorer.
    min_score:
        Drop guides whose on-target heuristic score is lower.
    scorer:
        ``protospacer -> (score, flags)``; defaults to the rule-based
        :func:`crisprkit.scoring.score_guide`.
    reference:
        Optional reference records to scan for off-targets. When ``None`` no
        specificity is computed (scanning only the input would give a false
        sense of safety).
    max_mismatches, include_nag:
        Off-target search settings. ``include_nag`` also accepts SpCas9's weak
        NAG PAM.
    target_in_reference:
        If ``True`` (default) one perfect match in the reference is assumed to
        be the intended target and is not counted as an off-target. Set to
        ``False`` when designing against a transgene absent from the reference.
    offtarget_top:
        Only the best ``offtarget_top`` guides (by on-target score) are scanned
        for off-targets, to bound run time. ``0`` scans all.
    sort_by:
        One of ``combined`` (default), ``score``, ``specificity``, ``position``.
    """
    if sort_by not in SORT_MODES:
        raise ValueError(f"sort_by must be one of {SORT_MODES}")
    nuc = get_nuclease(nuclease)

    guides: List[Guide] = []
    for rec in records:
        for guide in find_guides(rec.sequence, nuc, seq_id=rec.id):
            if not (min_gc <= guide.gc <= max_gc):
                continue
            guide.score, guide.flags = scorer(guide.protospacer)
            if guide.score < min_score:
                continue
            guides.append(guide)

    if reference is not None:
        extra = ()
        if include_nag:
            if nuc.name != "SpCas9":
                raise ValueError("include_nag is only meaningful for SpCas9")
            extra = ("NAG",)
        ranked = sorted(guides, key=lambda g: (-g.score, g.seq_id, g.start, g.strand))
        candidates = ranked if offtarget_top <= 0 else ranked[:offtarget_top]
        for guide in candidates:
            hits = find_off_targets(guide.protospacer, reference, nuc, max_mismatches, extra)
            kept = drop_on_target(hits) if target_in_reference else hits
            guide.offtarget_counts = count_by_mismatch(kept, max_mismatches, exclude_on_target=False)
            guide.specificity = aggregate_specificity(kept, exclude_on_target=False)

    guides.sort(key=lambda g: _sort_key(g, sort_by))
    return guides
