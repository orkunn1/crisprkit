"""A transparent, rule-based on-target quality score for guide RNAs.

IMPORTANT: this is a *heuristic*, not a trained model. The penalties below are
hand-set rules of thumb that mirror well-known qualitative guide-design advice
(moderate GC content, avoid Pol III terminators, avoid long homopolymers and
strong self-folding). They were **not** fitted to data. For real experiments
cross-check with published models (e.g. Rule Set 2 / Azimuth, DeepSpCas9,
CRISPRscan) through CRISPOR, CHOPCHOP or Benchling.

A different scorer can be plugged into :func:`crisprkit.design.design_guides`
via its ``scorer`` argument: any callable ``protospacer -> (score, flags)``.
"""

from __future__ import annotations

from typing import List, Tuple

from .sequence import gc_content, has_hairpin, longest_run

#: Preferred GC window for the protospacer (fraction).
GC_IDEAL_LOW = 0.40
GC_IDEAL_HIGH = 0.70


def score_guide(protospacer: str) -> Tuple[float, List[str]]:
    """Score a protospacer on a 0-100 scale (100 = no rule violated).

    Returns ``(score, flags)`` where ``flags`` lists human-readable warnings.
    """
    seq = protospacer.upper()
    penalty = 0.0
    flags: List[str] = []

    gc = gc_content(seq)
    if gc < GC_IDEAL_LOW:
        penalty += (GC_IDEAL_LOW - gc) * 150
        flags.append(f"low GC ({gc:.0%})")
    elif gc > GC_IDEAL_HIGH:
        penalty += (gc - GC_IDEAL_HIGH) * 150
        flags.append(f"high GC ({gc:.0%})")

    if "TTTT" in seq:
        penalty += 40
        flags.append("TTTT (Pol III terminator)")

    run = longest_run(seq)
    if run >= 5:
        penalty += 15
        flags.append(f"homopolymer run of {run}")
    if "GGGG" in seq:
        penalty += 10
        flags.append("GGGG")

    if has_hairpin(seq):
        penalty += 10
        flags.append("self-complementary stem")

    # Base next to the PAM (position 20 of a 20-mer): G is generally favoured,
    # T disfavoured in published SpCas9 efficiency datasets.
    if len(seq) == 20:
        last = seq[-1]
        if last == "T":
            penalty += 8
        elif last == "C":
            penalty += 4

    return max(0.0, 100.0 - penalty), flags
