"""Definitions of the CRISPR nucleases supported by crisprkit."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict


@dataclass(frozen=True)
class Nuclease:
    """A programmable nuclease described by its PAM and guide geometry.

    Attributes
    ----------
    name:
        Display name, e.g. ``"SpCas9"``.
    pam:
        PAM as an IUPAC string, written 5'->3' on the strand that carries the
        protospacer (the non-target strand).
    guide_length:
        Length of the protospacer / spacer in nucleotides.
    pam_side:
        ``"3prime"`` if the PAM lies 3' of the protospacer (Cas9 family),
        ``"5prime"`` if it lies 5' of it (Cas12a).
    cut_offset:
        Distance, in nt, from the PAM-proximal end of the protospacer to the cut
        on the non-target strand. SpCas9 makes a blunt cut 3 bp upstream of the
        PAM, so the value is 3. Cas12a makes a *staggered* cut (about 18 nt on
        the non-target strand, 23 on the target strand); 18 is used as an
        approximation.
    """

    name: str
    pam: str
    guide_length: int
    pam_side: str
    cut_offset: int
    description: str = ""

    def __post_init__(self) -> None:
        if self.pam_side not in ("3prime", "5prime"):
            raise ValueError("pam_side must be '3prime' or '5prime'")

    @property
    def pam_length(self) -> int:
        return len(self.pam)


NUCLEASES: Dict[str, Nuclease] = {
    n.name: n
    for n in (
        Nuclease("SpCas9", "NGG", 20, "3prime", 3, "Streptococcus pyogenes Cas9 (blunt cut 3 bp from PAM)"),
        Nuclease("SpCas9-NG", "NG", 20, "3prime", 3, "Engineered SpCas9-NG with a relaxed NG PAM"),
        Nuclease("SaCas9", "NNGRRT", 21, "3prime", 3, "Staphylococcus aureus Cas9 (compact, NNGRRT PAM)"),
        Nuclease("Cas12a", "TTTV", 23, "5prime", 18, "Cas12a/Cpf1 (5' T-rich PAM, staggered cut; offset approximate)"),
    )
}


def _normalise(name: str) -> str:
    return name.lower().replace("-", "").replace("_", "").replace(" ", "")


_LOOKUP = {_normalise(n): nuc for n, nuc in NUCLEASES.items()}
_LOOKUP.update({"cpf1": NUCLEASES["Cas12a"], "lbcas12a": NUCLEASES["Cas12a"], "ascas12a": NUCLEASES["Cas12a"]})


def get_nuclease(name: "str | Nuclease") -> Nuclease:
    """Look a nuclease up by (case/hyphen-insensitive) name."""
    if isinstance(name, Nuclease):
        return name
    try:
        return _LOOKUP[_normalise(name)]
    except KeyError:
        available = ", ".join(sorted(NUCLEASES))
        raise ValueError(f"Unknown nuclease {name!r}. Available: {available}") from None
