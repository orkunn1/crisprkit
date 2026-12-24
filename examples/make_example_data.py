"""Generate the synthetic example data used by the README and the tests.

Everything here is RANDOM and synthetic - there is no real gene in these files.
The output is deterministic (fixed seed), so re-running gives identical files.

    python examples/make_example_data.py
"""

import random
from pathlib import Path

SEED = 42
BASES = "ACGT"
STOPS = {"TAA", "TAG", "TGA"}
SENSE_CODONS = [a + b + c for a in BASES for b in BASES for c in BASES if a + b + c not in STOPS]


def random_dna(rng, n):
    return "".join(rng.choice(BASES) for _ in range(n))


def random_cds(rng, n_codons):
    """ATG + (n_codons - 2) random sense codons + TAA."""
    return "ATG" + "".join(rng.choice(SENSE_CODONS) for _ in range(n_codons - 2)) + "TAA"


def diverge(rng, cds, rate):
    """Point-mutate a CDS (a 'paralog'), never creating stop codons."""
    codons = [cds[i : i + 3] for i in range(0, len(cds), 3)]
    out = [codons[0]]
    for codon in codons[1:-1]:
        mutated = list(codon)
        for pos in range(3):
            if rng.random() < rate:
                mutated[pos] = rng.choice([b for b in BASES if b != codon[pos]])
        new = "".join(mutated)
        out.append(codon if new in STOPS else new)
    out.append(codons[-1])
    return "".join(out)


def write_records(path, records, width=70):
    with open(path, "w", encoding="utf-8") as handle:
        for header, seq in records:
            handle.write(f">{header}\n")
            for i in range(0, len(seq), width):
                handle.write(seq[i : i + width] + "\n")


def main():
    here = Path(__file__).resolve().parent
    rng = random.Random(SEED)

    cds = random_cds(rng, 150)  # 450 nt
    paralog = diverge(rng, cds, rate=0.06)

    write_records(here / "example_cds.fa", [("example_gene synthetic CDS (random codons, not a real gene)", cds)])
    write_records(
        here / "example_reference.fa",
        [
            ("target_locus synthetic: example_gene with flanks", random_dna(rng, 300) + cds + random_dna(rng, 300)),
            ("paralog synthetic: ~6% diverged copy of example_gene", random_dna(rng, 200) + paralog + random_dna(rng, 200)),
            ("background synthetic random sequence", random_dna(rng, 2000)),
        ],
    )
    print("wrote example_cds.fa and example_reference.fa")


if __name__ == "__main__":
    main()
