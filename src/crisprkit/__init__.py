"""crisprkit - a small, dependency-free toolkit for CRISPR guide RNA design.

Modules
-------
sequence    DNA helpers (reverse complement, GC, translation)
fasta       FASTA parsing / writing
nucleases   PAM and cut-site definitions (SpCas9, SaCas9, Cas12a, ...)
guides      PAM scanning and guide extraction
scoring     transparent rule-based on-target heuristic
offtargets  mismatch search and MIT-style specificity
design      end-to-end guide design pipeline
knockout    indel / frameshift analysis of cuts inside a CDS
"""

__version__ = "0.1.0"

from .design import design_guides
from .fasta import FastaRecord, parse_fasta_string, read_fasta
from .guides import Guide, find_guides
from .knockout import analyze_cut, rank_knockout_guides
from .nucleases import NUCLEASES, get_nuclease
from .offtargets import find_off_targets
from .scoring import score_guide

__all__ = [
    "__version__",
    "design_guides",
    "FastaRecord",
    "parse_fasta_string",
    "read_fasta",
    "Guide",
    "find_guides",
    "analyze_cut",
    "rank_knockout_guides",
    "NUCLEASES",
    "get_nuclease",
    "find_off_targets",
    "score_guide",
]
