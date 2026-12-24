"""Command-line interface: ``crisprkit design | offtargets | knockout | nucleases``."""

from __future__ import annotations

import argparse
import csv
import io
import json
import sys
from typing import Dict, List, Optional, Sequence, Tuple

from . import __version__
from .design import SORT_MODES, design_guides
from .fasta import read_fasta
from .guides import Guide
from .knockout import MODELS, KnockoutCandidate, rank_knockout_guides
from .nucleases import NUCLEASES, get_nuclease
from .offtargets import aggregate_specificity, find_off_targets
from .sequence import clean_sequence

Column = Tuple[str, str]  # (row key, header)


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------

def _cell(value) -> str:
    if value is None:
        return "-"
    if isinstance(value, float):
        return f"{value:.1f}"
    return str(value)


def _render_table(rows: List[Dict], columns: Sequence[Column]) -> str:
    cells = [[_cell(row.get(key)) for key, _ in columns] for row in rows]
    widths = [
        max([len(header)] + [len(r[i]) for r in cells]) for i, (_, header) in enumerate(columns)
    ]
    lines = ["  ".join(h.ljust(w) for (_, h), w in zip(columns, widths)).rstrip()]
    lines.append("  ".join("-" * w for w in widths))
    for r in cells:
        lines.append("  ".join(c.ljust(w) for c, w in zip(r, widths)).rstrip())
    return "\n".join(lines)


def _render_csv(rows: List[Dict], columns: Sequence[Column]) -> str:
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow([key for key, _ in columns])
    for row in rows:
        writer.writerow(["" if row.get(key) is None else row.get(key) for key, _ in columns])
    return buffer.getvalue().rstrip("\n")


def _emit(text: str, output: Optional[str]) -> None:
    if output:
        with open(output, "w", encoding="utf-8") as handle:
            handle.write(text + "\n")
        print(f"wrote {output}", file=sys.stderr)
    else:
        print(text)


def _present(rows: List[Dict], columns: Sequence[Column], fmt: str, output: Optional[str]) -> None:
    if fmt == "json":
        _emit(json.dumps(rows, indent=2), output)
    elif fmt == "csv":
        _emit(_render_csv(rows, columns), output)
    else:
        _emit(_render_table(rows, columns) if rows else "(no results)", output)


def _counts_text(counts: Optional[Sequence[int]]) -> Optional[str]:
    return None if counts is None else "/".join(str(c) for c in counts)


# ---------------------------------------------------------------------------
# design
# ---------------------------------------------------------------------------

DESIGN_COLUMNS: List[Column] = [
    ("rank", "#"),
    ("guide_id", "guide"),
    ("protospacer", "protospacer 5'->3'"),
    ("pam", "PAM"),
    ("cut_after_nt", "cut after nt"),
    ("gc_percent", "GC%"),
    ("score", "score"),
    ("specificity", "spec."),
    ("offtargets", "off-targets 0/1/..mm"),
    ("flags", "flags"),
]


def _guide_row(rank: int, guide: Guide) -> Dict:
    return {
        "rank": rank,
        "guide_id": guide.name,
        "seq_id": guide.seq_id,
        "strand": guide.strand,
        "start": guide.start + 1,
        "end": guide.end,
        "protospacer": guide.protospacer,
        "pam": guide.pam,
        "cut_after_nt": guide.cut_site,
        "gc_percent": round(100 * guide.gc, 1),
        "score": round(guide.score, 1),
        "specificity": None if guide.specificity is None else round(guide.specificity, 1),
        "offtargets": _counts_text(guide.offtarget_counts),
        "flags": "; ".join(guide.flags),
    }


def _cmd_design(args: argparse.Namespace) -> int:
    records = read_fasta(args.input)
    reference = read_fasta(args.reference) if args.reference else None
    guides = design_guides(
        records,
        args.nuclease,
        min_gc=args.min_gc,
        max_gc=args.max_gc,
        min_score=args.min_score,
        reference=reference,
        max_mismatches=args.max_mismatches,
        include_nag=args.include_nag,
        target_in_reference=not args.target_absent,
        offtarget_top=args.offtarget_top,
        sort_by=args.sort_by,
    )
    shown = guides if args.top == 0 else guides[: args.top]
    rows = [_guide_row(i, g) for i, g in enumerate(shown, 1)]
    nuc = get_nuclease(args.nuclease)
    print(
        f"{len(guides)} candidate guide(s) in {len(records)} sequence(s) "
        f"[{nuc.name}, PAM {nuc.pam}]; showing {len(shown)}.",
        file=sys.stderr,
    )
    if reference is None:
        print("No --reference given: specificity / off-targets were not evaluated.", file=sys.stderr)
    _present(rows, DESIGN_COLUMNS, args.format, args.output)
    return 0


# ---------------------------------------------------------------------------
# offtargets
# ---------------------------------------------------------------------------

OFFTARGET_COLUMNS: List[Column] = [
    ("seq_id", "sequence"),
    ("strand", "strand"),
    ("start", "start"),
    ("end", "end"),
    ("site", "site (mismatches in lower case)"),
    ("pam", "PAM"),
    ("n_mismatches", "mm"),
    ("mismatch_positions", "mm positions"),
    ("mit_score", "MIT hit score"),
]


def _cmd_offtargets(args: argparse.Namespace) -> int:
    nuc = get_nuclease(args.nuclease)
    guide = clean_sequence(args.guide)
    references = read_fasta(args.reference)
    extra = _extra_pams(nuc.name, args.include_nag)
    hits = find_off_targets(guide, references, nuc, args.max_mismatches, extra)
    rows = [
        {
            "seq_id": h.seq_id,
            "strand": h.strand,
            "start": h.start + 1,
            "end": h.end,
            "site": h.annotated_site(),
            "pam": h.pam,
            "n_mismatches": h.n_mismatches,
            "mismatch_positions": ",".join(str(p + 1) for p in h.mismatches),
            "mit_score": None if h.mit_score is None else round(h.mit_score, 1),
        }
        for h in hits
    ]
    spec = aggregate_specificity(hits, exclude_on_target=not args.target_absent)
    print(f"{len(hits)} hit(s) with <= {args.max_mismatches} mismatch(es).", file=sys.stderr)
    if spec is not None:
        note = "" if args.target_absent else " (one perfect match treated as the on-target site)"
        print(f"MIT-style specificity: {spec:.1f}{note}", file=sys.stderr)
    _present(rows, OFFTARGET_COLUMNS, args.format, args.output)
    return 0


def _extra_pams(nuclease_name: str, include_nag: bool) -> Tuple[str, ...]:
    if not include_nag:
        return ()
    if nuclease_name != "SpCas9":
        raise ValueError("--include-nag is only valid for SpCas9")
    return ("NAG",)


# ---------------------------------------------------------------------------
# knockout
# ---------------------------------------------------------------------------

KNOCKOUT_COLUMNS: List[Column] = [
    ("rank", "#"),
    ("guide_id", "guide"),
    ("protospacer", "protospacer 5'->3'"),
    ("pam", "PAM"),
    ("cut_after_nt", "cut after nt"),
    ("cut_aa", "codon"),
    ("cut_percent", "cut %CDS"),
    ("score", "score"),
    ("frameshift_percent", "frameshift%"),
    ("ptc_percent", "PTC%"),
    ("lof_percent", "LoF%"),
    ("priority", "priority"),
    ("notes", "notes"),
]


def _knockout_row(rank: int, cand: KnockoutCandidate) -> Dict:
    g, r = cand.guide, cand.report
    return {
        "rank": rank,
        "guide_id": g.name,
        "seq_id": g.seq_id,
        "strand": g.strand,
        "protospacer": g.protospacer,
        "pam": g.pam,
        "cut_after_nt": g.cut_site,
        "cut_aa": r.cut_aa,
        "cut_percent": round(100 * r.cut_fraction, 1),
        "score": round(g.score, 1),
        "frameshift_percent": round(100 * r.frameshift_fraction, 1),
        "ptc_percent": round(100 * r.ptc_fraction, 1),
        "lof_percent": round(100 * r.lof_fraction, 1),
        "priority": round(cand.priority, 1),
        "notes": "; ".join(g.flags + r.warnings),
    }


def _cmd_knockout(args: argparse.Namespace) -> int:
    records = read_fasta(args.input)
    rows: List[Dict] = []
    for rec in records:
        try:
            candidates = rank_knockout_guides(
                rec,
                args.nuclease,
                model=args.model,
                max_deletion=args.max_deletion,
                max_insertion=args.max_insertion,
                min_gc=args.min_gc,
                max_gc=args.max_gc,
            )
        except ValueError as exc:
            raise ValueError(f"record {rec.id!r}: {exc}") from None
        shown = candidates if args.top == 0 else candidates[: args.top]
        rows.extend(_knockout_row(i, c) for i, c in enumerate(shown, 1))
    print(
        f"Model: {args.model}. LoF = frameshift or premature stop codon among simulated indels "
        f"(deletions 1-{args.max_deletion} bp, insertions 1-{args.max_insertion} bp).",
        file=sys.stderr,
    )
    _present(rows, KNOCKOUT_COLUMNS, args.format, args.output)
    return 0


# ---------------------------------------------------------------------------
# nucleases
# ---------------------------------------------------------------------------

def _cmd_nucleases(args: argparse.Namespace) -> int:
    rows = [
        {
            "name": n.name,
            "pam": n.pam,
            "pam_side": "3'" if n.pam_side == "3prime" else "5'",
            "guide_length": n.guide_length,
            "cut_offset": n.cut_offset,
            "description": n.description,
        }
        for n in NUCLEASES.values()
    ]
    columns = [
        ("name", "nuclease"),
        ("pam", "PAM"),
        ("pam_side", "PAM side"),
        ("guide_length", "guide nt"),
        ("cut_offset", "cut offset"),
        ("description", "description"),
    ]
    print(_render_table(rows, columns))
    return 0


# ---------------------------------------------------------------------------
# argument parsing
# ---------------------------------------------------------------------------

def _add_common_output(p: argparse.ArgumentParser) -> None:
    p.add_argument("--format", choices=("table", "csv", "json"), default="table", help="output format (default: table)")
    p.add_argument("-o", "--output", help="write results to this file instead of stdout")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="crisprkit",
        description="CRISPR guide RNA design, off-target scanning and knockout analysis.",
        epilog="Research/educational software. Validate guides with independent tools before wet-lab use.",
    )
    parser.add_argument("--version", action="version", version=f"crisprkit {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    d = sub.add_parser("design", help="find and rank guides in a FASTA file")
    d.add_argument("input", help="FASTA file with the target sequence(s)")
    d.add_argument("-n", "--nuclease", default="SpCas9", help="nuclease (default: SpCas9; see 'crisprkit nucleases')")
    d.add_argument("--min-gc", type=float, default=0.30, help="minimum GC fraction (default 0.30)")
    d.add_argument("--max-gc", type=float, default=0.80, help="maximum GC fraction (default 0.80)")
    d.add_argument("--min-score", type=float, default=0.0, help="drop guides below this heuristic score")
    d.add_argument("-r", "--reference", help="FASTA to scan for off-targets (enables specificity scoring)")
    d.add_argument("-m", "--max-mismatches", type=int, default=3, help="max mismatches for off-targets (default 3)")
    d.add_argument("--include-nag", action="store_true", help="also accept SpCas9's weak NAG PAM for off-targets")
    d.add_argument("--target-absent", action="store_true", help="target is NOT part of --reference (count perfect matches as off-targets)")
    d.add_argument("--offtarget-top", type=int, default=50, help="scan only the best N guides for off-targets, 0 = all (default 50)")
    d.add_argument("--sort-by", choices=SORT_MODES, default="combined", help="ranking (default: combined)")
    d.add_argument("--top", type=int, default=20, help="rows to show, 0 = all (default 20)")
    _add_common_output(d)
    d.set_defaults(func=_cmd_design)

    o = sub.add_parser("offtargets", help="scan a reference for sites similar to one guide")
    o.add_argument("-g", "--guide", required=True, help="guide sequence (DNA letters, 5'->3', without PAM)")
    o.add_argument("-r", "--reference", required=True, help="reference FASTA")
    o.add_argument("-n", "--nuclease", default="SpCas9")
    o.add_argument("-m", "--max-mismatches", type=int, default=3)
    o.add_argument("--include-nag", action="store_true")
    o.add_argument("--target-absent", action="store_true", help="do not treat a perfect match as the on-target site")
    _add_common_output(o)
    o.set_defaults(func=_cmd_offtargets)

    k = sub.add_parser("knockout", help="rank guides for knocking out a coding sequence")
    k.add_argument("input", help="FASTA with the CDS (ATG...stop, forward strand)")
    k.add_argument("-n", "--nuclease", default="SpCas9")
    k.add_argument("--model", choices=MODELS, default="uniform", help="indel outcome model (default: uniform)")
    k.add_argument("--max-deletion", type=int, default=12)
    k.add_argument("--max-insertion", type=int, default=2)
    k.add_argument("--min-gc", type=float, default=0.30)
    k.add_argument("--max-gc", type=float, default=0.80)
    k.add_argument("--top", type=int, default=15, help="rows per sequence, 0 = all (default 15)")
    _add_common_output(k)
    k.set_defaults(func=_cmd_knockout)

    n = sub.add_parser("nucleases", help="list supported nucleases")
    n.set_defaults(func=_cmd_nucleases)
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except (ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
