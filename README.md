# crisprkit

A small, **dependency-free** Python toolkit for CRISPR guide RNA design: find PAM sites, score guides, scan for off-targets and estimate how likely a cut is to knock out a gene. Pure standard library, Python 3.9+, command line and Python API.

It started as a learning project in molecular biology and bioinformatics, so the code favours readability and explicit biology over cleverness. It is **research/educational software** - see [Limitations](#limitations) before using any guide in the lab.

## Features

| Area | What it does |
|---|---|
| **Guide finding** | Scans both strands for PAM-adjacent protospacers (SpCas9 `NGG`, SpCas9-NG `NG`, SaCas9 `NNGRRT`, Cas12a `TTTV`) and reports exact coordinates and the Cas cut position. |
| **On-target heuristic** | Transparent, rule-based 0-100 score with human-readable flags (GC content, `TTTT` Pol III terminator, homopolymers, `GGGG`, self-folding stem, base next to the PAM). |
| **Off-target scan** | Mismatch search (0-N mismatches, both strands, optional weak `NAG` PAM) against any FASTA, MIT-style per-site score and aggregate guide specificity. |
| **Knockout analysis** | For a CDS, simulates small indels at the cut and reports the share that cause a frameshift or a premature stop codon; warns about cuts near the 5'/3' ends. |
| **I/O** | FASTA reader/writer, table / CSV / JSON output. |
| **Quality** | 70 unit and end-to-end tests, CI on Python 3.9-3.13. |

## Install

```bash
git clone https://github.com/YOUR-USERNAME/crisprkit.git
cd crisprkit
pip install -e .            # add ".[dev]" to get pytest
```

No install needed to try it: `PYTHONPATH=src python -m crisprkit --help`.

## Quick start

The files in [`examples/`](examples) are **synthetic** (random codons, not a real gene) and are regenerated deterministically by `examples/make_example_data.py`.

### 1. Design guides

```console
$ crisprkit design examples/example_cds.fa --top 4
#  guide                  protospacer 5'->3'    PAM  cut after nt  GC%   score  spec.  off-targets 0/1/..mm  flags
-  ---------------------  --------------------  ---  ------------  ----  -----  -----  --------------------  -----
1  example_gene_48-67(+)  CGCCCGTAAGAACACCATCA  TGG  64            55.0  100.0  -      -
2  example_gene_50-69(-)  CATGATGGTGTTCTTACGGG  CGG  52            50.0  100.0  -      -
3  example_gene_54-73(-)  CTTCCATGATGGTGTTCTTA  CGG  56            40.0  100.0  -      -
4  example_gene_65-84(-)  TATATCGTTCGCTTCCATGA  TGG  67            40.0  100.0  -      -
```

`cut after nt` is the 1-based position of the last base 5' of the cut. `(+)`/`(-)` is the strand carrying the protospacer; coordinates are always on the forward strand.

### 2. Add a reference to evaluate specificity

```console
$ crisprkit design examples/example_cds.fa -r examples/example_reference.fa --top 4
#  guide                    protospacer 5'->3'    PAM  cut after nt  GC%   score  spec.  off-targets 0/1/..mm  flags
-  -----------------------  --------------------  ---  ------------  ----  -----  -----  --------------------  -----
1  example_gene_54-73(-)    CTTCCATGATGGTGTTCTTA  CGG  56            40.0  100.0  100.0  0/0/0/0
2  example_gene_248-267(+)  GGATGTATCAGACCTGCATG  TGG  264           50.0  100.0  99.3   0/0/1/0
3  example_gene_53-72(-)    TTCCATGATGGTGTTCTTAC  GGG  55            40.0  96.0   100.0  0/0/0/0
4  example_gene_196-215(+)  ACTTTGCGAACCGATCAGTC  TGG  212           50.0  96.0   100.0  0/0/0/0
```

The `off-targets` column counts sites with 0, 1, 2 and 3 mismatches (the intended target is excluded). Without `--reference` the specificity columns stay empty on purpose: scanning only the input would give a false sense of safety.

### 3. Inspect the off-targets of one guide

```console
$ crisprkit offtargets -g GGATGTATCAGACCTGCATG -r examples/example_reference.fa -m 4
2 hit(s) with <= 4 mismatch(es).
MIT-style specificity: 99.3 (one perfect match treated as the on-target site)
sequence      strand  start  end  site (mismatches in lower case)  PAM  mm  mm positions  MIT hit score
------------  ------  -----  ---  -------------------------------  ---  --  ------------  -------------
target_locus  +       548    567  GGATGTATCAGACCTGCATG             TGG  0                 100.0
paralog       +       448    467  GGATGTgTCAGACaTGCATG             TGG  2   7,14          0.7
```

### 4. Rank guides for a gene knockout

```console
$ crisprkit knockout examples/example_cds.fa --top 4
#  guide                    protospacer 5'->3'    PAM  cut after nt  codon  cut %CDS  score  frameshift%  PTC%  LoF%  priority  notes
-  -----------------------  --------------------  ---  ------------  -----  --------  -----  -----------  ----  ----  --------  -----
1  example_gene_248-267(+)  GGATGTATCAGACCTGCATG  TGG  264           88     58.7      100.0  69.1         71.8  71.8  85.9
2  example_gene_169-188(-)  ACCTTGGATTGCGCCGGGCA  CGG  171           57     38.0      100.0  69.1         70.9  70.9  85.5
3  example_gene_48-67(+)    CGCCCGTAAGAACACCATCA  TGG  64            22     14.2      100.0  69.1         69.1  69.1  84.5
4  example_gene_50-69(-)    CATGATGGTGTTCTTACGGG  CGG  52            18     11.6      100.0  69.1         69.1  69.1  84.5
```

Other options: `-n Cas12a` / `SaCas9` / `SpCas9-NG`, `--format csv|json`, `-o file`, `--sort-by`, `--model microhomology`. Run `crisprkit <command> --help` for everything, and `crisprkit nucleases` for the supported enzymes.

### Python API

```python
from crisprkit import read_fasta, design_guides, find_off_targets, analyze_cut

gene = read_fasta("examples/example_cds.fa")
ref = read_fasta("examples/example_reference.fa")

guides = design_guides(gene, "SpCas9", reference=ref, max_mismatches=3)
best = guides[0]
print(best.name, best.protospacer, best.pam, best.score, best.specificity)

hits = find_off_targets(best.protospacer, ref, "SpCas9", max_mismatches=3)
print([(h.seq_id, h.n_mismatches) for h in hits])

report = analyze_cut(gene[0].sequence, best.cut_site)
print(f"{report.lof_fraction:.0%} of simulated indels give a frameshift or premature stop")
```

## How it works

**Guide detection.** A zero-width regex look-ahead finds every (overlapping) PAM. For 3'-PAM enzymes the protospacer is the 20 nt (21 for SaCas9) immediately 5' of the PAM; for Cas12a it is the 23 nt 3' of the `TTTV` PAM. The minus strand is scanned as the reverse complement and coordinates are mapped back to the forward strand. SpCas9 cuts blunt, 3 bp upstream of the PAM; Cas12a's staggered cut is approximated at 18 nt. Windows containing `N` or running off the sequence end are skipped.

**On-target heuristic** (`crisprkit.scoring`). Start at 100 and subtract:

| Rule | Penalty |
|---|---|
| GC outside 40-70 % | 1.5 points per percentage point outside the window |
| `TTTT` (Pol III terminator) | 40 |
| homopolymer run >= 5 | 15 |
| `GGGG` | 10 |
| 4-bp self-complementary stem | 10 |
| T (or C) next to the PAM | 8 (or 4) |

These weights are hand-set rules of thumb, not a trained model. Plug in your own scorer with `design_guides(..., scorer=my_function)`.

**Off-target scoring** (`crisprkit.offtargets`). Every PAM-adjacent site in the reference is compared with the guide; sites within the mismatch limit are reported. The per-site score follows the structure of the Hsu *et al.* 2013 "MIT" scheme: the product of `(1 - w_i)` over mismatched positions (`w_i` rises towards the PAM-proximal seed), times a term that rewards mismatches that are spread apart, times `1 / m^2` for `m` mismatches. The guide specificity is `100 * 100 / (100 + sum of site scores)`.

**Knockout analysis** (`crisprkit.knockout`). Around the cut, every deletion window of 1-12 bp and every 1-2 bp insertion is applied to the CDS and translated. An event counts as loss-of-function (LoF) if it shifts the frame or introduces a premature stop codon. The `priority` column is `0.5 x guide score + 0.5 x 100 x LoF fraction`, minus penalties for cuts in the first 10 codons or the last 20 % of the CDS.

## Limitations

Read these before trusting any output:

- **The on-target score is a heuristic**, not a validated predictor. Cross-check candidate guides with established tools (CRISPOR, CHOPCHOP, Benchling) before ordering oligos.
- **MIT weights.** The 20 per-position weights were transcribed from the published scheme and not numerically cross-checked against a reference implementation in this repository; the formula structure was checked against the crisprScore implementation. Compare a few guides with CRISPOR before relying on absolute specificity values.
- **Off-target search is brute force**, mismatch-only (no DNA/RNA bulges) and fine for genes, plasmids and bacterial genomes - but too slow for a mammalian genome. Use Cas-OFFinder or CRISPOR there. Only the best `--offtarget-top` guides (default 50) are scanned.
- **The knockout model is a toy.** With the default `uniform` model every indel is equally likely, so the frameshift fraction is nearly the same for every guide (about two thirds); the discriminating signals are the cut position and the guide quality. Real indel spectra depend on sequence context - use inDelphi, FORECasT or Lindel for that. There is no exon/intron structure, so nonsense-mediated decay is not modelled. The `microhomology` model uses hand-set weights.
- No chromatin accessibility, no genome annotation, no gene-specific biology (e.g. alternative start codons or isoforms).
- The example data are random and synthetic.

## Project layout

```
src/crisprkit/
  sequence.py    DNA helpers, IUPAC, translation
  fasta.py       FASTA reader / writer
  nucleases.py   PAM + cut-site definitions
  guides.py      PAM scanning, guide extraction
  scoring.py     rule-based on-target heuristic
  offtargets.py  mismatch search, MIT-style scores
  design.py      end-to-end guide design pipeline
  knockout.py    indel / frameshift analysis
  cli.py         command-line interface
tests/           pytest suite
examples/        synthetic example data + generator script
```

## Development

```bash
pip install -e ".[dev]"
pytest
python examples/make_example_data.py   # regenerate the synthetic examples
```

## Roadmap

- HDR donor (ssODN) design with homology arms and a PAM-blocking mutation
- Base-editor (CBE/ABE) editing-window analysis
- Rule Set 2 / DeepSpCas9 adapters through the `scorer` hook
- Bulge-aware, indexed off-target search or a Cas-OFFinder wrapper
- GenBank/GFF input for exon-aware knockout analysis
- Optional matplotlib plots (cut-site map, off-target mismatch profile)

## Biology background

Cas9 is guided by a ~20-nt RNA spacer to the matching DNA next to a short PAM motif (`NGG` for *S. pyogenes* Cas9) and makes a double-strand break about 3 bp upstream of the PAM. In most cells the break is repaired by non-homologous end joining (NHEJ), which leaves small insertions or deletions; if their size is not a multiple of three the reading frame shifts and the gene is usually knocked out. Repair from a donor template by homology-directed repair (HDR) allows precise edits. Mismatched sites with a valid PAM can also be cut (off-targets), especially when the mismatches lie far from the PAM.

## References

- Jinek M. *et al.* (2012) *Science* 337:816-821.
- Cong L. *et al.* (2013) *Science* 339:819-823.
- Hsu P.D. *et al.* (2013) *Nat. Biotechnol.* 31:827-832.
- Doench J.G. *et al.* (2014) *Nat. Biotechnol.* 32:1262-1267; (2016) 34:184-191.
- Bae S. *et al.* (2014) *Nat. Methods* 11:705-706.
- Ran F.A. *et al.* (2015) *Nature* 520:186-191.
- Zetsche B. *et al.* (2015) *Cell* 163:759-771.
- Nishimasu H. *et al.* (2018) *Science* 361:1259-1262.
- Concordet J.-P. & Haeussler M. (2018) *Nucleic Acids Res.* 46:W242-W245.

## License

MIT - see [LICENSE](LICENSE).
