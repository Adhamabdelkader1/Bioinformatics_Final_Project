# K-mer Error Detection and Graph Cleaning

Project 16 of the *Introduction to Bioinformatics* team-project portfolio (Labs 8 and 10).
Pure Python 3.10+ standard library; `matplotlib` is used **only** by `analyze.py` for figures.

The program simulates sequencing reads with known substitution errors, counts k-mers, builds a
De Bruijn graph (k-mers = edges, multiplicities kept), finds the structures that errors create
(tips, bubbles, branches), cleans the graph with transparent rules, and measures against ground
truth how much each rule helps **and how many genuine k-mers it destroys**.

## Quick start

```bash
python -m unittest discover -s tests -t .     # 41 tests, <1 s
python cli.py demo                            # end-to-end example, prints a pipeline comparison

# file-based workflow
python cli.py simulate --out data/demo --length 2000 --coverage 30 --error-rate 0.01 --seed 1
python cli.py histogram --reads data/demo/reads.fasta --k 21
python cli.py clean --reads data/demo/reads.fasta --reference data/demo/reference.fasta \
                    --k 21 --pipeline full --out results/demo
#   -> results/demo/contigs.fasta, results/demo/removed_kmers.tsv (every deleted k-mer, by step)

# reproduce all experiments (about 3 minutes in total, one core)
python cli.py experiments --which grid --ks 15 --reps 5
python cli.py experiments --which grid --ks 21 --reps 5
python cli.py experiments --which grid --ks 31 --reps 5
python cli.py experiments --which variant --reps 10
python cli.py experiments --which histogram
python analyze.py                             # results/summary.md + 4 figures
```

Everything is seeded: the same command always gives the same reads, error log, and CSV rows.

## Layout

| File | Role in the project | What it contains |
|---|---|---|
| `kmerclean/simulate.py` | Simulation developer | repeat-free random reference, read simulator, substitution errors with full event log, optional minor SNP, FASTA/log I/O |
| `kmerclean/kmers.py` | K-mer analysis developer | k-mer counting, multiplicity histogram, automatic threshold, text histogram |
| `kmerclean/graph.py` | Graph-cleaning developer | De Bruijn multigraph, degrees, unitigs, tip and bubble detection, graph summary |
| `kmerclean/clean.py` | Graph-cleaning developer | cleaning rules (threshold, tips, bubbles, extend) and the named pipelines |
| `kmerclean/evaluate.py` | Testing / integration lead | ground truth, edit distance (full + banded), contig statistics, cleaning evaluation |
| `kmerclean/experiments.py` | Error-model lead | grid, variant and histogram experiments writing raw CSV rows |
| `tests/test_kmerclean.py` | Testing / integration lead | 41 tests: known answers, planted tips/bubbles, invariants, failure analysis |
| `analyze.py`, `cli.py` | Integration | tables + figures; command-line interface |

## Cleaning rules (all explicit, all logged)

* **threshold** `t`: delete k-mers with multiplicity `< t`. `t="auto"` takes the first valley in the
  k-mer histogram after the error spike (1 means "nothing to remove").
* **tips**: delete dead-end paths of at most `2k` edges whose mean multiplicity is below `0.5x` that of the competing branch.
* **bubbles**: delete a branch of at most `2k` edges that has a competing path between the same two nodes
  if its mean multiplicity is below `0.5x` that of the best competing path.
* **extend** (conservative rescue): from every dead end of the cleaned graph, re-add a deleted k-mer only
  when it is the unambiguous continuation (best candidate at least 2x the runner-up).

Pipelines: `none`, `thr2`, `thr5`, `auto`, `tb` (tips+bubbles), `auto_tb`, `full` (= auto + tips+bubbles + extend).

## Limitations (also tested or measured, see REPORT.md)

* Reads are single-stranded; no reverse-complement / canonical k-mers.
* Only substitution errors (no indels), uniform error rate, uniform coverage.
* Reference is a 2 kb random sequence with no repeated 15-mer, so assembly failures are caused by
  errors or cleaning, **not** by repeats. A repeat makes the assembly fragment even with perfect reads
  (`TestLimitations.test_repeat_breaks_assembly_even_with_perfect_reads`).
* Bubble detection follows the best-supported competing path greedily; it is not an exhaustive path search.
* Experiments use 5 (grid) or 10 (variant) replicates; means are reported without significance tests.
* Educational simulation only; not a clinical or production assembler.
