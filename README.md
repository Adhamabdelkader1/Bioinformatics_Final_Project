# K-mer Error Detection and Graph Cleaning

**Project 16 · Introduction to Bioinformatics (Labs 8 and 10)**

A sequencer never reads a genome perfectly. One wrong base in a read corrupts every k-mer that
crosses it, and those false k-mers do not disappear when the reads are assembled: they become tips,
bubbles and extra branches in the De Bruijn graph, and the genome falls apart into hundreds of short
contigs.

This project builds that whole path in plain Python. It simulates reads whose true answer is known,
counts k-mers, reads the k-mer spectrum, builds the De Bruijn graph, cleans it with four rules
written out in the open, and compares the result with the known reference. The comparison is the
point of the project: it counts not only the error k-mers each rule removes, but the genuine k-mers
it destroys on the way. Real assemblers such as Velvet and SPAdes make the same three moves on graphs
millions of times larger; here the genome is 2 kb, so every step can be inspected.

> **The question.** How well do simple, transparent cleaning rules remove error structure, how many
> true k-mers do they destroy, and under which coverage, error rate and k does each rule fail?

| | |
|---|---|
| Language | Python 3.10+, standard library only (`matplotlib` is used only by `analyze.py`) |
| Code | 6 modules in `kmerclean/`, plus `cli.py` and `analyze.py`, about 1,200 lines |
| Tests | 41 automated tests, under one second, no dependencies |
| Experiments | 180 simulated datasets × 7 pipelines = 1,260 rows, plus a 120-dataset variant study |
| Output | `results/summary.md` (tables), `results/*.csv` (raw rows), 4 figures |

## How it works

```
   reference ── 2 kb random sequence, no repeated 15-mer, so the correct answer is unique
        │
        ▼
   simulate.py ── 100 bp reads · uniform coverage · substitution errors, every one logged
        │
        ▼
   kmers.py ──── k-mer multiplicities ──► spectrum ──► automatic threshold t
        │
        ▼
   graph.py ──── De Bruijn graph: k-mer = edge, weight = multiplicity
        │         tips · bubbles · branching nodes · unitigs
        ▼
   clean.py ──── threshold → tips + bubbles → extend         (7 named pipelines)
        │
        ▼
   evaluate.py ─ contigs vs the known reference
        │         error k-mers left · true k-mers lost · contigs · N50 · exact assembly?
        ▼
   experiments.py / analyze.py ── grid + variant study ──► CSVs ──► summary.md + 4 figures
```

**What errors actually do** (k=21, 30x, before any cleaning):

| Error rate | Edges (distinct k-mers) | Branching nodes | Tips | Bubble branches | Unitigs |
|---|---|---|---|---|---|
| 0% | 1,980 | 0 | 0 | 0 | 1 |
| 0.5% | 6,532 | 379 | 113 | 153 | 643 |
| 1% | 10,951 | 652 | 202 | 273 | 1,142 |
| 2% | 18,172 | 1,021 | 356 | 392 | 1,855 |

Perfect reads give one clean unitig: 1,980 edges and no branching at all. At 1% errors the same
genome gives 10,951 edges, 82% of them wrong, and the single unitig becomes 1,142. That is the damage
the cleaner has to undo, without undoing the genome with it.

## Headline results

All 180 grid conditions pooled, means over replicates:

| Pipeline | Error k-mers left | Precision | True k-mers kept | Contigs | N50 / reference | Exact assembly |
|---|---|---|---|---|---|---|
| `none` (no cleaning) | 8,125 | 0.431 | 0.998 | 937.8 | 0.261 | 24% |
| `thr2` (t=2) | 417 | 0.874 | 0.987 | 82.5 | 0.378 | 0% |
| `thr5` (t=5) | 0 | 1.000 | 0.906 | 9.4 | 0.677 | 0% |
| `auto` (histogram) | 80 | 0.989 | 0.983 | 9.4 | 0.820 | 11% |
| `tb` (tips + bubbles) | 1,054 | 0.793 | 0.998 | 112.1 | 0.431 | 27% |
| `auto_tb` | 31 | 0.993 | 0.983 | 5.0 | 0.851 | 11% |
| `full` (auto + tb + extend) | 47 | 0.985 | 0.995 | 5.4 | 0.863 | **52%** |

Six things the numbers say:

1. **Coverage first, structure second, rescue last.** Each stage fixes what the previous one breaks,
   and `full` is the only pipeline that both removes the errors and puts the genome back in one piece.
2. **A fixed threshold only moves the failure.** `thr5` leaves zero error k-mers and throws away 9.4%
   of the genome, and it still never rebuilds the reference exactly: k-mers near the two ends of the
   genome are covered by too few reads to survive a threshold.
3. **The histogram threshold adapts by itself.** It chooses t ≈ 2.3 at 10x, 3.5 to 4.4 at 30x and 4.3 to 5.6
   at 60x for 1 to 2% errors, and about 1.5 on error-free data.
4. **Structure alone cannot cope with dense errors.** `tb` costs almost no true k-mers (0.2 per run),
   but at 2% errors and 60x it leaves 6,794 errors and N50 stays at 0.02 of the genome: once error
   paths overlap, tip and bubble detection can no longer separate them.
5. **`extend` is what buys exact assemblies.** It lifts the exact-reconstruction rate from 11% to 52%
   and cuts the mean true k-mers lost from 30.0 to 6.2. The price is that a few errors return at low
   coverage (mean 47 vs 31 error k-mers left).
6. **Cleaning eats real variation.** At 40x with 1% errors, the automatic threshold keeps 73% of a
   genuine SNP's k-mers at 20% allele fraction and 93% at 30%. Adding the bubble rule drops those to
   10% and 50%, and at 10% or below nothing survives. The 0.5x bubble ratio predicts a cut-off near f = 1/3,
   and the measurements land exactly there.

## Quick start

```bash
# 41 tests, under a second, no setup
python -m unittest discover -s tests -t .

# end-to-end demo on 2 kb of simulated data: simulate, histogram, then every pipeline
python cli.py demo
```

The demo ends with this comparison (`full` is the last row: exact = yes, N50 = 2000):

```
pipeline    kept errors left true lost  contigs   N50  exact
none       10996        9016         0     1152    30  no
thr2        2131         158         7       40   127  no
thr5        1956           0        24        1  1976  no
auto        1958           0        22        1  1978  no
tb          2524         544         0       62    67  no
auto_tb     1958           0        22        1  1978  no
full        1980           0         0        1  2000  yes
```

The same stages, one command each, on your own files:

```bash
python cli.py simulate --out data/demo --length 2000 --coverage 30 --error-rate 0.01 --seed 1
python cli.py histogram --reads data/demo/reads.fasta --k 21
python cli.py clean --reads data/demo/reads.fasta --reference data/demo/reference.fasta \
                    --k 21 --pipeline full --out results/demo
#   -> results/demo/contigs.fasta          the assembly
#   -> results/demo/removed_kmers.tsv      every deleted k-mer, with the step that deleted it
```

Reproduce every number in this file and in `REPORT.md` (about 3 minutes in total, one core):

```bash
python cli.py experiments --which grid --ks 15 --reps 5
python cli.py experiments --which grid --ks 21 --reps 5
python cli.py experiments --which grid --ks 31 --reps 5
python cli.py experiments --which variant --reps 10
python cli.py experiments --which histogram
python analyze.py        # writes results/summary.md and the four figures
```

Everything is seeded: the same command always produces the same reads, the same error log and the
same CSV rows.

## The cleaning rules

Four rules, all explicit, and every removal is logged:

| Rule | What it does | Default |
|---|---|---|
| **threshold** | Delete k-mers whose multiplicity is below `t`. `t="auto"` takes the first valley in the k-mer spectrum after the error spike. | `t=2`, `t=5`, or `auto` |
| **tips** | Clip a dead-end path of at most `2k` edges when its mean multiplicity is below 0.5x the branch it competes with. | `2k`, ratio 0.5 |
| **bubbles** | Pop the weaker of two paths that start and end at the same nodes, at most `2k` edges, when its mean multiplicity is below 0.5x the competitor's. | `2k`, ratio 0.5 |
| **extend** | Conservative rescue. From every dead end of the cleaned graph, re-add a deleted k-mer only if it is the unambiguous continuation (best candidate at least 2x the runner-up). | 4k steps, ratio 2.0 |

Seven pipelines built from them:

`none` · `thr2` · `thr5` · `auto` · `tb` · `auto_tb` · `full` (= `auto` + tips + bubbles + `extend`)

## Figures

**Fig. 1. The k-mer spectrum.** Errors pile up at multiplicity 1; true k-mers form a peak near the
coverage. The gap between the two is what the automatic threshold looks for.

![k-mer spectrum](results/fig1_kmer_spectrum.png)

**Fig. 2. The trade-off.** Each pipeline placed by the error k-mers it leaves (right is worse) and the
true k-mers it destroys (up is worse). `full` and `auto_tb` sit closest to the origin.

![cleaning trade-off](results/fig2_tradeoff.png)

**Fig. 3. Over-cleaning genuine variation.** A real SNP carried by a small fraction of the reads is
deleted by the same rules that delete errors, up to about one third allele fraction.

![variant retention](results/fig3_variant_retention.png)

**Fig. 4. Structures created by errors.** Tips, bubbles and branching nodes all rise with the error
rate while the clean graph has none of them.

![graph structures](results/fig4_graph_structures.png)

## Repository layout and team

```
kmerclean/
  simulate.py     reference, reads, error log, optional SNP
  kmers.py        k-mer counting, spectrum, automatic threshold
  graph.py        De Bruijn graph, unitigs, tips, bubbles
  clean.py        the four rules, the seven pipelines, the removal log
  evaluate.py     ground truth, edit distance, contig statistics, evaluation
  experiments.py  grid, variant and histogram experiments -> CSV rows
cli.py            command-line interface for every stage
analyze.py        CSVs -> results/summary.md + the four figures
tests/            41 automated tests
data/demo/        a small ready-made dataset
results/          raw CSVs, summary tables, figures
REPORT.md         full write-up: question, method, results, conclusions
```

| File | Owner | What it contains | The question this part answers |
|---|---|---|---|
| `kmerclean/simulate.py` | Bassant Mostafa | repeat-free reference, read simulator, substitution errors with a full event log, optional minor SNP, FASTA and log I/O | How do you know the simulated data is right? |
| `kmerclean/kmers.py` | Mohamed Ebrahim | k-mer counting, multiplicity spectrum, automatic threshold, text histogram | How is the cut-off chosen from the spectrum, and why the first valley? |
| `kmerclean/graph.py` | Adham Abdelkader | De Bruijn multigraph, degrees, unitigs, tip and bubble detection, graph summary | Why does one wrong base become a tip and not just one wrong k-mer? |
| `kmerclean/clean.py` | Adham Abdelkader | the four cleaning rules, the seven pipelines, the per-step removal log | What does each rule cost in genuine k-mers? |
| `kmerclean/evaluate.py` | Doaa Ahmed | ground truth sets, edit distance (full and banded), contig statistics, cleaning evaluation | Why measure N50 and not only the number of contigs? |
| `kmerclean/experiments.py` | Mohamed Ebrahim | error × coverage × k grid, variant study, histogram experiment; one CSV row per dataset and pipeline | What does the grid cover, and why those three axes? |
| `analyze.py` | Sama Mohamed | summary tables and the four figures, built only from the raw CSVs | What does each figure show? |
| `cli.py` | Zahraa Mohamed | command-line interface for simulate, histogram, clean, experiments, demo | How do you run any stage on your own data? |
| `tests/test_kmerclean.py` | Adham Abdelkader | 41 tests: known answers, planted tips and bubbles, invariants, failure analysis | How do you know the cleaner works, and not just runs? |
| `README.md`, `REPORT.md` | Zahraa Mohamed (README), Adham Abdelkader (report) | documentation and the full write-up | see `REPORT.md` |

## How the numbers were produced

* **Grid:** k ∈ {15, 21, 31} × error rate ∈ {0, 0.5, 1, 2}% × coverage ∈ {10x, 30x, 60x} × 5 seeds
  = 180 datasets, each cleaned by all 7 pipelines → 1,260 rows.
* **Variant study:** k=21, 1% errors, coverage ∈ {20x, 40x}, SNP allele fraction ∈ {2, 5, 10, 20, 30,
  50}% × 10 seeds = 120 datasets × 7 pipelines.
* **Ground truth:** because the reference is known, every k-mer is classified as true or error, so the
  evaluation can report both the errors removed and the true k-mers lost.
* **Validation:** 41 tests, including known answers (k-mer counts, degrees of `ATGGCGTGCA`, edit
  distance kitten → sitting = 3), planted tips and bubbles that must go without touching the true
  path, a 50/50 heterozygous bubble that must stay, a banded-vs-full edit-distance cross-check, and
  reproducibility of the simulator.

## Limitations

* Reads are single-stranded: no reverse complement, no canonical k-mers.
* Substitution errors only (no indels), uniform error rate and uniform coverage.
* The reference is 2 kb with no repeated 15-mer, so a failed assembly comes from errors or from
  cleaning, never from repeats. Repeats are tested separately: they break the assembly even with
  perfect reads (`TestLimitations.test_repeat_breaks_assembly_even_with_perfect_reads`).
* Bubble detection follows the best-supported competing path greedily; it is not an exhaustive path
  search.
* 5 to 10 replicates per condition, means reported without significance tests.
* Educational simulation, not a production assembler.

## Read more

`REPORT.md` has the full write-up: the question, the method, the results section by section, the
conclusions, and the same limitations in context. `results/summary.md` has every table the figures
are drawn from.
