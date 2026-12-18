# K-mer Error Detection and Graph Cleaning: Technical Report

## 1. Question

Sequencing errors create k-mers that do not exist in the genome. In a De Bruijn graph these become
tips, bubbles and extra branches that break assembly. Removing them is necessary, but every cleaning
rule can also remove **genuine** k-mers (low coverage regions, sequence ends, real low-frequency variants).

> How well do simple, transparent cleaning rules remove error structure, how many true k-mers do they
> destroy, and under which coverage, error rate and k does each rule fail?

## 2. Method

**Simulation.** A random 2 kb reference with no repeated 15-mer (so the correct assembly is unique).
Reads: 100 bp, uniform start positions (plus one forced read at each end), substitution errors with
independent per-base probability, every error logged (read, position, reference position, base change).
Optionally one SNP is carried by a fraction *f* of reads.

**Graph.** Each distinct k-mer is an edge from its (k-1)-prefix to its (k-1)-suffix with weight = multiplicity.
A unitig is a maximal non-branching path; contigs are the unitigs of the (cleaned) graph.

**Rules.** `threshold` (fixed or automatic from the histogram), `tips`, `bubbles`, and a conservative `extend`
step (definitions in README). Seven pipelines were compared:
`none`, `thr2`, `thr5`, `auto`, `tb`, `auto_tb`, `full`.

**Ground truth and measures.** Because the reference is known, each k-mer is classified as true or error.
Reported: error k-mers remaining, true k-mers kept (recall), k-mer precision, number of contigs,
N50 / reference length, whether the assembly is exactly the reference, and `true_removed` (genuine k-mers deleted).

**Design.** Grid: k in {15, 21, 31} x error rate in {0, 0.5, 1, 2}% x coverage in {10, 30, 60}x x 5 seeds = 180 datasets,
each cleaned by 7 pipelines (1260 rows). Variant study: k=21, 1% errors, coverage {20, 40}x, SNP allele fraction
{2, 5, 10, 20, 30, 50}% x 10 seeds = 120 datasets x 7 pipelines. Full tables: `results/summary.md`; raw rows: `results/*.csv`.

**Validation.** 41 automated tests, including known answers (k-mer counts, degrees of `ATGGCGTGCA`, edit distance
kitten/sitting = 3), planted tips and bubbles that must be removed without touching the true path, a heterozygous 50/50 bubble
that must not be deleted, a banded-vs-full edit-distance cross-check on random pairs, and reproducibility of the simulator.

## 3. Results

**3.1 Errors reshape the graph (Fig. 1, Fig. 4).** Error-free 30x reads give 1,980 edges, 0 branching nodes and a single unitig.
At 1% errors the same data has 10,951 edges (82% of them errors), 652 branching nodes, 202 tips, 273 bubble branches and 1,142 unitigs.
In the k-mer spectrum the errors form a spike at multiplicity 1 (about 9,000 distinct k-mers) while true k-mers form a peak near the coverage.

**3.2 Fixed thresholds trade one failure for the other (Fig. 2).**
`thr2` leaves errors that grow with coverage because repeated errors reach multiplicity 2: 273 error k-mers at 1%/30x, 1,064 at 1%/60x, 2,684 at 2%/60x (k=21).
`thr5` removes essentially all errors (mean 0.3 left in runs with errors) but deletes a mean of 181 genuine k-mers per run (worst case 1,370) and keeps only 74% of true k-mers at 10x (all k and error rates pooled).

**3.3 The histogram-based threshold adapts.** The chosen cut-off rose with coverage and error rate (about 2.3 at 10x, 3.5-4.4 at 30x, 4.3-5.6 at 60x for 1-2% errors; about 1.5 on error-free data).
At 30x and 60x it left 0-3 error k-mers at k=21 and kept 97.9-99.3% of true k-mers. At 10x it is weaker: 7-32 errors left and 92.4-97.4% of true k-mers kept.

**3.4 Structure-only cleaning keeps true k-mers but cannot cope with dense errors.** `tb` lost on average only 0.2 true k-mers per run
(recall 0.998) and cut errors from 8,125 to 1,054 on average. But when errors overlap (2%, 60x: 6,794 errors remain) paths branch inside each other and
tip/bubble detection no longer isolates them: N50 stays at 0.02 of the reference. Coverage-based filtering is what makes structural rules effective;
`auto_tb` reaches 31 error k-mers on average and N50 = 0.85 of the reference.

**3.5 A threshold trims sequence ends; `extend` repairs this.** Thresholding alone never gave an exact reconstruction with errors present (0% for `thr2`, `thr5`, `auto`, `auto_tb`),
because k-mers within about one read length of the reference ends are covered by few reads and fall below the threshold.
Conservative extension raised the exact-reconstruction rate to 98% (error-free), 58% (0.5%), 42% (1%) and 9% (2%) and reduced mean true k-mers lost from 30.0 to 6.2.
The price is some error k-mers returning at low coverage (mean 47 vs 31 overall; at k=21 and 10x, 14, 46 and 160 with 0.5, 1 and 2% errors).

**3.6 k matters (table "Effect of k").** With errors, smaller k is better in this repeat-free genome: at 1% errors the exact rate of `full` is 0.67 / 0.40 / 0.20 for k = 15 / 21 / 31,
because the chance that a k-mer from a read contains no error is (1-e)^k. This must not be generalised: larger k helps against repeats, which this genome does not contain.

**3.7 Over-cleaning of genuine variation (Fig. 3).** At 40x with 1% errors:
the automatic threshold keeps 73% of the variant k-mers when the SNP is at 20% and 93% at 30%; adding the bubble rule drops these to 10% and 50%.
At 5% and 10% allele fraction `auto_tb` and `full` keep none. At 50% every rule keeps the variant, because the 50/50 bubble is not popped.
The bubble rule removes a branch when it has less than 0.5x the coverage of its competitor, i.e. when f/(1-f) < 0.5, which predicts a cut-off near f = 1/3, consistent with the observed transition between 20% and 50%.
Meanwhile `thr2` keeps the 10% variant (1.00 at 40x) but leaves a mean of 455 error k-mers in those datasets. No rule tested separates a 2-5% real allele from errors at these coverages.

## 4. Conclusions

1. Use coverage information first (histogram-derived threshold), then structure (tips and bubbles), then rescue ends. Each stage fixes what the previous one breaks, and the combination (`full`) is closest to the best trade-off in Fig. 2.
2. No cleaning rule is free: `thr5` buys zero errors with 9% of the genome, `auto_tb` buys a clean graph with the loss of every allele below roughly 1/3 frequency.
3. Cleaning assumes one dominant sequence. For diploid, mixed or low-frequency-variant samples, bubble popping and high thresholds are exactly the wrong tool; keep the removed-k-mer log (`removed_kmers.tsv`) and report what was deleted.

## 5. Limitations

Single-stranded reads, substitutions only, uniform coverage and error rate, a 2 kb repeat-free genome, 5 to 10 replicates per condition and no significance tests.
A repeat longer than k fragments the assembly even from perfect reads (tested), and the interaction of repeats with cleaning is the subject of Project 17.
Bubble detection follows the best-supported competing path greedily rather than enumerating paths.
The `extend` rule can re-admit errors when coverage is low (shown in 3.5). Real data would also need indel handling, canonical k-mers and non-uniform coverage.
