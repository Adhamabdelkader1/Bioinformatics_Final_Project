# Experiment summary

Grid: 180 simulated datasets x 7 pipelines = 1260 rows (k in {15,21,31}, error rate in {0, 0.5%, 1%, 2%}, coverage in {10x, 30x, 60x}, 5 seeds each, 2 kb repeat-free reference, 100 bp reads). Variant study: 120 datasets x 7 pipelines. All numbers are means over replicates; raw rows are in the CSV files.

## 1. Overall comparison of pipelines (all conditions pooled)

| Pipeline | Error k-mers left | k-mer precision | True k-mers kept (recall) | Contigs | N50 / ref length | Exact reconstruction rate |
|---|---|---|---|---|---|---|
| none | 8125 | 0.431 | 0.998 | 937.8 | 0.261 | 0.24 |
| thr2 (t=2) | 417 | 0.874 | 0.987 | 82.5 | 0.378 | 0.00 |
| thr5 (t=5) | 0 | 1.000 | 0.906 | 9.4 | 0.677 | 0.00 |
| auto-threshold | 80 | 0.989 | 0.983 | 9.4 | 0.820 | 0.11 |
| tips+bubbles | 1054 | 0.793 | 0.998 | 112.1 | 0.431 | 0.27 |
| auto + tips+bubbles | 31 | 0.993 | 0.983 | 5.0 | 0.851 | 0.11 |
| auto + tips+bubbles + extend | 47 | 0.985 | 0.995 | 5.4 | 0.863 | 0.52 |

## Exact reconstruction rate by error rate (k and coverage pooled)

Exact = the graph spells one contig identical to the reference. Thresholding alone never reaches it, because k-mers at the two ends of the reference are covered by few reads and get deleted; `extend` repairs that.

| Error rate | none | thr2 (t=2) | thr5 (t=5) | auto-threshold | tips+bubbles | auto + tips+bubbles | auto + tips+bubbles + extend |
|---|---|---|---|---|---|---|---|
| 0% | 0.98 | 0.00 | 0.00 | 0.44 | 0.98 | 0.44 | 0.98 |
| 0.5% | 0.00 | 0.00 | 0.00 | 0.00 | 0.09 | 0.00 | 0.58 |
| 1% | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.42 |
| 2% | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.09 |

## Error k-mers remaining after cleaning (k=21)

| Error rate | Coverage | none | thr2 (t=2) | auto-threshold | tips+bubbles | auto + tips+bubbles | auto + tips+bubbles + extend |
|---|---|---|---|---|---|---|---|
| 0.5% | 10x | 1557 | 8 | 7 | 33 | 1 | 14 |
| 0.5% | 30x | 4554 | 69 | 0 | 39 | 0 | 1 |
| 0.5% | 60x | 9165 | 363 | 0 | 205 | 0 | 0 |
| 1% | 10x | 3016 | 41 | 23 | 188 | 3 | 46 |
| 1% | 30x | 8973 | 273 | 0 | 428 | 0 | 4 |
| 1% | 60x | 17355 | 1064 | 0 | 1266 | 0 | 0 |
| 2% | 10x | 5538 | 86 | 32 | 1000 | 13 | 160 |
| 2% | 30x | 16198 | 699 | 1 | 2708 | 1 | 12 |
| 2% | 60x | 30601 | 2684 | 3 | 6794 | 0 | 5 |

## Fraction of true reference k-mers kept (k=21)

| Error rate | Coverage | none | thr2 (t=2) | auto-threshold | tips+bubbles | auto + tips+bubbles | auto + tips+bubbles + extend |
|---|---|---|---|---|---|---|---|
| 0.5% | 10x | 1.000 | 0.984 | 0.974 | 0.999 | 0.974 | 0.992 |
| 0.5% | 30x | 0.999 | 0.995 | 0.988 | 0.999 | 0.988 | 0.999 |
| 0.5% | 60x | 1.000 | 0.998 | 0.993 | 1.000 | 0.993 | 0.999 |
| 1% | 10x | 0.998 | 0.981 | 0.962 | 0.998 | 0.962 | 0.994 |
| 1% | 30x | 0.999 | 0.995 | 0.990 | 0.999 | 0.990 | 0.998 |
| 1% | 60x | 1.000 | 0.997 | 0.993 | 1.000 | 0.993 | 0.999 |
| 2% | 10x | 0.989 | 0.955 | 0.924 | 0.989 | 0.924 | 0.965 |
| 2% | 30x | 0.997 | 0.993 | 0.979 | 0.997 | 0.979 | 0.996 |
| 2% | 60x | 0.999 | 0.996 | 0.990 | 0.999 | 0.990 | 0.998 |

## N50 as a fraction of reference length (k=21; 1.0 = one full-length contig)

| Error rate | Coverage | none | thr2 (t=2) | auto-threshold | tips+bubbles | auto + tips+bubbles | auto + tips+bubbles + extend |
|---|---|---|---|---|---|---|---|
| 0.5% | 10x | 0.02 | 0.69 | 0.60 | 0.88 | 0.70 | 0.86 |
| 0.5% | 30x | 0.02 | 0.39 | 0.99 | 0.81 | 0.99 | 1.00 |
| 0.5% | 60x | 0.01 | 0.04 | 0.99 | 0.20 | 0.99 | 1.00 |
| 1% | 10x | 0.02 | 0.42 | 0.35 | 0.22 | 0.51 | 0.49 |
| 1% | 30x | 0.02 | 0.05 | 0.99 | 0.06 | 0.99 | 1.00 |
| 1% | 60x | 0.02 | 0.02 | 0.99 | 0.02 | 0.99 | 1.00 |
| 2% | 10x | 0.02 | 0.09 | 0.09 | 0.03 | 0.24 | 0.24 |
| 2% | 30x | 0.02 | 0.02 | 0.90 | 0.02 | 0.90 | 0.88 |
| 2% | 60x | 0.02 | 0.01 | 0.90 | 0.02 | 0.99 | 0.95 |

## Effect of k (coverage pooled)

| k | Error rate | Exact rate: auto+tb | Exact rate: full | N50 frac: auto+tb | N50 frac: full |
|---|---|---|---|---|---|
| 15 | 0% | 0.40 | 1.00 | 1.00 | 1.00 |
| 15 | 0.5% | 0.00 | 0.67 | 0.92 | 0.97 |
| 15 | 1% | 0.00 | 0.67 | 0.90 | 0.93 |
| 15 | 2% | 0.00 | 0.13 | 0.76 | 0.73 |
| 21 | 0% | 0.53 | 1.00 | 1.00 | 1.00 |
| 21 | 0.5% | 0.00 | 0.60 | 0.89 | 0.95 |
| 21 | 1% | 0.00 | 0.40 | 0.83 | 0.83 |
| 21 | 2% | 0.00 | 0.13 | 0.71 | 0.69 |
| 31 | 0% | 0.40 | 0.93 | 0.95 | 0.98 |
| 31 | 0.5% | 0.00 | 0.47 | 0.84 | 0.92 |
| 31 | 1% | 0.00 | 0.20 | 0.75 | 0.77 |
| 31 | 2% | 0.00 | 0.00 | 0.65 | 0.59 |

## What errors do to the De Bruijn graph (k=21, 30x, before cleaning)

| Error rate | Edges (distinct k-mers) | Branching nodes | Sources (dead starts) | Sinks (dead ends) | Tips | Bubble branches | Unitigs |
|---|---|---|---|---|---|---|---|
| 0% | 1980 | 0 | 1 | 1 | 0 | 0 | 1 |
| 0.5% | 6532 | 379 | 52 | 62 | 113 | 153 | 643 |
| 1% | 10951 | 652 | 104 | 100 | 202 | 273 | 1142 |
| 2% | 18172 | 1021 | 180 | 185 | 356 | 392 | 1855 |

## Threshold chosen automatically from the histogram (mean, all k)

| Error rate | 10x | 30x | 60x |
|---|---|---|---|
| 0% | 1.4 | 1.6 | 1.6 |
| 0.5% | 2.3 | 3.8 | 4.5 |
| 1% | 2.3 | 3.5 | 4.3 |
| 2% | 2.2 | 4.4 | 5.6 |

## Over-cleaning: genuine k-mers removed (all grid runs)

| Pipeline | Mean true k-mers removed | Worst run | Fraction of runs losing >=1 true k-mer |
|---|---|---|---|
| none | 0.0 | 0 | 0.00 |
| thr2 (t=2) | 20.9 | 261 | 1.00 |
| thr5 (t=5) | 181.5 | 1370 | 1.00 |
| auto-threshold | 30.0 | 287 | 0.87 |
| tips+bubbles | 0.2 | 10 | 0.04 |
| auto + tips+bubbles | 30.0 | 287 | 0.88 |
| auto + tips+bubbles + extend | 6.2 | 99 | 0.26 |

(`true_removed` counts k-mers present in the reference or alt allele that were observed in reads and then deleted.)

## Genuine minor variant retained (SNP at allele fraction f; k=21, 1% errors, 20x)

| Allele fraction | thr2 (t=2) | thr5 (t=5) | auto-threshold | tips+bubbles | auto + tips+bubbles | auto + tips+bubbles + extend |
|---|---|---|---|---|---|---|
| 2% | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| 5% | 0.03 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| 10% | 0.28 | 0.05 | 0.18 | 0.25 | 0.04 | 0.12 |
| 20% | 0.67 | 0.18 | 0.34 | 0.54 | 0.10 | 0.15 |
| 30% | 0.92 | 0.39 | 0.59 | 0.70 | 0.22 | 0.35 |
| 50% | 1.00 | 0.94 | 0.99 | 1.00 | 0.99 | 1.00 |

## Genuine minor variant retained (SNP at allele fraction f; k=21, 1% errors, 40x)

| Allele fraction | thr2 (t=2) | thr5 (t=5) | auto-threshold | tips+bubbles | auto + tips+bubbles | auto + tips+bubbles + extend |
|---|---|---|---|---|---|---|
| 2% | 0.43 | 0.00 | 0.00 | 0.22 | 0.00 | 0.00 |
| 5% | 0.66 | 0.06 | 0.12 | 0.56 | 0.00 | 0.00 |
| 10% | 1.00 | 0.22 | 0.19 | 0.56 | 0.00 | 0.00 |
| 20% | 0.96 | 0.64 | 0.73 | 0.80 | 0.10 | 0.10 |
| 30% | 1.00 | 0.90 | 0.93 | 0.80 | 0.50 | 0.50 |
| 50% | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
