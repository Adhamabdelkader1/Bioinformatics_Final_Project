#!/usr/bin/env python3
"""Command line interface.

  python cli.py simulate   --out data/demo --length 2000 --coverage 30 --error-rate 0.01 --seed 1
  python cli.py clean      --reads data/demo/reads.fasta --reference data/demo/reference.fasta \
                           --k 21 --pipeline auto_tb --out results/demo
  python cli.py histogram  --reads data/demo/reads.fasta --k 21
  python cli.py experiments --which grid --ks 21 --out results
  python cli.py demo
"""
import argparse
import os
import sys

from kmerclean import experiments as ex
from kmerclean.clean import PIPELINES, run_pipeline
from kmerclean.evaluate import Truth, evaluate_cleaning, assemble_contigs
from kmerclean.graph import DeBruijnGraph
from kmerclean.kmers import auto_threshold, count_histogram, count_kmers, text_histogram
from kmerclean.simulate import (random_reference, read_fasta, simulate_reads,
                                write_error_log, write_fasta)


def cmd_simulate(a):
    os.makedirs(a.out, exist_ok=True)
    ref = random_reference(a.length, a.seed)
    vpos = a.length // 2 if a.variant_fraction > 0 else None
    d = simulate_reads(ref, a.read_len, a.coverage, a.error_rate, a.seed,
                       variant_pos=vpos, variant_fraction=a.variant_fraction)
    write_fasta(os.path.join(a.out, "reference.fasta"), [("reference", ref)])
    if d.alt_reference:
        write_fasta(os.path.join(a.out, "alt_reference.fasta"), [("alt_reference", d.alt_reference)])
    write_fasta(os.path.join(a.out, "reads.fasta"),
                [(f"read{i}_start{s}_{h}", r) for i, (r, s, h) in enumerate(zip(d.reads, d.starts, d.haplotypes))])
    write_error_log(os.path.join(a.out, "error_log.tsv"), d.errors)
    print(f"wrote {len(d.reads)} reads, {len(d.errors)} injected errors -> {a.out}")


def _print_summary(title, g):
    s = g.summary()
    print(f"{title}: " + ", ".join(f"{k}={v}" for k, v in s.items()))


def cmd_clean(a):
    reads = [seq for _id, seq in read_fasta(a.reads)]
    counts = count_kmers(reads, a.k)
    steps = PIPELINES[a.pipeline]
    cleaned, log = run_pipeline(counts, a.k, steps)
    os.makedirs(a.out, exist_ok=True)
    _print_summary("before", DeBruijnGraph(counts, a.k))
    _print_summary("after ", DeBruijnGraph(cleaned, a.k)) if cleaned else print("after : empty graph")
    for entry in log:
        print(f"step {entry['step']:<10} removed {len(entry['removed']):>6} k-mers  {entry['detail']}")
    contigs = assemble_contigs(cleaned, a.k)
    write_fasta(os.path.join(a.out, "contigs.fasta"), [(f"contig{i}_len{len(c)}", c) for i, c in enumerate(contigs)])
    with open(os.path.join(a.out, "removed_kmers.tsv"), "w") as fh:
        fh.write("step\tkmer\tmultiplicity\n")
        for entry in log:
            for km in sorted(entry["removed"]):
                fh.write(f"{entry['step']}\t{km}\t{counts[km]}\n")
    print(f"{len(contigs)} contigs (longest {len(contigs[0]) if contigs else 0}) -> {a.out}/contigs.fasta")
    if a.reference:
        ref = read_fasta(a.reference)[0][1]
        ev = evaluate_cleaning(counts, cleaned, Truth(ref, a.k), a.k)
        keys = ["error_kmers_before", "error_kmers_after", "true_removed", "ref_recall",
                "n_contigs", "n50", "correct_frac", "exact", "edit_dist_single"]
        print("evaluation:", ", ".join(f"{k}={ev[k]}" for k in keys))


def cmd_histogram(a):
    reads = [seq for _id, seq in read_fasta(a.reads)]
    h = count_histogram(count_kmers(reads, a.k))
    print(text_histogram(h, max_rows=a.rows))
    print(f"\nautomatic threshold: remove k-mers with multiplicity < {auto_threshold(h)}")


def cmd_experiments(a):
    os.makedirs(a.out, exist_ok=True)
    if a.which in ("grid", "all"):
        ks = [int(x) for x in a.ks.split(",")]
        tag = "_k" + "-".join(map(str, ks))
        ex.grid_experiment(os.path.join(a.out, f"grid{tag}.csv"), ks, [0.0, 0.005, 0.01, 0.02],
                           [10, 30, 60], a.reps)
    if a.which in ("variant", "all"):
        ex.variant_experiment(os.path.join(a.out, "variant.csv"),
                              [0.02, 0.05, 0.1, 0.2, 0.3, 0.5], [20, 40], a.reps)
    if a.which in ("histogram", "all"):
        hc, hn, t = ex.histogram_experiment(os.path.join(a.out, "kmer"))
        print("clean reads:\n" + text_histogram(hc, 12) + "\n\nnoisy reads (1% errors):\n" + text_histogram(hn, 12))
        print(f"\nautomatic threshold on noisy histogram: {t}")


def cmd_demo(a):
    print("== 1. simulate 2 kb reference, 30x reads, 1% substitution errors ==")
    ref = random_reference(2000, 1)
    d = simulate_reads(ref, 100, 30, 0.01, 1)
    k = 21
    counts = count_kmers(d.reads, k)
    print(f"{len(d.reads)} reads, {len(d.errors)} injected errors, {len(counts)} distinct {k}-mers\n")
    print("== 2. k-mer multiplicity histogram ==")
    h = count_histogram(counts)
    print(text_histogram(h, 10))
    print(f"\nautomatic threshold = {auto_threshold(h)}\n")
    print("== 3. pipelines ==")
    truth = Truth(ref, k)
    print(f"{'pipeline':<9}{'kept':>7}{'errors left':>12}{'true lost':>10}{'contigs':>9}{'N50':>6}  exact")
    for name, steps in PIPELINES.items():
        cleaned, _ = run_pipeline(counts, k, steps)
        ev = evaluate_cleaning(counts, cleaned, truth, k)
        print(f"{name:<9}{ev['kmers_after']:>7}{ev['error_kmers_after']:>12}{ev['true_removed']:>10}"
              f"{ev['n_contigs']:>9}{ev['n50']:>6}  {'yes' if ev['exact'] else 'no'}")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("simulate"); s.set_defaults(fn=cmd_simulate)
    s.add_argument("--out", required=True); s.add_argument("--length", type=int, default=2000)
    s.add_argument("--read-len", type=int, default=100); s.add_argument("--coverage", type=float, default=30)
    s.add_argument("--error-rate", type=float, default=0.01); s.add_argument("--seed", type=int, default=1)
    s.add_argument("--variant-fraction", type=float, default=0.0)

    c = sub.add_parser("clean"); c.set_defaults(fn=cmd_clean)
    c.add_argument("--reads", required=True); c.add_argument("--k", type=int, default=21)
    c.add_argument("--pipeline", choices=list(PIPELINES), default="auto_tb")
    c.add_argument("--reference"); c.add_argument("--out", required=True)

    h = sub.add_parser("histogram"); h.set_defaults(fn=cmd_histogram)
    h.add_argument("--reads", required=True); h.add_argument("--k", type=int, default=21)
    h.add_argument("--rows", type=int, default=25)

    e = sub.add_parser("experiments"); e.set_defaults(fn=cmd_experiments)
    e.add_argument("--which", choices=["grid", "variant", "histogram", "all"], default="all")
    e.add_argument("--ks", default="15,21,31"); e.add_argument("--reps", type=int, default=5)
    e.add_argument("--out", default="results")

    d = sub.add_parser("demo"); d.set_defaults(fn=cmd_demo)
    a = p.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
