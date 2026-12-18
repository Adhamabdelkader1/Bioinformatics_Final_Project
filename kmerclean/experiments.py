"""Controlled experiments: error-rate x coverage x k grid, and a minor-variant study.

Every dataset is generated from an explicit seed, every run writes one CSV row per
(dataset, pipeline), and nothing is averaged before the raw rows are saved.
"""
import csv
import itertools
import time

from .clean import PIPELINES, run_pipeline
from .evaluate import Truth, evaluate_cleaning
from .graph import DeBruijnGraph
from .kmers import auto_threshold, count_histogram, count_kmers
from .simulate import random_reference, simulate_reads

READ_LEN = 100


def run_dataset(length, k, error_rate, coverage, seed, pipelines=None,
                variant_fraction=0.0, read_len=READ_LEN):
    """Simulate one dataset and evaluate every pipeline on it; return list of row dicts."""
    pipelines = pipelines or list(PIPELINES)
    ref = random_reference(length, seed, unique_k=15)
    vpos = length // 2 if variant_fraction > 0 else None
    data = simulate_reads(ref, read_len, coverage, error_rate, seed,
                          variant_pos=vpos, variant_fraction=variant_fraction)
    counts = count_kmers(data.reads, k)
    truth = Truth(ref, k, data.alt_reference)
    gsum = DeBruijnGraph(counts, k).summary()
    base = {
        "length": length, "k": k, "error_rate": error_rate, "coverage": coverage,
        "seed": seed, "variant_fraction": variant_fraction,
        "n_reads": len(data.reads), "n_errors_injected": len(data.errors),
    }
    base.update({f"g_{key}": v for key, v in gsum.items()})
    rows = []
    for name in pipelines:
        steps = PIPELINES[name]
        cleaned, log = run_pipeline(counts, k, steps)
        row = dict(base)
        row["pipeline"] = name
        thr = [entry["detail"].get("t") for entry in log if entry["step"] == "threshold"]
        row["threshold_used"] = thr[0] if thr else ""
        row.update(evaluate_cleaning(counts, cleaned, truth, k))
        rows.append(row)
    return rows


def write_rows(path, rows):
    if not rows:
        return
    cols = list(rows[0].keys())
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: ("" if r.get(c) is None else r.get(c)) for c in cols})


def grid_experiment(out_csv, ks, error_rates, coverages, reps, length=2000,
                    pipelines=None, seed0=1000, verbose=True):
    rows, t0 = [], time.time()
    combos = list(itertools.product(ks, error_rates, coverages, range(reps)))
    for i, (k, e, c, rep) in enumerate(combos, 1):
        rows += run_dataset(length, k, e, c, seed0 + rep, pipelines)
        if verbose and (i % 10 == 0 or i == len(combos)):
            print(f"  grid {i}/{len(combos)}  ({time.time() - t0:.0f}s)", flush=True)
    write_rows(out_csv, rows)
    return rows


def variant_experiment(out_csv, fractions, coverages, reps, k=21, error_rate=0.01,
                       length=2000, pipelines=None, seed0=5000, verbose=True):
    rows, t0 = [], time.time()
    combos = list(itertools.product(fractions, coverages, range(reps)))
    for i, (f, c, rep) in enumerate(combos, 1):
        rows += run_dataset(length, k, error_rate, c, seed0 + rep, pipelines, variant_fraction=f)
        if verbose and (i % 10 == 0 or i == len(combos)):
            print(f"  variant {i}/{len(combos)}  ({time.time() - t0:.0f}s)", flush=True)
    write_rows(out_csv, rows)
    return rows


def histogram_experiment(out_prefix, k=21, coverage=30, error_rate=0.01, length=2000, seed=1):
    """Multiplicity histograms for clean and erroneous reads from the same reference."""
    ref = random_reference(length, seed)
    clean = simulate_reads(ref, READ_LEN, coverage, 0.0, seed)
    noisy = simulate_reads(ref, READ_LEN, coverage, error_rate, seed)
    hc = count_histogram(count_kmers(clean.reads, k))
    hn = count_histogram(count_kmers(noisy.reads, k))
    with open(f"{out_prefix}_histogram.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["multiplicity", "clean_kmers", "noisy_kmers"])
        for m in range(1, max(max(hc), max(hn)) + 1):
            w.writerow([m, hc.get(m, 0), hn.get(m, 0)])
    return hc, hn, auto_threshold(hn)
