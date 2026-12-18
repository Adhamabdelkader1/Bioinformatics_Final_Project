#!/usr/bin/env python3
"""Aggregate raw experiment CSVs into results/summary.md and figures (matplotlib optional)."""
import csv
import glob
import os
import statistics as st
from collections import defaultdict

RES = "results"
PIPES = ["none", "thr2", "thr5", "auto", "tb", "auto_tb", "full"]
LABEL = {"none": "none", "thr2": "thr2 (t=2)", "thr5": "thr5 (t=5)", "auto": "auto-threshold",
         "tb": "tips+bubbles", "auto_tb": "auto + tips+bubbles", "full": "auto + tips+bubbles + extend"}


def load(pattern):
    rows = []
    for f in sorted(glob.glob(os.path.join(RES, pattern))):
        rows += list(csv.DictReader(open(f)))
    return rows


def val(r, m):
    x = r[m]
    return float(x) if x != "" else None


def mean(rows, metric):
    v = [val(r, metric) for r in rows]
    v = [x for x in v if x is not None]
    return st.mean(v) if v else None


def sel(rows, **kw):
    return [r for r in rows if all(r[k] == str(v) for k, v in kw.items())]


def md_table(header, body):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join(["---"] * len(header)) + "|"]
    out += ["| " + " | ".join(map(str, b)) + " |" for b in body]
    return "\n".join(out)


def f(x, d=3):
    return "-" if x is None else f"{x:.{d}f}"


def main():
    grid = load("grid_k*.csv")
    var = load("variant.csv")
    n_data = len({(r["k"], r["error_rate"], r["coverage"], r["seed"]) for r in grid})
    md = ["# Experiment summary", "",
          f"Grid: {n_data} simulated datasets x {len(PIPES)} pipelines = {len(grid)} rows "
          "(k in {15,21,31}, error rate in {0, 0.5%, 1%, 2%}, coverage in {10x, 30x, 60x}, 5 seeds each, "
          "2 kb repeat-free reference, 100 bp reads). Variant study: "
          f"{len({(r['variant_fraction'], r['coverage'], r['seed']) for r in var})} datasets x {len(PIPES)} pipelines. "
          "All numbers are means over replicates; raw rows are in the CSV files.", ""]

    # T1 overall
    body = []
    for p in PIPES:
        s = sel(grid, pipeline=p)
        body.append([LABEL[p], f(mean(s, "error_kmers_after"), 0), f(mean(s, "kmer_precision")),
                     f(mean(s, "ref_recall")), f(mean(s, "n_contigs"), 1), f(mean(s, "n50_frac")),
                     f(mean(s, "exact"), 2)])
    md += ["## 1. Overall comparison of pipelines (all conditions pooled)", "",
           md_table(["Pipeline", "Error k-mers left", "k-mer precision", "True k-mers kept (recall)",
                     "Contigs", "N50 / ref length", "Exact reconstruction rate"], body), ""]

    # T1b exact rate by error rate
    body = []
    for e in ["0.0", "0.005", "0.01", "0.02"]:
        s_ = sel(grid, error_rate=e)
        body.append([f"{float(e) * 100:g}%"] + [f(mean(sel(s_, pipeline=p), "exact"), 2) for p in PIPES])
    md += ["## Exact reconstruction rate by error rate (k and coverage pooled)", "",
           "Exact = the graph spells one contig identical to the reference. Thresholding alone never reaches it, because "
           "k-mers at the two ends of the reference are covered by few reads and get deleted; `extend` repairs that.", "",
           md_table(["Error rate"] + [LABEL[p] for p in PIPES], body), ""]

    # T2 error k-mers left, k=21
    cols = ["thr2", "auto", "tb", "auto_tb", "full"]
    for metric, title, d in [("error_kmers_after", "Error k-mers remaining after cleaning (k=21)", 0),
                             ("ref_recall", "Fraction of true reference k-mers kept (k=21)", 3),
                             ("n50_frac", "N50 as a fraction of reference length (k=21; 1.0 = one full-length contig)", 2)]:
        body = []
        for e in ["0.005", "0.01", "0.02"]:
            for c in ["10", "30", "60"]:
                s = sel(grid, k=21, error_rate=e, coverage=c)
                body.append([f"{float(e) * 100:g}%", f"{c}x"] + [f(mean(sel(s, pipeline=p), metric), d) for p in ["none"] + cols])
        md += [f"## {title}", "",
               md_table(["Error rate", "Coverage"] + [LABEL[p] for p in ["none"] + cols], body), ""]

    # T3 effect of k
    body = []
    for kk in ["15", "21", "31"]:
        for e in ["0.0", "0.005", "0.01", "0.02"]:
            s = sel(grid, k=kk, error_rate=e)
            body.append([kk, f"{float(e) * 100:g}%"] +
                        [f(mean(sel(s, pipeline=p), "exact"), 2) for p in ["auto_tb", "full"]] +
                        [f(mean(sel(s, pipeline=p), "n50_frac"), 2) for p in ["auto_tb", "full"]])
    md += ["## Effect of k (coverage pooled)", "",
           md_table(["k", "Error rate", "Exact rate: auto+tb", "Exact rate: full", "N50 frac: auto+tb", "N50 frac: full"], body), ""]

    # T4 graph structures
    body = []
    for e in ["0.0", "0.005", "0.01", "0.02"]:
        s = sel(grid, k=21, coverage=30, error_rate=e, pipeline="none")
        body.append([f"{float(e) * 100:g}%"] + [f(mean(s, "g_" + m), 0) for m in
                     ["edges", "branching_nodes", "sources", "sinks", "tips", "bubble_branches", "unitigs"]])
    md += ["## What errors do to the De Bruijn graph (k=21, 30x, before cleaning)", "",
           md_table(["Error rate", "Edges (distinct k-mers)", "Branching nodes", "Sources (dead starts)",
                     "Sinks (dead ends)", "Tips", "Bubble branches", "Unitigs"], body), ""]

    # T5 auto threshold
    body = []
    for e in ["0.0", "0.005", "0.01", "0.02"]:
        row = [f"{float(e) * 100:g}%"]
        for c in ["10", "30", "60"]:
            s = [r for r in sel(grid, error_rate=e, coverage=c, pipeline="auto")]
            row.append(f(mean(s, "threshold_used"), 1))
        body.append(row)
    md += ["## Threshold chosen automatically from the histogram (mean, all k)", "",
           md_table(["Error rate", "10x", "30x", "60x"], body), ""]

    # T6 over-cleaning of true k-mers
    body = []
    for p in PIPES:
        s = sel(grid, pipeline=p)
        tr = [val(r, "true_removed") for r in s]
        body.append([LABEL[p], f(st.mean(tr), 1), f(max(tr), 0), f(sum(1 for x in tr if x > 0) / len(tr), 2)])
    md += ["## Over-cleaning: genuine k-mers removed (all grid runs)", "",
           md_table(["Pipeline", "Mean true k-mers removed", "Worst run", "Fraction of runs losing >=1 true k-mer"], body),
           "", "(`true_removed` counts k-mers present in the reference or alt allele that were observed in reads and then deleted.)", ""]

    # T7 variant
    for cov in ["20", "40"]:
        body = []
        for fr in ["0.02", "0.05", "0.1", "0.2", "0.3", "0.5"]:
            s = sel(var, coverage=cov, variant_fraction=fr)
            body.append([f"{float(fr) * 100:g}%"] + [f(mean(sel(s, pipeline=p), "variant_retained_frac"), 2) for p in PIPES[1:]])
        md += [f"## Genuine minor variant retained (SNP at allele fraction f; k=21, 1% errors, {cov}x)", "",
               md_table(["Allele fraction"] + [LABEL[p] for p in PIPES[1:]], body), ""]
    open(os.path.join(RES, "summary.md"), "w").write("\n".join(md))
    print("wrote results/summary.md")
    figures(grid, var)


def figures(grid, var):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed: skipping figures (tables are complete without them)")
        return
    # fig1 histogram
    hist = list(csv.DictReader(open(os.path.join(RES, "kmer_histogram.csv"))))
    m = [int(r["multiplicity"]) for r in hist]
    fig, ax = plt.subplots(figsize=(7, 3.8))
    ax.plot(m, [max(int(r["clean_kmers"]), 0.8) for r in hist], "o-", ms=3, label="error-free reads")
    ax.plot(m, [max(int(r["noisy_kmers"]), 0.8) for r in hist], "s-", ms=3, label="1% substitution errors")
    ax.set_yscale("log")
    ax.set_xlabel("k-mer multiplicity")
    ax.set_ylabel("distinct k-mers (log)")
    ax.set_title("k-mer spectrum, k=21, 30x coverage: errors create a spike at multiplicity 1")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "fig1_kmer_spectrum.png"), dpi=150)
    plt.close(fig)
    # fig2 tradeoff
    fig, ax = plt.subplots(figsize=(7, 4.2))
    for p in PIPES:
        s = sel(grid, k=21, pipeline=p)
        s = [r for r in s if r["error_rate"] != "0.0"]
        x = mean(s, "error_kmers_after") + 1
        y = 1 - mean(s, "ref_recall")
        ax.scatter(x, y * 100, s=60)
        ax.annotate(p, (x, y * 100), textcoords="offset points", xytext=(5, 4), fontsize=8)
    ax.set_xscale("log")
    ax.set_xlabel("error k-mers remaining (+1, log)  -> worse")
    ax.set_ylabel("true k-mers lost (%)  -> worse")
    ax.set_title("Cleaning trade-off (k=21, error rates 0.5-2%, all coverages)")
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "fig2_tradeoff.png"), dpi=150)
    plt.close(fig)
    # fig3 variant
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    fr = ["0.02", "0.05", "0.1", "0.2", "0.3", "0.5"]
    for ax, cov in zip(axes, ["20", "40"]):
        for p in ["thr2", "thr5", "auto", "tb", "auto_tb"]:
            ax.plot([float(x) * 100 for x in fr],
                    [mean(sel(var, coverage=cov, variant_fraction=x, pipeline=p), "variant_retained_frac") for x in fr],
                    "o-", ms=4, label=p)
        ax.set_title(f"{cov}x coverage")
        ax.set_xlabel("minor allele fraction (%)")
    axes[0].set_ylabel("fraction of variant k-mers kept")
    axes[0].legend(fontsize=8)
    fig.suptitle("Over-cleaning: genuine low-frequency SNP vs cleaning rule")
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "fig3_variant_retention.png"), dpi=150)
    plt.close(fig)
    # fig4 graph structures
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    es = ["0.0", "0.005", "0.01", "0.02"]
    for m_, lab in [("g_tips", "tips"), ("g_bubble_branches", "bubble branches"), ("g_branching_nodes", "branching nodes")]:
        ax.plot([float(e) * 100 for e in es],
                [mean(sel(grid, k=21, coverage=30, error_rate=e, pipeline="none"), m_) for e in es], "o-", label=lab)
    ax.set_xlabel("substitution error rate (%)")
    ax.set_ylabel("count in graph (k=21, 30x, 2 kb genome)")
    ax.set_title("Errors create tips, bubbles and branches")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "fig4_graph_structures.png"), dpi=150)
    plt.close(fig)
    print("wrote 4 figures")


if __name__ == "__main__":
    main()
