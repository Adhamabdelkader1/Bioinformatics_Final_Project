"""K-mer counting, multiplicity histogram and automatic threshold selection."""
from collections import Counter

_VALID = set("ACGT")


def iter_kmers(seq, k):
    for i in range(len(seq) - k + 1):
        yield seq[i:i + k]


def count_kmers(reads, k):
    """Multiplicity of every k-mer over all reads (k-mers containing non-ACGT are skipped)."""
    if k < 2:
        raise ValueError("k must be at least 2")
    counts = Counter()
    for read in reads:
        read = read.upper()
        for km in iter_kmers(read, k):
            if _VALID.issuperset(km):
                counts[km] += 1
    return dict(counts)


def count_histogram(counts):
    """{multiplicity: number of distinct k-mers with that multiplicity}."""
    return dict(Counter(counts.values()))


def auto_threshold(hist):
    """Pick a multiplicity cut-off from the k-mer histogram.

    Returns t such that k-mers with multiplicity < t are treated as errors.
    Method: walk up from multiplicity 1 and stop at the first bin c that is not
    larger than bin c+1 (the first local minimum, i.e. the floor of the valley
    after the error spike), provided the histogram rises higher again further
    right (the true-coverage peak). The first local minimum is used rather than
    the global minimum because empty bins inside a sparse coverage peak would
    otherwise win, and no "main peak" is searched for because repeated errors
    (multiplicity 2-3) can be taller than any single bin of the true peak.
    A result of 1 means "remove nothing": there is no valley to cut at (error-free
    data, or coverage so low that errors and true k-mers overlap completely).
    """
    if not hist:
        return 1
    maxc = max(hist)
    if maxc < 3:
        return 1
    h = [hist.get(c, 0) for c in range(maxc + 2)]
    for c in range(1, maxc):
        if h[c] <= h[c + 1]:
            return c if max(h[c + 1:]) > h[c] else 1
    return 1


def text_histogram(hist, max_rows=40, width=50, label="multiplicity"):
    """Plain-text bar chart of a multiplicity histogram (no plotting package needed)."""
    if not hist:
        return "(empty histogram)"
    top = max(hist.values())
    lines = [f"{label:>12} | distinct k-mers"]
    for c in sorted(hist)[:max_rows]:
        bar = "#" * max(1, round(width * hist[c] / top)) if hist[c] else ""
        lines.append(f"{c:>12} | {hist[c]:>7} {bar}")
    if len(hist) > max_rows:
        lines.append(f"{'...':>12} | ({len(hist) - max_rows} more bins)")
    return "\n".join(lines)
