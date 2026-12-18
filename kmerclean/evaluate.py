"""Edit distance, assembly statistics and ground-truth evaluation of cleaning."""
from .graph import DeBruijnGraph
from .kmers import iter_kmers


def edit_distance(a, b):
    """Levenshtein distance (unit costs), two-row dynamic programming."""
    if len(a) < len(b):
        a, b = b, a
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def banded_edit_distance(a, b, band=60):
    """Edit distance restricted to |i-j| <= band; None if it exceeds the band."""
    n, m = len(a), len(b)
    if abs(n - m) > band:
        return None
    INF = band + n + m + 1
    prev = {j: j for j in range(0, min(m, band) + 1)}
    for i in range(1, n + 1):
        cur = {}
        lo, hi = max(0, i - band), min(m, i + band)
        for j in range(lo, hi + 1):
            if j == 0:
                cur[j] = i
                continue
            best = INF
            if j in prev:
                best = min(best, prev[j] + 1, prev.get(j - 1, INF) + (a[i - 1] != b[j - 1]))
            elif (j - 1) in prev:
                best = min(best, prev[j - 1] + (a[i - 1] != b[j - 1]))
            if (j - 1) in cur:
                best = min(best, cur[j - 1] + 1)
            cur[j] = best
        prev = cur
    d = prev.get(m)
    return d if d is not None and d <= band else None


def n50(lengths):
    if not lengths:
        return 0
    total, run = sum(lengths), 0
    for x in sorted(lengths, reverse=True):
        run += x
        if run * 2 >= total:
            return x
    return 0


class Truth:
    """Ground-truth k-mer sets for one simulated dataset."""

    def __init__(self, reference, k, alt_reference=None):
        self.reference = reference
        self.alt_reference = alt_reference
        self.k = k
        self.ref_kmers = set(iter_kmers(reference, k))
        self.alt_kmers = set(iter_kmers(alt_reference, k)) if alt_reference else set()
        self.true_kmers = self.ref_kmers | self.alt_kmers
        self.variant_only = self.alt_kmers - self.ref_kmers


def assemble_contigs(counts, k):
    """Contigs = unitigs of the (cleaned) graph, sorted by length."""
    g = DeBruijnGraph(counts, k) if counts else None
    if g is None:
        return []
    return sorted((u.sequence() for u in g.unitigs()), key=lambda s: (-len(s), s))


def contig_stats(contigs, truth):
    lens = [len(c) for c in contigs]
    refs = [truth.reference] + ([truth.alt_reference] if truth.alt_reference else [])
    correct_len, covered = 0, [False] * len(truth.reference)
    for c in contigs:
        if any(c in r for r in refs):
            correct_len += len(c)
            pos = truth.reference.find(c)
            if pos >= 0:
                for i in range(pos, pos + len(c)):
                    covered[i] = True
    total = sum(lens)
    exact = len(contigs) == 1 and (contigs[0] == truth.reference)
    ed = None
    if len(contigs) == 1 and not exact:
        ed = banded_edit_distance(contigs[0], truth.reference, band=60)
    elif exact:
        ed = 0
    return {
        "n_contigs": len(contigs),
        "longest": max(lens) if lens else 0,
        "n50": n50(lens),
        "n50_frac": n50(lens) / len(truth.reference),
        "total_len": total,
        "correct_frac": (correct_len / total) if total else 0.0,
        "ref_covered_frac": sum(covered) / len(covered),
        "exact": int(exact),
        "edit_dist_single": ed,
    }


def evaluate_cleaning(before, after, truth, k):
    """Compare multiplicity tables before/after cleaning against ground truth."""
    kb, ka = set(before), set(after)
    err_before = kb - truth.true_kmers
    err_after = ka - truth.true_kmers
    ref_obs = truth.ref_kmers & kb
    true_removed = (truth.true_kmers & kb) - ka
    ref_removed = ref_obs - ka
    var_obs = truth.variant_only & kb
    row = {
        "kmers_before": len(kb),
        "kmers_after": len(ka),
        "error_kmers_before": len(err_before),
        "error_kmers_after": len(err_after),
        "error_removed_frac": (1 - len(err_after) / len(err_before)) if err_before else 1.0,
        "true_removed": len(true_removed),
        "ref_removed": len(ref_removed),
        "ref_recall": len(truth.ref_kmers & ka) / len(truth.ref_kmers),
        "kmer_precision": ((len(ka) - len(err_after)) / len(ka)) if ka else 1.0,
        "variant_observed": len(var_obs),
        "variant_retained_frac": (len(var_obs & ka) / len(var_obs)) if var_obs else None,
    }
    row.update(contig_stats(assemble_contigs(after, k), truth))
    return row
