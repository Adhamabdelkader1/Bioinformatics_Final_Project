"""Reproducible synthetic reference and read simulator with a full error log.

Model (deliberately simple, see README "Limitations"):
  * Reads are single-stranded, fixed length, sampled uniformly from the reference.
  * Only substitution errors are simulated, each base independently with
    probability `error_rate`.
  * Optionally one true SNP (a "minor variant") is carried by a fraction of the
    reads, to study over-cleaning of genuine low-frequency variation.
Every random decision comes from a `random.Random(seed)` instance, so the same
seed always gives identical reads and an identical event log.
"""
import math
import random
from dataclasses import dataclass, field

BASES = "ACGT"
_SUBSTITUTES = {b: [x for x in BASES if x != b] for b in BASES}


@dataclass(frozen=True)
class ErrorEvent:
    read_id: int
    read_pos: int      # 0-based position inside the read
    ref_pos: int       # 0-based position in the reference
    original: str
    observed: str
    haplotype: str     # "ref" or "alt"


@dataclass
class SimulatedData:
    reference: str
    reads: list
    starts: list
    haplotypes: list
    errors: list
    alt_reference: str = None
    variant_pos: int = None
    params: dict = field(default_factory=dict)


def has_repeated_kmer(seq, k):
    """True if some k-mer occurs more than once in seq."""
    seen = set()
    for i in range(len(seq) - k + 1):
        km = seq[i:i + k]
        if km in seen:
            return True
        seen.add(km)
    return False


def random_reference(length, seed, unique_k=15, max_tries=1000):
    """Random DNA of the given length with no repeated `unique_k`-mer.

    Guaranteeing uniqueness makes the correct assembly unambiguous, so any
    assembly failure is caused by errors/cleaning rather than by repeats.
    """
    if length < unique_k:
        raise ValueError("length must be at least unique_k")
    rng = random.Random(seed)
    for _ in range(max_tries):
        seq = "".join(rng.choice(BASES) for _ in range(length))
        if not has_repeated_kmer(seq, unique_k):
            return seq
    raise RuntimeError("could not generate a repeat-free reference")


def simulate_reads(reference, read_len, coverage, error_rate, seed,
                   variant_pos=None, variant_fraction=0.0):
    """Simulate reads from `reference`; return a SimulatedData (reference untouched)."""
    L = len(reference)
    if not (0 < read_len <= L):
        raise ValueError("read_len must be in 1..len(reference)")
    if coverage <= 0:
        raise ValueError("coverage must be positive")
    if not (0.0 <= error_rate < 1.0):
        raise ValueError("error_rate must be in [0, 1)")
    if any(c not in BASES for c in reference):
        raise ValueError("reference must contain only A, C, G, T")
    if variant_pos is not None and not (0 <= variant_pos < L):
        raise ValueError("variant_pos outside the reference")
    if not (0.0 <= variant_fraction <= 1.0):
        raise ValueError("variant_fraction must be in [0, 1]")

    rng = random.Random(seed)
    alt = None
    if variant_pos is not None:
        alt_base = rng.choice(_SUBSTITUTES[reference[variant_pos]])
        alt = reference[:variant_pos] + alt_base + reference[variant_pos + 1:]

    n_reads = max(2, math.ceil(coverage * L / read_len))
    max_start = L - read_len
    # Force the two end reads so the reference ends are always represented.
    starts = [0, max_start] + [rng.randint(0, max_start) for _ in range(n_reads - 2)]

    reads, haplos, errors = [], [], []
    for rid, s in enumerate(starts):
        hap = "alt" if (alt is not None and rng.random() < variant_fraction) else "ref"
        template = alt if hap == "alt" else reference
        read = list(template[s:s + read_len])
        for j in range(read_len):
            if rng.random() < error_rate:
                orig = read[j]
                new = rng.choice(_SUBSTITUTES[orig])
                read[j] = new
                errors.append(ErrorEvent(rid, j, s + j, orig, new, hap))
        reads.append("".join(read))
        haplos.append(hap)

    params = dict(length=L, read_len=read_len, coverage=coverage,
                  error_rate=error_rate, seed=seed, n_reads=n_reads,
                  variant_pos=variant_pos, variant_fraction=variant_fraction)
    return SimulatedData(reference, reads, starts, haplos, errors, alt, variant_pos, params)


# ---------- FASTA / log I/O ----------

def write_fasta(path, records):
    """records: iterable of (identifier, sequence)."""
    with open(path, "w") as fh:
        for ident, seq in records:
            fh.write(f">{ident}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i + 80] + "\n")


def read_fasta(path):
    """Return list of (identifier, sequence); sequences upper-cased, whitespace removed."""
    records, ident, chunks = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if ident is not None:
                    records.append((ident, "".join(chunks).upper()))
                parts = line[1:].split()
                ident, chunks = (parts[0] if parts else ""), []
            else:
                if ident is None:
                    raise ValueError("FASTA data before first header line")
                chunks.append(line)
    if ident is not None:
        records.append((ident, "".join(chunks).upper()))
    return records


def write_error_log(path, errors):
    with open(path, "w") as fh:
        fh.write("read_id\tread_pos\tref_pos\toriginal\tobserved\thaplotype\n")
        for e in errors:
            fh.write(f"{e.read_id}\t{e.read_pos}\t{e.ref_pos}\t{e.original}\t{e.observed}\t{e.haplotype}\n")
