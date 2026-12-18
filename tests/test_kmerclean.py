import os
import random
import tempfile
import unittest

from kmerclean.clean import (PIPELINES, bubble_removals, extension_additions, run_pipeline,
                             threshold_removals, tip_removals)
from kmerclean.evaluate import (Truth, assemble_contigs, banded_edit_distance,
                                edit_distance, evaluate_cleaning, n50)
from kmerclean.graph import DeBruijnGraph
from kmerclean.kmers import (auto_threshold, count_histogram, count_kmers,
                             iter_kmers)
from kmerclean.simulate import (has_repeated_kmer, random_reference, read_fasta,
                                simulate_reads, write_error_log, write_fasta)


def spell(contigs):
    return sorted(contigs)


class TestKmers(unittest.TestCase):
    def test_count_known_answer(self):
        # ATATA with k=3 -> ATA x2, TAT x1
        self.assertEqual(count_kmers(["ATATA"], 3), {"ATA": 2, "TAT": 1})

    def test_counts_across_reads_and_skips_n(self):
        c = count_kmers(["ACGN", "ACGT"], 3)
        self.assertEqual(c, {"ACG": 2, "CGT": 1})

    def test_short_read_gives_no_kmers(self):
        self.assertEqual(count_kmers(["AC"], 3), {})

    def test_histogram(self):
        self.assertEqual(count_histogram({"AAA": 1, "AAC": 1, "ACG": 3}), {1: 2, 3: 1})

    def test_invalid_k(self):
        with self.assertRaises(ValueError):
            count_kmers(["ACGT"], 1)

    def test_auto_threshold_finds_valley(self):
        # error spike at 1, valley at 3, true peak at 10
        hist = {1: 900, 2: 80, 3: 5, 4: 9, 5: 40, 6: 90, 8: 200, 10: 300, 12: 180, 15: 40}
        self.assertEqual(auto_threshold(hist), 3)

    def test_auto_threshold_no_error_peak(self):
        # error-free, monotone-increasing low tail: nothing to remove
        self.assertEqual(auto_threshold({1: 2, 2: 10, 3: 30, 4: 50, 5: 20}), 1)
        self.assertEqual(auto_threshold({}), 1)
        self.assertEqual(auto_threshold({1: 5, 2: 3}), 1)


class TestSimulator(unittest.TestCase):
    def test_reference_has_no_repeated_15mer_and_is_reproducible(self):
        r1 = random_reference(1500, 7)
        r2 = random_reference(1500, 7)
        self.assertEqual(r1, r2)
        self.assertFalse(has_repeated_kmer(r1, 15))
        self.assertNotEqual(r1, random_reference(1500, 8))

    def test_same_seed_identical_reads_and_events(self):
        ref = random_reference(1000, 1)
        a = simulate_reads(ref, 100, 20, 0.01, seed=5)
        b = simulate_reads(ref, 100, 20, 0.01, seed=5)
        self.assertEqual(a.reads, b.reads)
        self.assertEqual(a.errors, b.errors)

    def test_zero_error_rate_reads_are_exact_substrings(self):
        ref = random_reference(1000, 1)
        d = simulate_reads(ref, 100, 10, 0.0, seed=1)
        self.assertEqual(d.errors, [])
        for read, s in zip(d.reads, d.starts):
            self.assertEqual(read, ref[s:s + 100])

    def test_error_log_matches_reads_and_reference_unchanged(self):
        ref = random_reference(1000, 2)
        copy = str(ref)
        d = simulate_reads(ref, 100, 20, 0.02, seed=3)
        self.assertEqual(ref, copy)
        self.assertGreater(len(d.errors), 0)
        for e in d.errors:
            self.assertNotEqual(e.original, e.observed)
            self.assertEqual(d.reads[e.read_id][e.read_pos], e.observed)
            self.assertEqual(ref[e.ref_pos], e.original)
        # number of differing bases equals number of logged events
        diffs = sum(a != b for r, s in zip(d.reads, d.starts)
                    for a, b in zip(r, ref[s:s + 100]))
        self.assertEqual(diffs, len(d.errors))

    def test_end_reads_forced(self):
        ref = random_reference(1000, 2)
        d = simulate_reads(ref, 100, 5, 0.0, seed=3)
        self.assertEqual(d.starts[0], 0)
        self.assertEqual(d.starts[1], 900)

    def test_variant_reads(self):
        ref = random_reference(1000, 2)
        d = simulate_reads(ref, 100, 30, 0.0, seed=3, variant_pos=500, variant_fraction=0.5)
        self.assertNotEqual(d.alt_reference[500], ref[500])
        self.assertEqual(d.alt_reference[:500] + ref[500] + d.alt_reference[501:], ref)
        n_alt = d.haplotypes.count("alt")
        self.assertTrue(0.3 < n_alt / len(d.reads) < 0.7)

    def test_input_validation(self):
        ref = random_reference(200, 1)
        with self.assertRaises(ValueError):
            simulate_reads(ref, 300, 10, 0.0, 1)
        with self.assertRaises(ValueError):
            simulate_reads(ref, 100, 10, 1.5, 1)
        with self.assertRaises(ValueError):
            simulate_reads(ref, 100, 0, 0.0, 1)
        with self.assertRaises(ValueError):
            simulate_reads("ACGX" * 50, 100, 10, 0.0, 1)

    def test_fasta_roundtrip_and_error_log(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = os.path.join(tmp, "x.fasta")
            write_fasta(p, [("r1", "ACGT" * 30), ("r2", "TTTT")])
            self.assertEqual(read_fasta(p), [("r1", "ACGT" * 30), ("r2", "TTTT")])
            ref = random_reference(500, 1)
            d = simulate_reads(ref, 100, 10, 0.02, 1)
            lp = os.path.join(tmp, "e.tsv")
            write_error_log(lp, d.errors)
            with open(lp) as fh:
                self.assertEqual(len(fh.readlines()), len(d.errors) + 1)


class TestGraph(unittest.TestCase):
    def test_degrees_known_example(self):
        # sequence ATGGCGTGCA, k=3 -> 8 edges
        counts = count_kmers(["ATGGCGTGCA"], 3)
        g = DeBruijnGraph(counts, 3)
        self.assertEqual(g.n_edges(), 8)
        self.assertEqual(g.outdeg("TG"), 2)   # TGG, TGC
        self.assertEqual(g.indeg("GC"), 2)    # GGC, TGC
        self.assertEqual(g.indeg("AT"), 0)
        self.assertEqual(g.outdeg("CA"), 0)

    def test_unitig_of_unique_sequence_spells_it(self):
        seq = random_reference(300, 4)
        counts = count_kmers([seq], 21)
        g = DeBruijnGraph(counts, 21)
        ut = g.unitigs()
        self.assertEqual(len(ut), 1)
        self.assertEqual(ut[0].sequence(), seq)

    def test_every_edge_in_exactly_one_unitig(self):
        ref = random_reference(1000, 1)
        d = simulate_reads(ref, 100, 20, 0.01, 1)
        g = DeBruijnGraph(count_kmers(d.reads, 15), 15)
        seen = []
        for u in g.unitigs():
            seen += u.kmers
        self.assertEqual(len(seen), len(set(seen)))
        self.assertEqual(set(seen), set(g.counts))

    def test_isolated_cycle_is_handled(self):
        counts = count_kmers(["ACGACGACGACG"], 3)   # ACG->CGA->GAC->ACG cycle
        g = DeBruijnGraph(counts, 3)
        ut = g.unitigs()
        self.assertEqual(sum(len(u) for u in ut), g.n_edges())

    def test_components(self):
        a, b = random_reference(100, 1), random_reference(100, 2)
        g = DeBruijnGraph(count_kmers([a, b], 21), 21)
        self.assertEqual(g.n_components(), 2)

    def test_wrong_kmer_length_rejected(self):
        with self.assertRaises(ValueError):
            DeBruijnGraph({"ACG": 1, "ACGT": 1}, 3)


def planted_graph(k=15, coverage=20):
    """True sequence with high-count k-mers, plus a planted tip and a planted bubble."""
    ref = random_reference(300, 11, unique_k=k)
    counts = {km: coverage for km in iter_kmers(ref, k)}
    return ref, counts


class TestCleaning(unittest.TestCase):
    k = 15

    def test_threshold_removes_exactly_low_counts(self):
        counts = {"AAA": 1, "AAC": 2, "ACG": 3}
        self.assertEqual(threshold_removals(counts, 2), {"AAA"})
        self.assertEqual(threshold_removals(counts, 1), set())
        self.assertEqual(threshold_removals(counts, 4), {"AAA", "AAC", "ACG"})

    def test_planted_forward_tip_is_clipped(self):
        k = self.k
        ref, counts = planted_graph(k)
        branch = ref[100:100 + k - 1]               # node in the middle of the true path
        tip_seq = branch + "A" if ref[100 + k - 1] != "A" else branch + "C"
        tip_kmers = list(iter_kmers(tip_seq + "ACGTACG", k))
        for km in tip_kmers:
            counts[km] = 1
        g = DeBruijnGraph(counts, k)
        tips = g.find_tips(2 * k)
        self.assertEqual(len(tips), 1)
        removed = tip_removals(g, 2 * k, 0.5)
        self.assertEqual(removed, set(tip_kmers))
        # the true path is untouched and still assembles to the reference
        cleaned, _ = run_pipeline(counts, k, [("tips", {})])
        self.assertEqual(assemble_contigs(cleaned, k), [ref])

    def test_planted_backward_tip_is_clipped(self):
        k = self.k
        ref, counts = planted_graph(k)
        join = ref[150:150 + k - 1]
        tip_seq = "TTGACCA" + join + ref[150 + k - 1]
        tip_kmers = [km for km in iter_kmers(tip_seq, k) if km not in counts]
        for km in tip_kmers:
            counts[km] = 1
        cleaned, log = run_pipeline(counts, k, [("tips", {})])
        self.assertEqual(assemble_contigs(cleaned, k), [ref])

    def test_planted_bubble_is_popped(self):
        k = self.k
        ref, counts = planted_graph(k)
        pos = 120
        mutated = ref[:pos] + ("A" if ref[pos] != "A" else "C") + ref[pos + 1:]
        bubble = [km for km in iter_kmers(mutated[pos - k + 1:pos + k], k) if km not in counts]
        self.assertEqual(len(bubble), k)
        for km in bubble:
            counts[km] = 2
        g = DeBruijnGraph(counts, k)
        self.assertGreaterEqual(len(g.find_bubbles(2 * k)), 1)
        self.assertEqual(bubble_removals(g, 2 * k, 0.5), set(bubble))
        cleaned, _ = run_pipeline(counts, k, [("bubbles", {})])
        self.assertEqual(assemble_contigs(cleaned, k), [ref])

    def test_equal_coverage_alleles_are_both_kept(self):
        """Heterozygous-like bubble (50/50) must not be popped with a ratio rule."""
        k = self.k
        ref, counts = planted_graph(k, coverage=20)
        pos = 120
        mutated = ref[:pos] + ("A" if ref[pos] != "A" else "C") + ref[pos + 1:]
        for km in iter_kmers(mutated[pos - k + 1:pos + k], k):
            counts.setdefault(km, 20)
        g = DeBruijnGraph(counts, k)
        self.assertEqual(bubble_removals(g, 2 * k, 0.5), set())
        # with ratio=None exactly one branch is removed, never both
        removed = bubble_removals(g, 2 * k, None)
        self.assertGreater(len(removed), 0)
        cleaned, _ = run_pipeline(counts, k, [("bubbles", {"bubble_ratio": None})])
        self.assertEqual(len(assemble_contigs(cleaned, k)), 1)

    def test_pipeline_does_not_modify_input_and_logs_removals(self):
        k = self.k
        ref, counts = planted_graph(k)
        counts["A" * k] = 1
        snapshot = dict(counts)
        cleaned, log = run_pipeline(counts, k, PIPELINES["thr2"])
        self.assertEqual(counts, snapshot)
        self.assertNotIn("A" * k, cleaned)
        self.assertEqual(log[0]["removed"], {"A" * k})

    def test_unknown_step_rejected(self):
        with self.assertRaises(ValueError):
            run_pipeline({"ACG": 1}, 3, [("magic", {})])

    def test_auto_pipeline_on_simulated_data_removes_all_errors(self):
        k = 21
        ref = random_reference(1500, 3)
        d = simulate_reads(ref, 100, 40, 0.01, 3)
        counts = count_kmers(d.reads, k)
        cleaned, log = run_pipeline(counts, k, PIPELINES["auto_tb"])
        ev = evaluate_cleaning(counts, cleaned, Truth(ref, k), k)
        self.assertEqual(ev["error_kmers_after"], 0)
        self.assertGreater(ev["ref_recall"], 0.97)
        self.assertEqual(ev["n_contigs"], 1)

    def test_error_free_data_assembles_exactly_without_cleaning(self):
        """Known-answer: error-free reads from a repeat-free reference -> exact reconstruction."""
        k = 21
        ref = random_reference(1500, 9)
        d = simulate_reads(ref, 100, 20, 0.0, 9)
        counts = count_kmers(d.reads, k)
        self.assertEqual(assemble_contigs(counts, k), [ref])
        cleaned, _ = run_pipeline(counts, k, PIPELINES["auto_tb"])
        ev = evaluate_cleaning(counts, cleaned, Truth(ref, k), k)
        self.assertEqual(ev["exact"], 1)
        self.assertEqual(ev["edit_dist_single"], 0)


class TestExtension(unittest.TestCase):
    k = 15

    def test_gap_filled_by_unambiguous_low_count_kmers(self):
        k = self.k
        ref, counts = planted_graph(k, coverage=20)
        gap = list(iter_kmers(ref, k))[100:104]
        pool = dict(counts)
        for km in gap:
            pool[km] = 1                      # true k-mers with low (but unique) support
        cur = {km: c for km, c in pool.items() if c >= 2}
        self.assertEqual(len(assemble_contigs(cur, k)), 2)       # broken by the gap
        added = extension_additions(pool, cur, k, max_ext=60, ratio=2.0)
        self.assertEqual(set(added), set(gap))
        cur.update(added)
        self.assertEqual(assemble_contigs(cur, k), [ref])

    def test_sequence_end_is_recovered(self):
        k = self.k
        ref, counts = planted_graph(k, coverage=20)
        kms = list(iter_kmers(ref, k))
        pool = dict(counts)
        for km in kms[:5] + kms[-5:]:
            pool[km] = 1
        cur = {km: c for km, c in pool.items() if c >= 2}
        cleaned, log = run_pipeline(pool, k, [("threshold", {"t": 2}), ("extend", {})])
        self.assertEqual(assemble_contigs(cleaned, k), [ref])
        self.assertEqual(log[1]["added"], set(kms[:5] + kms[-5:]))

    def test_ambiguous_continuation_is_not_extended(self):
        k = self.k
        ref, counts = planted_graph(k, coverage=20)
        kms = list(iter_kmers(ref, k))
        pool = dict(counts)
        gap_kmer = kms[100]
        pool[gap_kmer] = 1
        rival_fwd = gap_kmer[:-1] + ("A" if gap_kmer[-1] != "A" else "C")   # same prefix, other last base
        rival_bwd = ("A" if gap_kmer[0] != "A" else "C") + gap_kmer[1:]    # same suffix, other first base
        pool[rival_fwd] = 1                                                # ties on both sides -> ambiguous
        pool[rival_bwd] = 1
        cur = {km: c for km, c in pool.items() if c >= 2}
        added = extension_additions(pool, cur, k, max_ext=60, ratio=2.0)
        self.assertNotIn(gap_kmer, added)
        self.assertEqual(added, {})

    def test_full_pipeline_gives_exact_assembly_on_moderate_noise(self):
        k = 21
        ref = random_reference(2000, 7)
        d = simulate_reads(ref, 100, 30, 0.01, 7)
        counts = count_kmers(d.reads, k)
        cleaned, _ = run_pipeline(counts, k, PIPELINES["full"])
        ev = evaluate_cleaning(counts, cleaned, Truth(ref, k), k)
        self.assertEqual(ev["exact"], 1)
        self.assertEqual(ev["error_kmers_after"], 0)


class TestLimitations(unittest.TestCase):
    """Documented failure modes: the tool must fail visibly, not silently."""

    def test_repeat_breaks_assembly_even_with_perfect_reads(self):
        k = 15
        unit = random_reference(60, 21, unique_k=k)
        a = random_reference(150, 22, unique_k=k)
        b = random_reference(150, 23, unique_k=k)
        c = random_reference(150, 24, unique_k=k)
        ref = a + unit + b + unit + c                 # repeat longer than k
        d = simulate_reads(ref, 100, 30, 0.0, 5)
        counts = count_kmers(d.reads, k)
        contigs = assemble_contigs(counts, k)
        self.assertGreater(len(contigs), 1)           # fragmented at the repeat
        ev = evaluate_cleaning(counts, counts, Truth(ref, k), k)
        self.assertEqual(ev["exact"], 0)

    def test_aggressive_threshold_deletes_true_kmers_at_low_coverage(self):
        k = 21
        ref = random_reference(1500, 3)
        d = simulate_reads(ref, 100, 6, 0.0, 3)
        counts = count_kmers(d.reads, k)
        cleaned, log = run_pipeline(counts, k, [("threshold", {"t": 5})])
        ev = evaluate_cleaning(counts, cleaned, Truth(ref, k), k)
        self.assertGreater(ev["true_removed"], 0)     # over-cleaning is measured, not hidden
        self.assertLess(ev["ref_recall"], 1.0)

    def test_minor_variant_is_lost_by_high_threshold_but_kept_at_balance(self):
        k = 21
        ref = random_reference(1500, 3)
        low = simulate_reads(ref, 100, 40, 0.0, 3, variant_pos=750, variant_fraction=0.05)
        c = count_kmers(low.reads, k)
        tr = Truth(ref, k, low.alt_reference)
        cleaned, _ = run_pipeline(c, k, [("threshold", {"t": 5})])
        self.assertLess(evaluate_cleaning(c, cleaned, tr, k)["variant_retained_frac"], 1.0)
        cleaned, _ = run_pipeline(c, k, [("structure", {})])   # bubble rule also pops 5% allele
        self.assertLess(evaluate_cleaning(c, cleaned, tr, k)["variant_retained_frac"], 1.0)
        half = simulate_reads(ref, 100, 40, 0.0, 3, variant_pos=750, variant_fraction=0.5)
        c = count_kmers(half.reads, k)
        tr = Truth(ref, k, half.alt_reference)
        cleaned, _ = run_pipeline(c, k, PIPELINES["auto_tb"])
        self.assertEqual(evaluate_cleaning(c, cleaned, tr, k)["variant_retained_frac"], 1.0)


class TestEvaluation(unittest.TestCase):
    def test_edit_distance_known_answers(self):
        self.assertEqual(edit_distance("kitten", "sitting"), 3)
        self.assertEqual(edit_distance("", "abc"), 3)
        self.assertEqual(edit_distance("ACGT", "ACGT"), 0)
        self.assertEqual(banded_edit_distance("kitten", "sitting", 5), 3)
        self.assertIsNone(banded_edit_distance("A" * 10, "T" * 10, 3))

    def test_banded_matches_full_on_random_pairs(self):
        rng = random.Random(1)
        for _ in range(200):
            a = "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 20)))
            b = "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 20)))
            self.assertEqual(banded_edit_distance(a, b, 40), edit_distance(a, b))

    def test_n50(self):
        self.assertEqual(n50([]), 0)
        self.assertEqual(n50([10]), 10)
        self.assertEqual(n50([2, 2, 2, 3, 3, 4, 8, 8]), 8)   # total 32, 8+8=16 >= 16

    def test_truth_sets(self):
        tr = Truth("ACGTACGTTT", 4, alt_reference="ACGAACGTTT")
        self.assertIn("ACGT", tr.ref_kmers)
        self.assertTrue(tr.variant_only)
        self.assertTrue(tr.variant_only.isdisjoint(tr.ref_kmers))


if __name__ == "__main__":
    unittest.main()
