#!/usr/bin/env python3
"""
Regression tests for spatial overlap detection, strict non-overlap selection and
transcript coordinate synchronisation after codon integration.

Coordinates are GFF-style: 1-based, inclusive. The brute-force references in this
file are written independently and do not call production overlap helpers.
"""

import contextlib
import os
import random
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../..')))

from gene_curation_pipeline.core import processors
from gene_curation_pipeline.core.data_structures import Gene, Transcript, Exon, CDS, Codon
from gene_curation_pipeline.core.generators import OutputGenerator
from gene_curation_pipeline.core.processors import AnnotationCurator, TranscriptSelector

RANDOM_SEED = 20261211
# Run every selector test with the fallback path, and with IntervalTree when installed.
TREE_MODES = [False] + ([True] if processors.INTERVALTREE_AVAILABLE else [])


def tx(tx_id, gene_id, start, end, aa_len=100, chrom="chr1", strand="+", aa=None):
    aa_seq = aa if aa is not None else "M" * aa_len + "*"
    return Transcript(id=tx_id, gene_id=gene_id, chrom=chrom, source="TEST", start=start, end=end,
                      strand=strand, aa_sequence=aa_seq, cds_sequence="ATG" * len(aa_seq))


def genes_from(*transcripts):
    genes = {}
    for t in transcripts:
        genes.setdefault(t.gene_id, Gene(id=t.gene_id)).add_transcript(t)
    return genes


def ref_overlap_bp(s1, e1, s2, e2):
    return max(0, min(e1, e2) - max(s1, s2) + 1)


def ref_significant(s1, e1, s2, e2, threshold):
    ov = ref_overlap_bp(s1, e1, s2, e2)
    return ov > 0 and ov / (e1 - s1 + 1) >= threshold and ov / (e2 - s2 + 1) >= threshold


def gene_rows(path):
    """Read gene rows (chrom, start, end, id) straight from an exported annotation."""
    rows = []
    with open(path) as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) == 9 and cols[2] == "gene":
                rows.append((cols[0], int(cols[3]), int(cols[4]), cols[8]))
    return rows


def overlapping_row_pairs(rows):
    return [(a[3], b[3]) for i, a in enumerate(rows) for b in rows[i + 1:]
            if a[0] == b[0] and ref_overlap_bp(a[1], a[2], b[1], b[2]) > 0]


class TreeModeTestCase(unittest.TestCase):
    @contextlib.contextmanager
    def tree_mode(self, mode):
        with self.subTest(intervaltree=mode), \
                mock.patch.object(processors, "INTERVALTREE_AVAILABLE", mode):
            yield


class TestReciprocalOverlapArithmetic(unittest.TestCase):
    """_is_significant_overlap must use inclusive lengths and overlap."""

    def sig(self, a, b, threshold):
        sel = TranscriptSelector(overlap_threshold=threshold)
        return sel._is_significant_overlap(tx("a", "ga", *a), tx("b", "gb", *b))

    def test_half_overlap_at_exact_threshold(self):
        # 100-199 and 150-249: overlap 50 bp, both 100 bp long -> ratio 0.5 exactly.
        self.assertTrue(self.sig((100, 199), (150, 249), 0.5))

    def test_just_below_threshold(self):
        self.assertFalse(self.sig((100, 199), (150, 249), 0.51))

    def test_shared_boundary_base_is_one_bp(self):
        self.assertEqual(ref_overlap_bp(100, 200, 200, 300), 1)
        self.assertTrue(self.sig((100, 200), (200, 300), 1 / 101))
        self.assertFalse(self.sig((100, 200), (200, 300), 2 / 101))

    def test_adjacent_intervals_do_not_overlap(self):
        self.assertFalse(self.sig((100, 200), (201, 300), 1e-9))

    def test_identical_intervals(self):
        self.assertTrue(self.sig((100, 200), (100, 200), 1.0))

    def test_nested_interval_ratios(self):
        # 100-399 (300 bp) contains 200-249 (50 bp): ratios 50/300 and 1.0.
        self.assertTrue(self.sig((100, 399), (200, 249), 50 / 300))
        self.assertFalse(self.sig((100, 399), (200, 249), 0.2))

    def test_one_base_intervals(self):
        self.assertTrue(self.sig((150, 150), (150, 150), 1.0))
        self.assertTrue(self.sig((150, 150), (100, 200), 1 / 101))
        self.assertFalse(self.sig((150, 150), (151, 151), 1e-9))

    def test_different_chromosomes_never_overlap(self):
        sel = TranscriptSelector(overlap_threshold=0.1)
        self.assertFalse(sel._is_significant_overlap(tx("a", "ga", 100, 200, chrom="chr1"),
                                                     tx("b", "gb", 100, 200, chrom="chr2")))


class TestAssessSpatialConflicts(TreeModeTestCase):
    """Non-strict (threshold > 0) conflict reporting."""

    def assess(self, genes, threshold):
        sel = TranscriptSelector(overlap_threshold=threshold)
        for gene in genes.values():
            sel.select_representative(gene)
        sel.assess_spatial_conflicts(genes)
        return sel

    def pairs(self, sel):
        return [(c["gene_1"], c["gene_2"]) for c in sel.spatial_conflicts]

    def test_half_overlap_reported_once(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                sel = self.assess(genes_from(tx("a.t1", "a", 100, 199), tx("b.t1", "b", 150, 249)), 0.5)
                self.assertEqual(self.pairs(sel), [("a", "b")])

    def test_three_mutually_overlapping_genes_give_three_pairs(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                genes = genes_from(tx("a.t1", "a", 100, 300), tx("b.t1", "b", 110, 310),
                                   tx("c.t1", "c", 120, 320))
                sel = self.assess(genes, 0.5)
                self.assertEqual(sorted(self.pairs(sel)), [("a", "b"), ("a", "c"), ("b", "c")])
                self.assertEqual(sel.get_spatial_conflict_summary()["total_conflicts"], 3)

    def test_identical_coordinates_distinct_genes_one_conflict(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                genes = genes_from(tx("a.t1", "a", 100, 300), tx("b.t1", "b", 100, 300))
                sel = self.assess(genes, 0.5)
                self.assertEqual(self.pairs(sel), [("a", "b")])
                self.assertEqual(sel.spatial_conflicts[0]["type"], "redundant_gene_model")
                for g in genes.values():
                    self.assertIn("post_selection_overlap", g.representative.quality_flags)

    def test_shared_boundary_base_detected(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                sel = self.assess(genes_from(tx("a.t1", "a", 100, 200), tx("b.t1", "b", 200, 300)), 0.005)
                self.assertEqual(self.pairs(sel), [("a", "b")])

    def test_adjacent_and_other_chromosome_are_not_conflicts(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                genes = genes_from(tx("a.t1", "a", 100, 200), tx("b.t1", "b", 201, 300),
                                   tx("c.t1", "c", 100, 200, chrom="chr2"))
                self.assertEqual(self.pairs(self.assess(genes, 0.001)), [])

    def test_opposite_strands_follow_same_policy(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                genes = genes_from(tx("a.t1", "a", 100, 199, strand="+"),
                                   tx("b.t1", "b", 150, 249, strand="-"))
                self.assertEqual(self.pairs(self.assess(genes, 0.5)), [("a", "b")])

    def test_real_conflict_classification_preserved(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                genes = genes_from(tx("a.t1", "a", 100, 300, aa_len=100), tx("b.t1", "b", 100, 300, aa_len=90))
                sel = self.assess(genes, 0.5)
                self.assertEqual(sel.get_spatial_conflict_summary()["real_spatial_conflicts"], 1)

    def test_one_base_representatives_do_not_crash(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                genes = genes_from(tx("a.t1", "a", 150, 150), tx("b.t1", "b", 150, 150))
                self.assertEqual(self.pairs(self.assess(genes, 1.0)), [("a", "b")])

    def test_empty_annotation(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                sel = self.assess({}, 0.5)
                self.assertEqual(sel.get_spatial_conflict_summary()["total_conflicts"], 0)

    def test_repeated_calls_do_not_accumulate_or_keep_stale_flags(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                genes = genes_from(tx("a.t1", "a", 100, 300), tx("b.t1", "b", 100, 300),
                                   tx("b.t2", "b", 500, 700, aa_len=50))
                sel = self.assess(genes, 0.5)
                sel.assess_spatial_conflicts(genes)
                self.assertEqual(len(sel.spatial_conflicts), 1)
                # Move gene b to a non-overlapping transcript; the old flag must not stay.
                genes["b"].set_representative(genes["b"].transcripts[1])
                sel.assess_spatial_conflicts(genes)
                self.assertEqual(sel.spatial_conflicts, [])
                self.assertFalse(any("post_selection_overlap" in t.quality_flags
                                     for g in genes.values() for t in g.transcripts))

    def test_report_order_independent_of_input_order(self):
        rng = random.Random(RANDOM_SEED)
        base = [tx(f"g{i}.t1", f"g{i}", 100 + 10 * i, 400 + 10 * i) for i in range(6)]
        expected = None
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                for _rep in range(5):
                    order = base[:]
                    rng.shuffle(order)
                    fresh = [tx(t.id, t.gene_id, t.start, t.end) for t in order]
                    got = self.pairs(self.assess(genes_from(*fresh), 0.5))
                    expected = expected or got
                    self.assertEqual(got, expected)


class TestRandomizedAgainstBruteForce(TreeModeTestCase):
    """Compare production results with an independent O(n^2) reference (seed RANDOM_SEED)."""

    def random_intervals(self, rng, n):
        out = []
        for i in range(n):
            chrom = rng.choice(["chr1", "chr2", "chr3"])
            start = rng.randint(1, 3000)
            end = start + rng.choice([0, 1, 2, rng.randint(0, 400)])
            out.append((f"g{i:03d}", chrom, start, end, rng.choice("+-")))
        return out

    def test_non_strict_conflicts_match_reference(self):
        rng = random.Random(RANDOM_SEED)
        for trial in range(40):
            ivs = self.random_intervals(rng, rng.randint(0, 60))
            threshold = rng.choice([0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0])
            expected = {(a[0], b[0]) for i, a in enumerate(ivs) for b in ivs[i + 1:]
                        if a[1] == b[1] and ref_significant(a[2], a[3], b[2], b[3], threshold)}
            results = []
            for mode in TREE_MODES:
                with self.tree_mode(mode):
                    genes = genes_from(*[tx(f"{g}.t1", g, s, e, chrom=c, strand=st) for g, c, s, e, st in ivs])
                    sel = TranscriptSelector(overlap_threshold=threshold)
                    for gene in genes.values():
                        sel.select_representative(gene)
                    sel.assess_spatial_conflicts(genes)
                    got = [tuple(sorted((c["gene_1"], c["gene_2"]))) for c in sel.spatial_conflicts]
                    self.assertEqual(len(got), len(set(got)), f"duplicate pairs, trial {trial}")
                    self.assertEqual(set(got), expected, f"trial {trial}")
                    results.append([(c["gene_1"], c["gene_2"]) for c in sel.spatial_conflicts])
            self.assertTrue(all(r == results[0] for r in results))

    def test_strict_selection_is_valid_greedy_and_mode_independent(self):
        rng = random.Random(RANDOM_SEED + 1)
        for trial in range(40):
            transcripts = []
            for gi in range(rng.randint(0, 40)):
                chrom = rng.choice(["chr1", "chr2"])
                for ti in range(rng.randint(1, 3)):
                    start = rng.randint(1, 2000)
                    transcripts.append((f"g{gi:03d}", f"g{gi:03d}.t{ti}", chrom, start,
                                        start + rng.randint(0, 300), rng.randint(50, 60)))
            picks = []
            for mode in TREE_MODES:
                with self.tree_mode(mode):
                    for shuffle in (False, True):
                        order = transcripts[:]
                        if shuffle:
                            rng.shuffle(order)
                        genes = genes_from(*[tx(t, g, s, e, aa_len=a, chrom=c) for g, t, c, s, e, a in order])
                        TranscriptSelector(overlap_threshold=0.0).enforce_non_overlapping_representatives(genes)
                        reps = {gid: g.representative for gid, g in genes.items() if g.representative}
                        rlist = list(reps.values())
                        for i, a in enumerate(rlist):
                            for b in rlist[i + 1:]:
                                self.assertFalse(a.chrom == b.chrom and ref_overlap_bp(a.start, a.end, b.start, b.end),
                                                 f"trial {trial}: {a.id} overlaps {b.id}")
                        for gid, gene in genes.items():
                            if gid in reps:
                                continue
                            for cand in gene.transcripts:  # every candidate must collide with a kept one
                                self.assertTrue(any(cand.chrom == r.chrom and
                                                    ref_overlap_bp(cand.start, cand.end, r.start, r.end)
                                                    for r in rlist), f"trial {trial}: {cand.id} was placeable")
                        picks.append(sorted((gid, r.id) for gid, r in reps.items()))
            self.assertTrue(all(p == picks[0] for p in picks), f"trial {trial}")


class TestStrictModeMatrix(TreeModeTestCase):
    """Strict mode (threshold 0) cases from the regression matrix."""

    def enforce(self, *transcripts):
        genes = genes_from(*transcripts)
        TranscriptSelector(overlap_threshold=0.0).enforce_non_overlapping_representatives(genes)
        return {gid: (g.representative.id if g.representative else None) for gid, g in genes.items()}, genes

    def test_identical_coordinates_keep_at_most_one(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                reps, _g = self.enforce(tx("a.t1", "a", 100, 300), tx("b.t1", "b", 100, 300))
                self.assertEqual(reps, {"a": "a.t1", "b": None})

    def test_shared_boundary_base_keeps_one(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                reps, _g = self.enforce(tx("a.t1", "a", 100, 200, aa_len=120), tx("b.t1", "b", 200, 300))
                self.assertEqual(reps, {"a": "a.t1", "b": None})

    def test_adjacent_keeps_both(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                reps, _g = self.enforce(tx("a.t1", "a", 100, 200), tx("b.t1", "b", 201, 300))
                self.assertEqual(reps, {"a": "a.t1", "b": "b.t1"})

    def test_opposite_strands_keep_one(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                reps, _g = self.enforce(tx("a.t1", "a", 100, 200, aa_len=120, strand="+"),
                                        tx("b.t1", "b", 150, 300, strand="-"))
                self.assertEqual(reps, {"a": "a.t1", "b": None})

    def test_different_chromosomes_keep_both(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                reps, _g = self.enforce(tx("a.t1", "a", 100, 200), tx("b.t1", "b", 100, 200, chrom="chr2"))
                self.assertEqual(reps, {"a": "a.t1", "b": "b.t1"})

    def test_alternative_transcript_used_and_missing_alternative_reported(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                reps, genes = self.enforce(tx("a.t1", "a", 100, 300, aa_len=150),
                                           tx("b.t1", "b", 250, 400, aa_len=140),
                                           tx("b.t2", "b", 301, 400, aa_len=120),
                                           tx("c.t1", "c", 120, 200, aa_len=130))
                self.assertEqual(reps, {"a": "a.t1", "b": "b.t2", "c": None})
                self.assertIn("unresolved_spatial_overlap", genes["c"].transcripts[0].quality_flags)

    def test_empty_annotation(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                self.assertEqual(TranscriptSelector(0.0).enforce_non_overlapping_representatives({}), 0)


class TestNonStrictRepresentativeRanking(unittest.TestCase):
    """Non-strict picks must follow the strict ranking, not transcript order in the file."""

    def gene(self, order, lengths):
        g = Gene(id="g1")
        for tid in order:
            g.add_transcript(tx(tid, "g1", 1, 500, aa="M" + "A" * (lengths[tid] - 1)))
        return g

    def test_longer_distinct_protein_wins_in_any_order(self):
        lengths = {"g1.t1": 60, "g1.t2": 90}
        for order in (["g1.t1", "g1.t2"], ["g1.t2", "g1.t1"]):
            with self.subTest(order=order):
                self.assertEqual(TranscriptSelector(0.5).select_representative(self.gene(order, lengths)).id, "g1.t2")
                strict = self.gene(order, lengths)
                TranscriptSelector(0.0).enforce_non_overlapping_representatives({"g1": strict})
                self.assertEqual(strict.representative.id, "g1.t2")

    def test_larger_hash_group_still_wins_over_longer_protein(self):
        g = Gene(id="g1")
        g.add_transcript(tx("g1.t1", "g1", 1, 500, aa="M" + "A" * 89))
        g.add_transcript(tx("g1.t2", "g1", 1, 500, aa="M" + "C" * 59))
        g.add_transcript(tx("g1.t3", "g1", 1, 500, aa="M" + "C" * 59))
        self.assertEqual(TranscriptSelector(0.5).select_representative(g).id, "g1.t2")  # ID tie-break


class TestCodonExtensionCoordinateSync(TreeModeTestCase):
    """Codon integration must keep transcript bounds equal to the exported feature span."""

    def make(self, tid, gid, strand, tx_span, exon_spans, cds_spans, start_codon=None, stop_codon=None):
        t = tx(tid, gid, *tx_span, strand=strand)
        t.exons = [Exon(s, e, strand) for s, e in exon_spans]
        t.cds_regions = [CDS(s, e, strand) for s, e in cds_spans]
        if start_codon:
            t.start_codon = Codon(start_codon[0], start_codon[1], strand, "start")
        if stop_codon:
            t.stop_codon = Codon(stop_codon[0], stop_codon[1], strand, "stop")
        return t

    def curate(self, *transcripts):
        genes = genes_from(*transcripts)
        curator = AnnotationCurator(adjacency_gap_threshold=1)
        for g in genes.values():
            curator.curate_gene(g)
        return genes

    def assert_contains_features(self, t):
        for f in t.exons + t.cds_regions:
            self.assertTrue(t.start <= f.start and f.end <= t.end, f"{t.id} {t.start}-{t.end} vs {f}")

    def test_plus_strand_stop_codon_extends_end(self):
        t = self.make("a.t1", "a", "+", (100, 200), [(100, 200)], [(100, 200)], (100, 102), (201, 203))
        self.curate(t)
        self.assertEqual((t.start, t.end), (100, 203))
        self.assert_contains_features(t)

    def test_minus_strand_stop_codon_extends_start(self):
        t = self.make("a.t1", "a", "-", (104, 300), [(104, 300)], [(104, 300)], (298, 300), (101, 103))
        self.curate(t)
        self.assertEqual((t.start, t.end), (101, 300))
        self.assert_contains_features(t)

    def test_start_codon_extends_either_boundary(self):
        plus = self.make("p.t1", "p", "+", (100, 200), [(100, 200)], [(100, 200)], (97, 99), None)
        minus = self.make("m.t1", "m", "-", (100, 200), [(100, 200)], [(100, 200)], (201, 203), None)
        self.curate(plus, minus)
        self.assertEqual((plus.start, plus.end), (97, 200))
        self.assertEqual((minus.start, minus.end), (100, 203))

    def test_created_codon_features_are_contained(self):
        t = self.make("a.t1", "a", "+", (100, 200), [(100, 200)], [(100, 200)], None, (210, 212))
        self.curate(t)
        self.assertEqual(t.end, 212)
        self.assert_contains_features(t)

    def test_utr_bounds_are_not_shrunk(self):
        t = self.make("a.t1", "a", "+", (50, 300), [(50, 300)], [(100, 200)], (100, 102), (201, 203))
        self.curate(t)
        self.assertEqual((t.start, t.end), (50, 300))

    def test_strict_mode_resolves_codon_created_overlap_in_exported_gff3(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                a = self.make("a.t1", "a", "+", (100, 200), [(100, 200)], [(100, 200)], (100, 102), (201, 203))
                b = self.make("b.t1", "b", "+", (202, 300), [(202, 300)], [(202, 300)])
                a.aa_sequence = "M" * 120 + "*"  # a ranks first
                genes = self.curate(a, b)
                TranscriptSelector(overlap_threshold=0.0).enforce_non_overlapping_representatives(genes)
                with tempfile.TemporaryDirectory() as out:
                    OutputGenerator("GFF3").generate_outputs(genes, out, {}, {})
                    rows = gene_rows(os.path.join(out, "cleaned.gff3"))
                self.assertEqual(overlapping_row_pairs(rows), [])
                self.assertEqual([r[3] for r in rows], ["ID=a"])

    def test_minus_strand_codon_created_overlap_resolved(self):
        for mode in TREE_MODES:
            with self.tree_mode(mode):
                a = self.make("a.t1", "a", "-", (104, 300), [(104, 300)], [(104, 300)], (298, 300), (101, 103))
                a.aa_sequence = "M" * 120 + "*"
                b = self.make("b.t1", "b", "+", (1, 102), [(1, 102)], [(10, 102)])
                genes = self.curate(a, b)
                TranscriptSelector(overlap_threshold=0.0).enforce_non_overlapping_representatives(genes)
                kept = [g.id for g in genes.values() if g.representative]
                self.assertEqual(kept, ["a"])


if __name__ == "__main__":
    unittest.main()
