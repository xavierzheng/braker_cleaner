#!/usr/bin/env python3
"""
End-to-end overlap tests on a synthetic, biologically consistent fixture.

The fixture writes real ORFs (ATG ... stop, no internal stop) into a random genome,
so every intended transcript passes the existing sequence-quality filters. Outputs
are checked from the files on disk with the independent output_validator module.

Run as a script to print the output-level audit table:
    python -m gene_curation_pipeline.tests.test_end_to_end_overlap [SAVE_DIR]
With SAVE_DIR, each run's inputs and exported files are kept in SAVE_DIR/<run name>/.
"""

import contextlib
import json
import logging
import os
import random
import shutil
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../..')))

from gene_curation_pipeline.core import processors
from gene_curation_pipeline.core.config import PipelineConfig
from gene_curation_pipeline.core.parsers import PYFAIDX_AVAILABLE
from gene_curation_pipeline.core.pipeline import GeneCurationPipeline
from gene_curation_pipeline.tests.output_validator import (
    failed_checks, genome_md5, parse_annotation, reciprocal_overlap, translate, validate_outputs)

FIXTURE_SEED = 20261211
SENSE_CODONS = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"
                if a + b + c not in ("TAA", "TAG", "TGA")]
COMP = str.maketrans("ACGT", "TGCA")

# (gene, transcript, chrom, strand, tx span, exon spans, true CDS spans incl. stop (ascending),
#  n_aa, annotation drops the stop codon from CDS/exon/transcript, internal-Met offset of a parent ORF)
# Comments give the intended strict-mode (--overlap-threshold 0) outcome.
SPEC = [
    # chr1: + strand stop codon outside the annotated CDS; merging it reaches gB's 5' UTR.
    ("gA", "gA.t1", "chr1", "+", (101, 343), [(101, 343)], [(101, 343)], 80, True, None),   # kept
    ("gB", "gB.t1", "chr1", "+", (342, 700), [(342, 700)], [(351, 533)], 60, False, None),  # dropped
    # chr2: - strand stop codon at the low end; merging it reaches gD's 3' UTR (opposite strand).
    ("gC", "gC.t1", "chr2", "-", (301, 543), [(301, 543)], [(301, 543)], 80, True, None),   # kept
    ("gD", "gD.t1", "chr2", "+", (50, 302), [(50, 302)], [(60, 242)], 60, False, None),     # dropped
    # chr3: gF's best isoform overlaps gE (UTRs only); its internal-Met isoform does not.
    ("gE", "gE.t1", "chr3", "+", (101, 400), [(101, 400)], [(101, 373)], 90, False, None),  # kept
    ("gF", "gF.t1", "chr3", "+", (351, 650), [(351, 650)], [(381, 623)], 80, False, None),
    ("gF", "gF.t2", "chr3", "+", (441, 650), [(441, 650)], [(441, 623)], 60, False, ("gF.t1", 20)),  # kept
    # chr4: identical coordinates, adjacent genes, one shared base.
    ("gG", "gG.t1", "chr4", "+", (101, 400), [(101, 400)], [(101, 313)], 70, False, None),  # kept
    ("gH", "gH.t1", "chr4", "+", (101, 400), [(101, 400)], [(101, 313)], 70, False, ("gG.t1", 0)),  # dropped
    ("gI", "gI.t1", "chr4", "+", (601, 900), [(601, 900)], [(601, 783)], 60, False, None),  # kept
    ("gJ", "gJ.t1", "chr4", "+", (901, 1200), [(901, 1200)], [(911, 1093)], 60, False, None),  # kept
    ("gK", "gK.t1", "chr4", "+", (1301, 1600), [(1301, 1600)], [(1301, 1498)], 65, False, None),  # kept
    ("gL", "gL.t1", "chr4", "+", (1600, 1900), [(1600, 1900)], [(1610, 1792)], 60, False, None),  # dropped
    # chr5: same coordinates as gG on another chromosome; a two-exon - strand gene (phase 2).
    ("gM", "gM.t1", "chr5", "+", (101, 400), [(101, 400)], [(101, 313)], 70, False, None),  # kept
    ("gN", "gN.t1", "chr5", "-", (601, 1000), [(601, 700), (801, 1000)],
     [(648, 700), (801, 951)], 67, False, None),                                              # kept
    # chr6: malformed input, exon starts before its transcript row; gP's 3' UTR touches it.
    ("gO", "gO.t1", "chr6", "+", (301, 600), [(295, 600)], [(301, 513)], 70, False, None),  # kept
    ("gP", "gP.t1", "chr6", "+", (50, 297), [(50, 297)], [(60, 242)], 60, False, None),     # dropped
]
CHROM_LEN = 2500
EXPECTED_STRICT = {"gA": "gA.t1", "gC": "gC.t1", "gE": "gE.t1", "gF": "gF.t2", "gG": "gG.t1",
                   "gI": "gI.t1", "gJ": "gJ.t1", "gK": "gK.t1", "gM": "gM.t1", "gN": "gN.t1",
                   "gO": "gO.t1"}
# Codon integration off: gA/gC keep a CDS without stop codon and fail quality, so gB/gD stay.
EXPECTED_STRICT_NO_CODON = {k: v for k, v in EXPECTED_STRICT.items() if k not in ("gA", "gC")}
EXPECTED_STRICT_NO_CODON.update({"gB": "gB.t1", "gD": "gD.t1"})


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def build_fixture(out_dir, fmt="gff3", order_seed=None):
    """Write genome.fa, annotation, cds.fa and aa.fa; return their paths."""
    rng = random.Random(FIXTURE_SEED)
    genome = {c: [rng.choice("ACGT") for _ in range(CHROM_LEN)] for c in sorted({s[2] for s in SPEC})}
    orfs, rows_by_gene = {}, {}
    for gene, tid, chrom, strand, span, exons, cds, n_aa, drop_stop, parent in SPEC:
        if parent:  # shares the parent's reading frame (internal Met, or an identical copy)
            p_orf, offset = orfs[parent[0]], parent[1]
            if offset:  # make codon `offset` of the parent a Met, then start the child there
                orfs[parent[0]] = p_orf = p_orf[:3 * offset] + "ATG" + p_orf[3 * offset + 3:]
            orf = p_orf[3 * offset:]
        else:
            orf = "ATG" + "".join(rng.choice(SENSE_CODONS) for _ in range(n_aa - 1)) + "TAA"
        assert len(orf) == 3 * (n_aa + 1) == sum(e - s + 1 for s, e in cds), tid
        orfs[tid] = orf
        genomic = orf if strand == "+" else revcomp(orf)
        pos = 0
        for s, e in cds:
            genome[chrom][s - 1:e] = list(genomic[pos:pos + e - s + 1])
            pos += e - s + 1
        # Annotated features; optionally drop the stop codon from CDS/exon/transcript.
        ann_cds, ann_exons, ann_span = [list(c) for c in cds], [list(x) for x in exons], list(span)
        stop = (cds[-1][1] - 2, cds[-1][1]) if strand == "+" else (cds[0][0], cds[0][0] + 2)
        start = (cds[0][0], cds[0][0] + 2) if strand == "+" else (cds[-1][1] - 2, cds[-1][1])
        if drop_stop:
            if strand == "+":
                ann_cds[-1][1] -= 3; ann_exons[-1][1] -= 3; ann_span[1] -= 3
            else:
                ann_cds[0][0] += 3; ann_exons[0][0] += 3; ann_span[0] += 3
        ordered = ann_cds if strand == "+" else ann_cds[::-1]
        done, phased = 0, []
        for s, e in ordered:
            phased.append((s, e, (3 - done % 3) % 3))
            done += e - s + 1
        rows_by_gene.setdefault(gene, []).append(
            (tid, chrom, strand, ann_span, ann_exons, sorted(phased), start, stop))

    paths = {k: os.path.join(out_dir, n) for k, n in
             (("genome", "genome.fa"), ("cds", "input.cds.fa"), ("aa", "input.aa"),
              ("annotation", f"input.{fmt}"))}
    with open(paths["genome"], "w") as fh:
        for chrom, bases in genome.items():
            seq = "".join(bases)
            fh.write(f">{chrom}\n" + "".join(seq[i:i + 60] + "\n" for i in range(0, len(seq), 60)))
    with open(paths["cds"], "w") as fc, open(paths["aa"], "w") as fa:
        for tid, orf in orfs.items():
            fc.write(f">{tid}\n{orf}\n")
            fa.write(f">{tid}\n{translate(orf).rstrip('*')}\n")

    def attrs(kind, gene, tid=None, n=None):
        if fmt == "gtf":
            return f'gene_id "{gene}";' + (f' transcript_id "{tid}";' if tid else "")
        if kind == "gene":
            return f"ID={gene}"
        if kind == "mRNA":
            return f"ID={tid};Parent={gene}"
        return f"ID={tid}.{kind}{n};Parent={tid}"

    genes = list(rows_by_gene)
    if order_seed is not None:
        random.Random(order_seed).shuffle(genes)
    with open(paths["annotation"], "w") as fh:
        fh.write("##gff-version 3\n" if fmt == "gff3" else "")
        for gene in genes:
            txs = rows_by_gene[gene]
            chrom, strand = txs[0][1], txs[0][2]
            g_s, g_e = min(t[3][0] for t in txs), max(t[3][1] for t in txs)
            row = lambda kind, s, e, ph, a: fh.write(f"{chrom}\tSYN\t{kind}\t{s}\t{e}\t.\t{strand}\t{ph}\t{a}\n")
            row("gene", g_s, g_e, ".", attrs("gene", gene))
            for tid, _c, _st, span, exons, cds, start, stop in txs:
                row("mRNA" if fmt == "gff3" else "transcript", span[0], span[1], ".", attrs("mRNA", gene, tid))
                for n, (s, e) in enumerate(exons, 1):
                    row("exon", s, e, ".", attrs("exon", gene, tid, n))
                for n, (s, e, ph) in enumerate(cds, 1):
                    row("CDS", s, e, ph, attrs("cds", gene, tid, n))
                row("start_codon", start[0], start[1], 0, attrs("start_codon", gene, tid, 1))
                row("stop_codon", stop[0], stop[1], 0, attrs("stop_codon", gene, tid, 1))
    return paths


def run_pipeline(paths, out_dir, threshold, codon_integration=True, intervaltree=None):
    """Run the real pipeline; return (pipeline, success). Closes its log file and genome."""
    cfg = PipelineConfig()
    cfg.overlap_threshold = threshold
    cfg.enable_codon_integration = codon_integration
    patch = (mock.patch.object(processors, "INTERVALTREE_AVAILABLE", intervaltree)
             if intervaltree is not None else contextlib.nullcontext())
    root = logging.getLogger()
    before = set(root.handlers)
    pipe = GeneCurationPipeline(cfg)
    with patch:
        ok = pipe.run(paths["annotation"], paths["cds"], paths["aa"], paths["genome"], out_dir)
    for h in set(root.handlers) - before:  # the pipeline adds a FileHandler per run
        root.removeHandler(h)
        h.close()
    if pipe.sequence_handler and pipe.sequence_handler.genome:
        pipe.sequence_handler.genome.close()
    return pipe, ok


def input_counts(annotation_path):
    genes, tx = set(), set()
    gtf = annotation_path.endswith(".gtf")
    with open(annotation_path) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) != 9:
                continue
            if c[2] == "gene":
                genes.add(c[8])
            elif c[2] in ("mRNA", "transcript"):
                tx.add(c[8].split('transcript_id "')[1].split('"')[0] if gtf else c[8].split("ID=")[1].split(";")[0])
    return len(genes), len(tx), tx


def audit_run(fmt, threshold, codon_integration=True, intervaltree=None, order_seed=None, save_to=None):
    """Build, run and independently audit one configuration; return a summary dict."""
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        paths = build_fixture(tmp, fmt, order_seed)
        md5_before = genome_md5(paths["genome"])
        out = os.path.join(tmp, "out")
        pipe, ok = run_pipeline(paths, out, threshold, codon_integration, intervaltree)
        n_genes, n_tx, input_tids = input_counts(paths["annotation"])
        report = validate_outputs(out, paths["genome"], input_tids)
        ann = parse_annotation(os.path.join(out, f"cleaned.{fmt}"))
        with open(os.path.join(out, f"cleaned.{fmt}")) as fh:
            exported = fh.read()
        review = {}
        with open(os.path.join(out, "manual_review_transcripts.txt")) as fh:
            for line in fh:
                if line.strip() and not line.startswith("#"):
                    gid, _tids, _reason, flags = line.rstrip("\n").split("\t")
                    review[gid] = flags.split(",")
        rep_tx = {t["gene"]: tid for tid, t in ann["transcripts"].items()}
        # Independent reciprocal-overlap pairs among exported genes (threshold > 0 only).
        g = sorted(ann["genes"].items())
        ref_pairs = sorted((a, b) for i, (a, ga) in enumerate(g) for b, gb in g[i + 1:]
                           if threshold > 0 and ga[0] == gb[0]
                           and reciprocal_overlap(ga[1], ga[2], gb[1], gb[2])[0] > 0
                           and min(reciprocal_overlap(ga[1], ga[2], gb[1], gb[2])[1:]) >= threshold)
        summary = pipe.selector.get_spatial_conflict_summary() if pipe.selector else {"conflicts": []}
        internal_pairs = [(c["gene_1"], c["gene_2"]) for c in summary["conflicts"]]
        quality_passing = sum(len(pipe.selector._filter_by_quality(gene.transcripts))
                              for gene in pipe.genes.values()) if pipe.selector else 0
        if save_to:  # keep inputs and exports so every number can be recounted
            shutil.copytree(tmp, save_to, dirs_exist_ok=True)
        return {
            "format": fmt, "threshold": threshold, "codon_integration": codon_integration,
            "intervaltree": processors.INTERVALTREE_AVAILABLE if intervaltree is None else intervaltree,
            "order_seed": order_seed, "pipeline_ok": ok,
            "input_genes [file]": n_genes, "input_transcripts [file]": n_tx,
            "quality_passing_candidates [internal]": quality_passing,
            "retained_genes [file]": report["n_genes"],
            "retained_transcripts [file]": report["n_transcripts"],
            "excluded_unresolved_overlap [file]": sorted(k for k, v in review.items()
                                                         if "unresolved_spatial_overlap" in v),
            "excluded_other [file]": sorted(k for k, v in review.items()
                                            if "unresolved_spatial_overlap" not in v),
            "conflict_pairs [internal]": internal_pairs,
            "conflict_pairs [file, independent]": ref_pairs,
            "exported_gene_overlap_pairs [file]": report["n_overlap_pairs"],
            "failed_checks [file]": failed_checks(report, strict=threshold == 0),
            "genome_unchanged": md5_before == genome_md5(paths["genome"]),
            "representatives": rep_tx,
            "exported_annotation": exported,
            "bounds_extended": sorted(t.id for gene in pipe.genes.values() for t in gene.transcripts
                                      if "transcript_bounds_extended_to_features" in t.quality_flags),
        }


class TestBundledExampleData(unittest.TestCase):
    """example_data/ must stay the synthetic fixture (no real organism data)."""

    def test_example_data_matches_synthetic_fixture(self):
        example = os.path.join(os.path.dirname(__file__), "..", "..", "example_data")
        names = {"genome": "genome.fa", "cds": "braker.cds.fa", "aa": "braker.aa"}
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            for fmt in ("gff3", "gtf"):
                paths = build_fixture(tmp, fmt)
                for key, name in {**names, "annotation": f"braker.{fmt}"}.items():
                    with open(paths[key], "rb") as made, open(os.path.join(example, name), "rb") as shipped:
                        self.assertEqual(made.read(), shipped.read(), f"example_data/{name} differs from build_fixture()")


@unittest.skipUnless(PYFAIDX_AVAILABLE, "pyfaidx is required for genome-based end-to-end tests")
class TestEndToEndOverlap(unittest.TestCase):

    def assert_clean(self, res):
        self.assertTrue(res["pipeline_ok"])
        self.assertEqual(res["failed_checks [file]"], [])
        self.assertTrue(res["genome_unchanged"])

    def test_strict_gff3_and_gtf_have_zero_overlaps(self):
        for fmt in ("gff3", "gtf"):
            with self.subTest(fmt=fmt):
                res = audit_run(fmt, 0.0)
                self.assert_clean(res)
                self.assertEqual(res["exported_gene_overlap_pairs [file]"], 0)
                self.assertEqual(res["representatives"], EXPECTED_STRICT)
                self.assertEqual(res["excluded_unresolved_overlap [file]"], ["gB", "gD", "gH", "gL", "gP"])
                self.assertEqual(res["bounds_extended"], ["gA.t1", "gC.t1", "gO.t1"])

    def test_strict_without_codon_integration(self):
        res = audit_run("gff3", 0.0, codon_integration=False)
        self.assert_clean(res)
        self.assertEqual(res["exported_gene_overlap_pairs [file]"], 0)
        self.assertEqual(res["representatives"], EXPECTED_STRICT_NO_CODON)
        self.assertEqual(res["bounds_extended"], ["gO.t1"])

    def test_non_strict_conflicts_match_exported_coordinates(self):
        for fmt in ("gff3", "gtf"):
            with self.subTest(fmt=fmt):
                res = audit_run(fmt, 0.5)
                self.assert_clean(res)
                self.assertEqual(res["conflict_pairs [internal]"], res["conflict_pairs [file, independent]"])
                self.assertIn(("gG", "gH"), res["conflict_pairs [internal]"])

    def test_intervaltree_availability_does_not_change_results(self):
        if not processors.INTERVALTREE_AVAILABLE:
            self.skipTest("intervaltree not installed; only the fallback path can run")
        for threshold in (0.0, 0.5):
            with self.subTest(threshold=threshold):
                on, off = audit_run("gff3", threshold, intervaltree=True), audit_run("gff3", threshold, intervaltree=False)
                for key in ("exported_annotation", "conflict_pairs [internal]", "representatives"):
                    self.assertEqual(on[key], off[key], key)

    def test_shuffled_input_order_gives_same_selection(self):
        for threshold in (0.0, 0.5):
            base = audit_run("gff3", threshold)
            for seed in (1, 2, 3):
                with self.subTest(threshold=threshold, order_seed=seed):
                    res = audit_run("gff3", threshold, order_seed=seed)
                    self.assertEqual(res["representatives"], base["representatives"])
                    self.assertEqual(res["conflict_pairs [internal]"], base["conflict_pairs [internal]"])

    def test_empty_annotation(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            paths = build_fixture(tmp, "gff3")
            with open(paths["annotation"], "w") as fh:
                fh.write("##gff-version 3\n")
            out = os.path.join(tmp, "out")
            _pipe, ok = run_pipeline(paths, out, 0.0)
            self.assertTrue(ok)
            report = validate_outputs(out, paths["genome"])
            self.assertEqual((report["n_genes"], report["n_transcripts"], report["n_overlap_pairs"]), (0, 0, 0))


if __name__ == "__main__":
    logging.basicConfig(level=logging.ERROR)
    runs = [("gff3", 0.0, True, None, None), ("gtf", 0.0, True, None, None),
            ("gff3", 0.0, False, None, None), ("gff3", 0.5, True, None, None),
            ("gtf", 0.5, True, None, None), ("gff3", 0.0, True, False, None),
            ("gff3", 0.5, True, False, None), ("gff3", 0.0, True, None, 1)]
    results = []
    for fmt, thr, codon, tree, seed in runs:
        name = f"{fmt}_thr{thr}_{'codon' if codon else 'nocodon'}_{'tree' if tree is None else 'notree'}_order{seed}"
        res = audit_run(fmt, thr, codon, tree, seed,
                        save_to=os.path.join(sys.argv[1], name) if len(sys.argv) > 1 else None)
        res["saved_as"] = name
        res.pop("exported_annotation")
        results.append(res)
    print(json.dumps(results, indent=1, default=list))
