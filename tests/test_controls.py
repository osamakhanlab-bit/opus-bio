"""Offline unit tests for Gnoto v2.1.1 Phase 2 Synthetic Controls & CONTIG_BREAK Precedence."""
import os
import sys
import unittest

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import gnoto_confirm as gc
import gnoto_controls as gctrl


def _make_cds_dna(n_codons: int = 80) -> str:
    """Build a valid ORF DNA sequence with ATG start, repeating non-stop codons, and TAA stop."""
    motif = ["GCG", "CTG", "AAA", "GAT", "TTC", "GGC", "ATC", "CAG", "CGT", "ACC"]
    body = [motif[i % len(motif)] for i in range(n_codons - 2)]
    return "ATG" + "".join(body) + "TAA"


class TestPerturbationsAndScorecard(unittest.TestCase):
    def setUp(self):
        self.flank_l = "C" * 300
        self.cds = _make_cds_dna(70)  # 210 bp = 70 aa (short ORF, like P. aeruginosa rmf)
        self.flank_r = "G" * 300
        self.contig = self.flank_l + self.cds + self.flank_r
        self.records = [("chr1 synthetic", self.contig)]
        self.start_1b = 301
        self.end_1b = 300 + len(self.cds)

    def test_v211_contig_break_precedes_split_orf(self):
        """Regression test for the PAO1 v2.0.0 bug: high-ID hit <=75 bp from edge with qcovs>=80% MUST be CONTIG_BREAK."""
        edge_hit = [{
            "qseqid": "dctA", "sseqid": "chr1_edgeA",
            "qlen": 430, "slen": 10000,
            "sstart": 20, "send": 790,
            "pident": 100.0, "qcov": 95.0, "qcovhsp": 60.0,
            "evalue": 1e-120, "bitscore": 480.0,
        }]
        detail = gc.classify_hit_detail(edge_hit, query_len=430)
        self.assertEqual(gc.CONFIRM_VERSION, "2.1.1")
        self.assertEqual(detail["edge_dist_bp"], 19)
        self.assertEqual(detail["bucket"], "CONTIG_BREAK")
        self.assertEqual(detail["call"], "CONTIG_BREAK")
        self.assertFalse(detail["passed_rescue"])

        # Same hit far from contig edge (>75 bp) remains SPLIT_ORF
        mid_hit = [{
            "qseqid": "dctA", "sseqid": "chr1",
            "qlen": 430, "slen": 10000,
            "sstart": 2000, "send": 2770,
            "pident": 100.0, "qcov": 95.0, "qcovhsp": 60.0,
            "evalue": 1e-120, "bitscore": 480.0,
        }]
        detail_mid = gc.classify_hit_detail(mid_hit, query_len=430)
        self.assertEqual(detail_mid["bucket"], "SPLIT_ORF")

    def test_clean_deletion_removes_exact_cds_length(self):
        pert, note = gctrl.apply_perturbation(
            self.records, "chr1", self.start_1b, self.end_1b, "+", "clean_deletion"
        )
        self.assertEqual(len(pert), 1)
        self.assertEqual(len(pert[0][1]), len(self.contig) - len(self.cds))
        self.assertIn("excised", note)

    def test_truncation_30_and_60_both_strands(self):
        for cond, frac in [("truncation_30pct", 0.30), ("truncation_60pct", 0.60)]:
            for strand in ("+", "-"):
                pert, _ = gctrl.apply_perturbation(
                    self.records, "chr1", self.start_1b, self.end_1b, strand, cond
                )
                expected_keep = int(round(len(self.cds) * frac))
                self.assertEqual(len(pert[0][1]), len(self.flank_l) + expected_keep + len(self.flank_r))

    def test_frameshift_del_and_ins(self):
        pert_d, _ = gctrl.apply_perturbation(
            self.records, "chr1", self.start_1b, self.end_1b, "+", "frameshift", frameshift_mode="del"
        )
        pert_i, _ = gctrl.apply_perturbation(
            self.records, "chr1", self.start_1b, self.end_1b, "-", "frameshift", frameshift_mode="ins"
        )
        self.assertEqual(len(pert_d[0][1]), len(self.contig) - 1)
        self.assertEqual(len(pert_i[0][1]), len(self.contig) + 1)

    def test_contig_edge_break_splits_into_two_contigs_with_pad(self):
        pert, note = gctrl.apply_perturbation(
            self.records, "chr1", self.start_1b, self.end_1b, "+", "contig_edge_break", edge_pad_bp=15
        )
        self.assertEqual(len(pert), 2)
        self.assertTrue(pert[0][0].startswith("chr1_edgeA"))
        self.assertTrue(pert[1][0].startswith("chr1_edgeB"))
        self.assertEqual(len(pert[0][1]) + len(pert[1][1]), len(self.contig) + 30)
        self.assertIn("pad=15 bp", note)

    def test_synthetic_divergent_preserves_length_and_frame(self):
        pert, note = gctrl.apply_perturbation(
            self.records, "chr1", self.start_1b, self.end_1b, "+", "divergent", divergent_target_id=0.52
        )
        self.assertEqual(len(pert[0][1]), len(self.contig))
        mut_cds = pert[0][1][self.start_1b - 1 : self.end_1b]
        self.assertTrue(mut_cds.startswith("ATG"))
        self.assertTrue(mut_cds.endswith("TAA"))
        self.assertNotEqual(mut_cds, self.cds)
        self.assertIn("synthetic divergent", note)

    def test_end_to_end_evaluation_with_mock_blast(self):
        """Simulate realistic tblastn hits across all 6 conditions (including qcovs>=80 on contig_edge_break)."""
        def mock_blast(qfaa, fna_path):
            name = os.path.basename(fna_path)
            if "orig" in name or "intact" in name:
                return [{"sseqid": "chr1", "qlen": 70, "slen": len(self.contig), "sstart": 301, "send": 510, "pident": 100.0, "qcov": 100.0, "qcovhsp": 100.0, "evalue": 1.8e-46, "bitscore": 145.0}]
            if "clean_deletion" in name:
                return []
            if "truncation_60pct" in name:
                return [{"sseqid": "chr1", "qlen": 70, "slen": 726, "sstart": 301, "send": 426, "pident": 100.0, "qcov": 60.0, "qcovhsp": 60.0, "evalue": 1e-22, "bitscore": 88.0}]
            if "contig_edge_break" in name:
                # Even when qcovs=95% >= 80%, edge_dist=20 <= 75 bp MUST classify as CONTIG_BREAK in v2.1.1
                return [{"sseqid": "chr1_edgeA", "qlen": 70, "slen": 446, "sstart": 301, "send": 426, "pident": 100.0, "qcov": 95.0, "qcovhsp": 60.0, "evalue": 1e-22, "bitscore": 88.0}]
            if "frameshift" in name:
                return [{"sseqid": "chr1", "qlen": 70, "slen": len(self.contig) - 1, "sstart": 301, "send": 426, "pident": 98.0, "qcov": 97.0, "qcovhsp": 59.0, "evalue": 1e-21, "bitscore": 85.0}]
            if "divergent" in name:
                return [{"sseqid": "chr1", "qlen": 70, "slen": len(self.contig), "sstart": 301, "send": 510, "pident": 52.0, "qcov": 96.0, "qcovhsp": 96.0, "evalue": 1e-18, "bitscore": 72.0}]
            return []

        rows = gctrl.evaluate_single_target(
            organism="Pseudomonas aeruginosa",
            genome_id="PAO1",
            gene="rmf",
            query_header="pae:PA3049",
            query_protein_seq="M" * 70,
            genome_records=self.records,
            conditions=gctrl.DEFAULT_CONDITIONS,
            blast_fn=mock_blast,
        )
        df = pd.DataFrame(rows)
        sc = gctrl.compute_control_scorecard(df)
        self.assertEqual(sc["n_cases"], 6)
        self.assertEqual(sc["rescue_sensitivity_pct"], 100.0)
        self.assertEqual(sc["rescue_specificity_pct"], 100.0)
        self.assertEqual(sc["false_rescues"], 0)
        self.assertEqual(sc["rule_of_three_upper_95_pct"], 60.0)
        self.assertEqual(len(sc["failures"]), 1)
        self.assertEqual(sc["failures"].iloc[0]["Condition"], "truncation_60pct")
        self.assertEqual(sc["failures"].iloc[0]["Actual_Bucket"], "WEAK_HIT")
        md = gctrl.scorecard_markdown(df)
        self.assertIn("Rule of Three", md)


if __name__ == "__main__":
    unittest.main()
