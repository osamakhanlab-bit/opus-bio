"""Offline unit tests for Gnoto Phase 2 Synthetic Controls & Research Summary Dashboard."""
import io
import os
import sys
import unittest
import zipfile

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import gnoto_confirm as gc
import gnoto_controls as gctrl
import gnoto_dashboard as gdash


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
        """Simulate realistic tblastn hits across all 6 conditions and verify scorecard math."""
        def mock_blast(qfaa, fna_path):
            name = os.path.basename(fna_path)
            if "orig" in name or "intact" in name:
                return [{"sseqid": "chr1", "qlen": 70, "slen": len(self.contig), "sstart": 301, "send": 510, "pident": 100.0, "qcov": 100.0, "qcovhsp": 100.0, "evalue": 1.8e-46, "bitscore": 145.0}]
            if "clean_deletion" in name:
                return []
            if "truncation_60pct" in name:
                return [{"sseqid": "chr1", "qlen": 70, "slen": 726, "sstart": 301, "send": 426, "pident": 100.0, "qcov": 60.0, "qcovhsp": 60.0, "evalue": 1e-22, "bitscore": 88.0}]
            if "contig_edge_break" in name:
                return [{"sseqid": "chr1_edgeA", "qlen": 70, "slen": 446, "sstart": 301, "send": 426, "pident": 100.0, "qcov": 60.0, "qcovhsp": 60.0, "evalue": 1e-22, "bitscore": 88.0}]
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
        self.assertEqual(sc["rule_of_three_upper_95_pct"], 60.0)  # 3/5 = 60%
        # Intact, clean_deletion, contig_edge_break, frameshift, divergent = 5/6 exact;
        # single-piece truncation_60pct honestly surfaces as WEAK_HIT vs protocol SPLIT_ORF
        self.assertEqual(len(sc["failures"]), 1)
        self.assertEqual(sc["failures"].iloc[0]["Condition"], "truncation_60pct")
        self.assertEqual(sc["failures"].iloc[0]["Actual_Bucket"], "WEAK_HIT")
        md = gctrl.scorecard_markdown(df)
        self.assertIn("Rule of Three", md)

    def test_v211_contig_break_precedence_over_inflated_qcovs(self):
        """Regression for live PAO1 dctA/rmf test: Edge_Dist_bp=19..20 with qcovs=100% must call CONTIG_BREAK."""
        edge_hit = [{
            "qseqid": "pae:PA1183", "sseqid": "NC_002516.2_edgeA",
            "qlen": 436, "slen": 1285317, "sstart": 1284513, "send": 1285298,
            "pident": 100.0, "qcov": 100.0, "qcovhsp": 60.0, "evalue": 5.1e-165, "bitscore": 520.0,
        }]
        res_edge = gc.classify_hit_detail(edge_hit, query_len=436)
        self.assertEqual(res_edge["bucket"], "CONTIG_BREAK")
        self.assertEqual(res_edge["edge_dist_bp"], 19)
        self.assertFalse(res_edge["passed_rescue"])

        interior_fs = [{
            "qseqid": "pae:PA1183", "sseqid": "NC_002516.2",
            "qlen": 436, "slen": 6264403, "sstart": 1285037, "send": 1285820,
            "pident": 100.0, "qcov": 100.0, "qcovhsp": 60.0, "evalue": 0.0, "bitscore": 520.0,
        }]
        res_fs = gc.classify_hit_detail(interior_fs, query_len=436)
        self.assertEqual(res_fs["bucket"], "SPLIT_ORF")
        self.assertFalse(res_fs["passed_rescue"])


class TestResearchDashboard(unittest.TestCase):
    def test_verified_baseline_totals_and_charts(self):
        bundle = gdash.load_verified_baseline()
        sp = bundle["species_df"]
        gm = bundle["gene_df"]
        kpis = gdash.compute_board_kpis(sp)
        self.assertEqual(kpis["n_species"], 6)
        self.assertEqual(kpis["total_genomes"], 221)
        self.assertEqual(kpis["total_searched"], 95)
        self.assertEqual(kpis["total_rescued"], 39)
        self.assertEqual(kpis["short_orf_rescued"], 33)
        self.assertEqual(kpis["std_orf_rescued"], 6)
        self.assertEqual(kpis["split_orf"], 5)
        self.assertEqual(kpis["contig_break"], 0)
        self.assertEqual(kpis["divergent"], 21)
        self.assertEqual(kpis["weak_hit"], 30)
        self.assertEqual(kpis["reclassified"], 8)
        self.assertEqual(kpis["total_fail"], 0)

        fig1 = gdash.build_outcomes_by_species_fig(sp)
        fig2 = gdash.build_conservation_heatmap_fig(gm, show_post_rescue=True)
        fig3 = gdash.build_mechanism_donut_fig(kpis)
        self.assertGreater(len(fig1.data), 0)
        self.assertEqual(len(fig2.data), 1)
        self.assertEqual(len(fig3.data), 1)

        sheet1 = gdash.export_sheet1_species_log_csv(sp, run_date="2026-12-23")
        self.assertIn("all_complete_yn", sheet1)
        self.assertIn("Pseudomonas aeruginosa", sheet1)

        md = gdash.build_research_summary_markdown(sp, bundle["source_label"])
        self.assertIn("221", md)
        self.assertIn("structural zero", md)

    def test_obsidian_dark_charts_and_html_table(self):
        bundle = gdash.load_verified_baseline()
        sp = bundle["species_df"]
        gm = bundle["gene_df"]
        kpis = gdash.compute_board_kpis(sp)

        fig_bar_dark = gdash.build_outcomes_by_species_fig(sp, dark_mode=True)
        fig_hm_dark = gdash.build_conservation_heatmap_fig(gm, show_post_rescue=True, dark_mode=True)
        fig_pie_dark = gdash.build_mechanism_donut_fig(kpis, dark_mode=True)
        self.assertEqual(fig_bar_dark.layout.paper_bgcolor, "#0b0c10")
        self.assertEqual(fig_hm_dark.layout.paper_bgcolor, "#0b0c10")
        self.assertEqual(fig_pie_dark.layout.paper_bgcolor, "#0b0c10")

        cm = pd.DataFrame([[2, 0], [0, 4]], index=["CONTIG_BREAK", "SPLIT_ORF"], columns=["CONTIG_BREAK", "SPLIT_ORF"])
        fig_cm_dark = gdash.build_confusion_matrix_fig(cm, dark_mode=True)
        fig_cm_light = gdash.build_confusion_matrix_fig(cm, dark_mode=False)
        self.assertEqual(fig_cm_dark.layout.paper_bgcolor, "#0b0c10")
        self.assertIn("255,255,255", fig_cm_light.layout.paper_bgcolor)

        tbl_html = gdash.render_dark_species_table_html(sp)
        self.assertIn("dark-summary-table", tbl_html)
        self.assertIn("Pseudomonas aeruginosa", tbl_html)
        self.assertIn("rmf (+9)", tbl_html)


if __name__ == "__main__":
    unittest.main()
