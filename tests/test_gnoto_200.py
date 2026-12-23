"""Gnoto v2.0.0 comprehensive tBLASTn filter, dossier Section 2b, and ZIP export tests (offline)."""
import io
import json
import os
import sys
import unittest
import zipfile

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import bio_engine as be
import gnoto_confirm as gc
import gnoto_export as gx
import gnoto_schema as gs
import gnoto_verify as gv


class TestGnoto200FilterRules(unittest.TestCase):
    def _hit(self, qlen, slen, sstart, send, pident, qcov, qcovhsp, evalue, bitscore=100.0, sseqid="chr1"):
        return [{
            "qseqid": "q", "sseqid": sseqid, "qlen": qlen, "slen": slen,
            "sstart": sstart, "send": send, "pident": pident, "qcov": qcov,
            "qcovhsp": qcovhsp, "evalue": evalue, "bitscore": bitscore,
        }]

    def test_parse_11col_blast_output(self):
        line = "eco:b0953\tNC_000913.3\t55\t4641652\t1015715\t1015879\t100.0\t100.0\t100.0\t6.2e-34\t120.5\n"
        hits = gc.parse_blast(line)
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0]["qlen"], 55)
        self.assertEqual(hits[0]["slen"], 4641652)
        d = gc.classify_hit_detail(hits)
        self.assertEqual(d["call"], "HIT")
        self.assertEqual(d["bucket"], "INTACT_SHORT_ORF")
        self.assertEqual(d["filter_status"], "RESCUED")
        self.assertFalse(d["reclassified_vs_163"])

    def test_intact_short_vs_standard_and_evalue_boundary(self):
        # 99 aa at exactly 1e-3 passes; 1.001e-3 fails to WEAK_HIT
        d_ok = gc.classify_hit_detail(self._hit(99, 100000, 1000, 1296, 95.0, 100.0, 100.0, 1e-3))
        self.assertEqual(d_ok["bucket"], "INTACT_SHORT_ORF")
        d_fail = gc.classify_hit_detail(self._hit(99, 100000, 1000, 1296, 95.0, 100.0, 100.0, 1.001e-3))
        self.assertEqual(d_fail["bucket"], "WEAK_HIT")
        self.assertEqual(d_fail["filter_status"], "FILTERED_NOISE")
        # 100 aa is INTACT_STANDARD_ORF (not E-gated per D1)
        d_std = gc.classify_hit_detail(self._hit(100, 100000, 1000, 1299, 95.0, 100.0, 100.0, 0.05))
        self.assertEqual(d_std["bucket"], "INTACT_STANDARD_ORF")

    def test_contig_break_exact_75bp_strand_agnostic(self):
        # Plus strand start=76 -> edge_dist = 75 <= 75 -> CONTIG_BREAK
        d_plus = gc.classify_hit_detail(self._hit(400, 1000, 76, 600, 98.0, 60.0, 60.0, 1e-90))
        self.assertEqual(d_plus["edge_dist_bp"], 75)
        self.assertEqual(d_plus["bucket"], "CONTIG_BREAK")
        self.assertEqual(d_plus["call"], "CONTIG_BREAK")
        # Minus strand sstart=925, send=400 -> hi=925, slen-hi=75 -> CONTIG_BREAK
        d_minus = gc.classify_hit_detail(self._hit(400, 1000, 925, 400, 98.0, 60.0, 60.0, 1e-90))
        self.assertEqual(d_minus["edge_dist_bp"], 75)
        self.assertEqual(d_minus["bucket"], "CONTIG_BREAK")
        # 76 bp from edge -> NOT a contig break
        d_mid = gc.classify_hit_detail(self._hit(400, 1000, 77, 600, 98.0, 60.0, 60.0, 1e-90))
        self.assertEqual(d_mid["edge_dist_bp"], 76)
        self.assertEqual(d_mid["bucket"], "WEAK_HIT")

    def test_split_orf_precedes_contig_break(self):
        # High-ID, qcovs=100% >= 80%, qcovhsp=74% < 85%, AND near contig edge -> SPLIT_ORF (D2)
        d = gc.classify_hit_detail(self._hit(491, 2000, 10, 1096, 100.0, 100.0, 74.0, 0.0))
        self.assertEqual(d["bucket"], "SPLIT_ORF")

    def test_all_7_cross_species_rmf_noise_hits_downgraded(self):
        noise = [
            ("abaa", 40.0, 91.0, 55.0, 0.023),
            ("abab", 40.0, 95.0, 55.0, 0.046),
            ("abad", 40.0, 95.0, 55.0, 0.022),
            ("maf", 52.4, 100.0, 38.0, 0.026),
            ("mbb", 52.4, 100.0, 38.0, 0.026),
            ("mbk", 52.4, 100.0, 38.0, 0.026),
            ("sab", 52.2, 89.0, 40.0, 2.0),
        ]
        for org, pid, qc, qh, ev in noise:
            d = gc.classify_hit_detail(self._hit(55, 4000000, 100000, 100090, pid, qc, qh, ev))
            self.assertEqual(d["opus_163_call"], "DIVERGENT", org)
            self.assertEqual(d["bucket"], "WEAK_HIT", org)
            self.assertTrue(d["reclassified_vs_163"], org)
            self.assertEqual(d["filter_status"], "FILTERED_NOISE", org)

    def test_abaumannii_mtlk_harmonized_across_abaa_abab_abad(self):
        abaa = gc.classify_hit_detail(self._hit(370, 4000000, 3291818, 3292660, 41.8, 98.0, 78.0, 1.5e-62))
        abad = gc.classify_hit_detail(self._hit(370, 4000000, 2743765, 2744607, 41.8, 78.0, 78.0, 1.5e-62))
        self.assertEqual(abaa["bucket"], "DIVERGENT")
        self.assertEqual(abad["bucket"], "DIVERGENT")
        self.assertFalse(abaa["reclassified_vs_163"])
        self.assertTrue(abad["reclassified_vs_163"])  # the legacy classifier miscalled abad WEAK_HIT

    def test_paeo_mtld_preserved_and_spyo_dada_12pct_rejected(self):
        paeo = gc.classify_hit_detail(self._hit(491, 6000000, 2563508, 2564152, 55.8, 94.0, 44.0, 3.0e-59))
        self.assertEqual(paeo["bucket"], "DIVERGENT")
        spyo_dada = gc.classify_hit_detail(self._hit(432, 2000000, 500000, 500150, 43.4, 85.0, 12.0, 2.5e-5))
        self.assertEqual(spyo_dada["bucket"], "WEAK_HIT")
        self.assertTrue(spyo_dada["reclassified_vs_163"])

    def test_scopeA_qcovs_artifact_eliminated(self):
        # Scattered fragments summing qcovs=88% on complete chromosome with weak 22% best HSP & E=0.05
        d = gc.classify_hit_detail(self._hit(70, 5000000, 2000000, 2000046, 45.0, 88.0, 22.0, 0.05))
        self.assertEqual(d["opus_163_call"], "DIVERGENT")
        self.assertEqual(d["bucket"], "WEAK_HIT")
        self.assertAlmostEqual(d["cov_gap_pp"], 66.0)


class TestFilterReportDossierAndZip(unittest.TestCase):
    def test_filter_markdown_and_zip_manifest(self):
        cdf = pd.DataFrame([
            gc._row("rmf", "K03812", "eco", "GCF_000005845.2", "control", "HIT",
                    {"sseqid": "NC_000913.3", "sstart": 1, "send": 165, "pident": 100.0, "qcov": 100.0, "qcovhsp": 100.0, "evalue": 6.2e-34, "qlen": 55, "slen": 4641652},
                    detail=gc.classify_hit_detail([{"sseqid": "NC_000913.3", "sstart": 1, "send": 165, "pident": 100.0, "qcov": 100.0, "qcovhsp": 100.0, "evalue": 6.2e-34, "bitscore": 120.0, "qlen": 55, "slen": 4641652}])),
            gc._row("rmf", "K03812", "abaa", "GCA_000746605.1", "missing", "WEAK_HIT",
                    {"sseqid": "CP009256.1", "sstart": 1932165, "send": 1932254, "pident": 40.0, "qcov": 91.0, "qcovhsp": 55.0, "evalue": 0.023, "qlen": 55, "slen": 4000000},
                    detail=gc.classify_hit_detail([{"sseqid": "CP009256.1", "sstart": 1932165, "send": 1932254, "pident": 40.0, "qcov": 91.0, "qcovhsp": 55.0, "evalue": 0.023, "bitscore": 25.0, "qlen": 55, "slen": 4000000}])),
        ])
        md = gc.filter_summary_markdown(cdf)
        self.assertIn("tBLASTn Filter Configuration & Results (Gnoto v2.0.0)", md)
        self.assertIn("Rows Reclassified vs. the Legacy Classifier", md)
        self.assertIn("abaa", md)

        fcsv = gx.build_tblastn_filter_csv(cdf)
        zbytes = gx.build_organism_zip(
            "Acinetobacter baumannii", be.GNOTO_VERSION, "2026-12-23 19:00 UTC",
            dossier_md="# Gnoto\n" + md,
            ko_csv="Gene,KO_ID\nrmf,K03812\n",
            tblastn_csv=cdf.to_csv(index=False),
            tblastn_filter_csv=fcsv,
            json_text=json.dumps({"gnoto_version": be.GNOTO_VERSION}),
            fasta=">seq\nACGT\n",
        )
        with zipfile.ZipFile(io.BytesIO(zbytes)) as z:
            names = z.namelist()
            for expected in ("dossier.md", "ko_table.csv", "tblastn_results.csv",
                             "tblastn_filter_report.csv", "closedloop.json", "sequences.fasta"):
                self.assertTrue(any(n.endswith("/" + expected) for n in names), f"Missing {expected} in {names}")
            freport = pd.read_csv(io.StringIO(z.read([n for n in names if n.endswith("tblastn_filter_report.csv")][0]).decode()))
            self.assertIn("Reclassified_vs_Legacy", freport.columns)
            self.assertIn("Passed_Rescue", freport.columns)
            self.assertTrue(bool(freport[freport["Kegg_Org"] == "abaa"]["Reclassified_vs_Legacy"].iloc[0]))

    def test_schema_03_tracks_contig_break_and_former_name(self):
        w = pd.DataFrame([{
            "Substrate_or_Axis": "Sodium Fumarate", "Gene": "dctA", "KO_ID": "K11103",
            "Strains": "3/5", "Conservation_%": 60.0, "N_Missing": 2,
            "tBLASTn_Checked": "2/2", "tBLASTn_Rescued": 0, "tBLASTn_Split_ORF": 0,
            "tBLASTn_Contig_Break": 1, "tBLASTn_Divergent": 1,
            "tBLASTn_Bucket": "CONTIG_BREAK:1, DIVERGENT:1",
        }])
        doc = gx.build_round({"target_organism": "Test Org", "wake_organism": "Test Org",
                              "wake_df": w, "wake_total_strains": 5})
        parsed = gs.Round.model_validate(doc)
        self.assertEqual(parsed.schema_version, "0.3")
        self.assertEqual(parsed.gnoto_version, "2.0.0")
        self.assertEqual(parsed.former_name, "OPUS")
        self.assertEqual(parsed.kegg_profile[0].tblastn_contig_break, 1)
        self.assertIn("contig-break", " | ".join(parsed.warnings))


if __name__ == "__main__":
    unittest.main()
