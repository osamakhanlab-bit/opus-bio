"""Gnoto v2.1.1 comprehensive tBLASTn filter, dossier Section 2b, and ZIP export tests (offline)."""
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


class TestGnoto211FilterRules(unittest.TestCase):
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
        d_ok = gc.classify_hit_detail(self._hit(99, 100000, 1000, 1296, 95.0, 100.0, 100.0, 1e-3))
        self.assertEqual(d_ok["bucket"], "INTACT_SHORT_ORF")
        d_fail = gc.classify_hit_detail(self._hit(99, 100000, 1000, 1296, 95.0, 100.0, 100.0, 1.001e-3))
        self.assertEqual(d_fail["bucket"], "WEAK_HIT")
        self.assertEqual(d_fail["filter_status"], "FILTERED_NOISE")
        d_std = gc.classify_hit_detail(self._hit(100, 100000, 1000, 1299, 95.0, 100.0, 100.0, 0.05))
        self.assertEqual(d_std["bucket"], "INTACT_STANDARD_ORF")

    def test_contig_break_exact_75bp_strand_agnostic(self):
        d_plus = gc.classify_hit_detail(self._hit(400, 1000, 76, 600, 98.0, 60.0, 60.0, 1e-90))
        self.assertEqual(d_plus["edge_dist_bp"], 75)
        self.assertEqual(d_plus["bucket"], "CONTIG_BREAK")
        self.assertEqual(d_plus["call"], "CONTIG_BREAK")
        d_minus = gc.classify_hit_detail(self._hit(400, 1000, 925, 400, 98.0, 60.0, 60.0, 1e-90))
        self.assertEqual(d_minus["edge_dist_bp"], 75)
        self.assertEqual(d_minus["bucket"], "CONTIG_BREAK")
        d_mid = gc.classify_hit_detail(self._hit(400, 1000, 77, 600, 98.0, 60.0, 60.0, 1e-90))
        self.assertEqual(d_mid["edge_dist_bp"], 76)
        self.assertEqual(d_mid["bucket"], "WEAK_HIT")

    def test_contig_break_precedes_split_orf_in_v211(self):
        # High-ID, qcovs=100% >= 80%, qcovhsp=74% < 85%, AND <=75 bp from contig edge -> CONTIG_BREAK (v2.1.1 fix)
        d_edge = gc.classify_hit_detail(self._hit(491, 2000, 10, 1096, 100.0, 100.0, 74.0, 0.0))
        self.assertEqual(d_edge["bucket"], "CONTIG_BREAK")
        # Same hit away from contig edge -> SPLIT_ORF
        d_internal = gc.classify_hit_detail(self._hit(491, 20000, 5000, 6086, 100.0, 100.0, 74.0, 0.0))
        self.assertEqual(d_internal["bucket"], "SPLIT_ORF")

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
        self.assertTrue(abad["reclassified_vs_163"])

    def test_paeo_mtld_preserved_and_spyo_dada_12pct_rejected(self):
        paeo = gc.classify_hit_detail(self._hit(491, 6000000, 2563508, 2564152, 55.8, 94.0, 44.0, 3.0e-59))
        self.assertEqual(paeo["bucket"], "DIVERGENT")
        spyo_dada = gc.classify_hit_detail(self._hit(432, 2000000, 500000, 500150, 43.4, 85.0, 12.0, 2.5e-5))
        self.assertEqual(spyo_dada["bucket"], "WEAK_HIT")
        self.assertTrue(spyo_dada["reclassified_vs_163"])

    def test_scopeA_qcovs_artifact_eliminated(self):
        d = gc.classify_hit_detail(self._hit(70, 5000000, 2000000, 2000046, 45.0, 88.0, 22.0, 0.05))
        self.assertEqual(d["opus_163_call"], "DIVERGENT")
        self.assertEqual(d["bucket"], "WEAK_HIT")
        self.assertAlmostEqual(d["cov_gap_pp"], 66.0)


if __name__ == "__main__":
    unittest.main()
