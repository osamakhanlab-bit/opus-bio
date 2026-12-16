"""OPUS 1.6.3 regression tests (offline)."""
import os, sys, unittest
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import bio_engine as be
import opus_confirm as oc
import opus_export
import opus_verify as ov


class TestCodingDensity(unittest.TestCase):
    def test_union_counts_overlaps_once(self):
        self.assertEqual(be.union_length([(0, 100), (50, 150), (200, 250)]), 200)
        self.assertEqual(be.union_length([]), 0)

    def test_density_over_100_is_fail(self):
        ps = {"cds_count": 1, "length_bp": 1000, "hypothetical_pct": 50.0, "gc_percent": 40.0, "coding_bp": 1917,
              "modules_df": pd.DataFrame([{"Length_bp": 1917}]), "useful": {"lysis_endolysin": [], "tail_fiber_rbp": []}}
        rows = ov.verify_phage(ps)
        d = [r for r in rows if r["Check"] == "Coding density"][0]
        self.assertEqual(d["Status"], ov.FAIL)

    def test_density_normal_is_pass(self):
        ps = {"cds_count": 1, "length_bp": 1000, "hypothetical_pct": 50.0, "gc_percent": 40.0, "coding_bp": 920,
              "modules_df": pd.DataFrame([{"Length_bp": 920}]), "useful": {"lysis_endolysin": [], "tail_fiber_rbp": []}}
        d = [r for r in ov.verify_phage(ps) if r["Check"] == "Coding density"][0]
        self.assertEqual(d["Status"], ov.PASS)


class TestAbsentKoDonor(unittest.TestCase):
    def wake(self):
        return pd.DataFrame([{"Substrate_or_Axis": "Ribosome Dormancy", "Gene": "rmf", "KO_ID": "K03812",
                              "Example_Locus": "Not found", "Strains": "0/5", "Conservation_%": 0.0, "N_Missing": 5,
                              "Missing_Strains": "a1, a2, a3, a4, a5", "N_Loci_Example_Org": 0}])

    def run_flow(self, scope, blast_calls):
        def getter(url):
            if "/aaseq" in url:
                return ">eco:b0953 rmf\nMKRQKRDRLERAHQRGYQAGIAGRSKEMCPYQTLNQRSQWLGGWREAMADRVVDQ\n"
            return "DATA_SOURCE RefSeq (Assembly: GCF_000000001.1)\n"
        def blast(q, s):
            blast_calls.append(s); return []
        return oc.confirm_variable_kos(self.wake(), scope=scope, getter=getter, fetch_genome=lambda a: f"/f/{a}", blast=blast)

    def test_variable_scope_skips_absent_kos(self):
        self.assertTrue(self.run_flow("variable", []).empty)

    def test_all_missing_uses_donor_and_caps_genomes(self):
        calls = []
        df = self.run_flow("all_missing", calls)
        self.assertEqual(set(df[df.Role == "missing"].Kegg_Org) - {""}, {"a1", "a2", "a3"})
        self.assertIn("cross-species", " ".join(df.Note))
        self.assertEqual(len(df[df.Call == "NOT_SEARCHED"]), 1)

    def test_default_cap_is_60(self):
        self.assertEqual(oc.DEFAULT_MAX_GENOMES, 60)


class TestMatrixAdjusted(unittest.TestCase):
    def test_adjusted_percent_shown(self):
        res = [{"organism": "P", "wake_df": pd.DataFrame([{
            "Substrate_or_Axis": "Ribosome Dormancy", "Gene": "rmf", "KO_ID": "K03812", "Strains": "13/22",
            "Conservation_%": 59.1, "tBLASTn_Rescued": 9, "tBLASTn_Split_ORF": 0}])}]
        m = opus_export.cross_organism_matrix(res)
        self.assertIn("59.1 -> 100.0 (tBLASTn +9)", m["P"].iloc[0])


if __name__ == "__main__":
    unittest.main()
