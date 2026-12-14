"""Offline tests for the 1.3.1 fixes and the verification layer. Run: python -m unittest discover -s tests -v"""
import os, sys, unittest
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import bio_engine as be
import opus_verify as ov


class TestAnnotationClassifier(unittest.TestCase):
    def test_classes(self):
        c = be.classify_annotation
        self.assertEqual(c("hypothetical protein"), "hypothetical")
        self.assertEqual(c("Protein of unknown function DUF1234"), "hypothetical")
        self.assertEqual(c("gp12"), "generic_unnamed")
        self.assertEqual(c("putative protein"), "generic_unnamed")
        self.assertEqual(c(None), "unannotated")
        self.assertEqual(c("protein kinase"), "named")
        self.assertEqual(c("tail fibre protein"), "named")
        self.assertEqual(c("DNA polymerase"), "named")

    def test_tail_fibre_british_spelling_counted(self):
        self.assertTrue(any(k in "tail fibre protein" for k in be.USEFUL_KEYWORDS["tail_fiber_rbp"]))


class TestDuplicateWording(unittest.TestCase):
    def test_distinct_strains_not_called_duplicate(self):
        self.assertNotIn("DUPLICATE", be.classify_identity("paev:N297_4609", "paei:N296_4609", 100.0, False))
        self.assertIn("not a duplicate", be.classify_identity("paev:N297_4609", "paei:N296_4609", 100.0, False))

    def test_same_record_is_duplicate(self):
        self.assertTrue(be.classify_identity("pae:PA4463", "pae:PA4463", 100.0, False).startswith("DUPLICATE"))

    def test_truncated_and_distinct(self):
        self.assertIn("TRUNCATED", be.classify_identity("a", "b", 100.0, True))
        self.assertEqual(be.classify_identity("a", "b", 99.0, False), "Distinct")


class TestFusion(unittest.TestCase):
    def fr(self):
        pep = be.TUMOR_PEPTIDE_PRESETS["RGD4C (αvβ3/αvβ5 Integrin — Cyclic)"]
        return be.engineer_cancer_phage_fusion(list(be.M13_COAT_SCAFFOLDS)[0], pep["seq"], be.LINKERS["(GGGGS)3 — 15 aa Flexible"],
                                               True, pep["provenance"])

    def test_leader_23aa_and_300bp(self):
        fr = self.fr()
        self.assertEqual(fr["signal_aa_length"], 23)
        self.assertEqual(fr["dna_length_bp"], 300)  # 228 + 69 + 3
        self.assertNotIn("SFAAAEGDD", fr["colabfold_fasta"])

    def test_verification_passes_clean_construct(self):
        rows = pd.DataFrame(ov.verify_fusion(self.fr()))
        self.assertEqual(rows[rows.Status == ov.FAIL].shape[0], 0, rows.to_string())

    def test_old_24aa_leader_is_caught(self):
        sc = be.M13_COAT_SCAFFOLDS[list(be.M13_COAT_SCAFFOLDS)[0]]
        old = sc["signal_seq"]
        try:
            sc["signal_seq"] = old + "A"
            rows = pd.DataFrame(ov.verify_fusion(self.fr()))
            self.assertGreater(rows[rows.Status == ov.FAIL].shape[0], 0)
        finally:
            sc["signal_seq"] = old


class TestWakeTable(unittest.TestCase):
    def test_rmf_missing_list_must_be_complete(self):
        base = {"Gene": "rmf", "Strains": "13/22", "Conservation_%": 59.1, "Example_Locus": "pae:PA3049", "Status": "Variable"}
        good = pd.DataFrame([{**base, "Missing_Strains": ",".join(f"s{i}" for i in range(9))}])
        bad = pd.DataFrame([{**base, "Missing_Strains": "s1, s2, s3, s4, s5"}])  # the 1.3.0 truncation bug
        self.assertEqual(pd.DataFrame(ov.verify_wake_table(good, 22)).query("Status=='FAIL'").shape[0], 0)
        self.assertGreater(pd.DataFrame(ov.verify_wake_table(bad, 22)).query("Status=='FAIL'").shape[0], 0)


class TestPrimers(unittest.TestCase):
    def test_roundtrip_on_designed_primers(self):
        import random
        random.seed(4)
        tpl = "".join(random.choice("ACGT") for _ in range(600))
        df, err = be.design_pcr_primers("t", tpl, 120, 300, 62.0, 3)
        self.assertFalse(err)
        res = pd.DataFrame(ov.verify_primers(df, tpl))
        self.assertEqual(res[res.Status == ov.FAIL].shape[0], 0, res.to_string())

    def test_wrong_template_fails(self):
        tpl = "ACGT" * 150
        df = pd.DataFrame([{"Pair": 1, "Forward_5to3": "GGGGGGGGGGGGGGGGGGGG", "Reverse_5to3": "CCCCCCCCCCCCCCCCCCCC",
                            "Fwd_Tm_C": 60, "Rev_Tm_C": 60, "Amplicon_bp": 100}])
        self.assertGreater(pd.DataFrame(ov.verify_primers(df, tpl)).query("Status=='FAIL'").shape[0], 0)


class TestOnlineWithFakeGetter(unittest.TestCase):
    def test_flags_wrong_ko_and_wrong_product(self):
        wake = pd.DataFrame([{"Gene": "hpf", "KO_ID": "K05808", "Example_Locus": "pae:PA4463"}])
        def getter(url, params=None, expect_json=False, **kw):
            if "kegg" in url:
                return "DEFINITION  (RefSeq) hypothetical\nORTHOLOGY   K99999\nAASEQ\n  102\n"
            return {"results": [{"primaryAccession": "Q9HUX1", "sequence": {"length": 102},
                                 "proteinDescription": {"recommendedName": {"fullName": {"value": "Elongation factor Tu"}}}}]}
        r = ov.run_online(wake, getter)
        self.assertIn(ov.FAIL, set(r.Status))   # KO mismatch
        self.assertIn(ov.WARN, set(r.Status))   # product mismatch

    def test_network_down_gives_skip_not_crash(self):
        wake = pd.DataFrame([{"Gene": "hpf", "KO_ID": "K05808", "Example_Locus": "pae:PA4463"}])
        def getter(*a, **k): raise ConnectionError("down")
        self.assertEqual(set(ov.run_online(wake, getter).Status), {ov.SKIP})


if __name__ == "__main__":
    unittest.main()


class TestPrimerDesignMatchesVerifier(unittest.TestCase):
    def test_designed_primers_pass_own_screen(self):
        import random
        random.seed(7)
        tpl = "".join(random.choice("ACGT") for _ in range(600))
        df, err = be.design_pcr_primers("TEST", tpl, min_prod=120, max_prod=380, opt_tm=62.0, num_return=3)
        self.assertIsNone(err)
        self.assertGreater(len(df), 0)
        for _, r in df.iterrows():
            self.assertEqual(be.primer_pair_issues(r["Forward_5to3"], r["Reverse_5to3"], r["Fwd_Tm_C"], r["Rev_Tm_C"]), [])
        rows = pd.DataFrame(ov.verify_primers(df, tpl))
        self.assertEqual(rows[rows.Status == ov.WARN].shape[0], 0, rows.to_string())
        self.assertEqual(rows[rows.Status == ov.FAIL].shape[0], 0, rows.to_string())
