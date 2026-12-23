"""Offline tests (no network). Run:  python -m unittest discover -s tests -v"""
import json, os, sys, unittest
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import bio_engine as be
import gnoto_export
from gnoto_schema import Round


class TestKeywordScreen(unittest.TestCase):
    def test_antitoxin_not_toxin(self):
        self.assertEqual(be.match_safety_rules("YoeB-like toxin-antitoxin system antitoxin"), {})
        self.assertEqual(be.match_safety_rules("antitoxin"), {})

    def test_substring_false_positives_gone(self):
        self.assertEqual(be.match_safety_rules("paralog protein"), {})

    def test_generic_vs_specific(self):
        self.assertEqual(be.match_safety_rules("acriflavin resistance protein")["amr_genes"][1], "generic")
        self.assertEqual(be.match_safety_rules("translational repressor RegA")["integrase_lysogeny"][1], "generic")
        self.assertEqual(be.match_safety_rules("phage integrase")["integrase_lysogeny"][1], "specific")
        self.assertEqual(be.match_safety_rules("Shiga toxin subunit A")["toxin_virulence"][1], "specific")
        self.assertEqual(be.match_safety_rules("class A beta-lactamase")["amr_genes"][1], "specific")


class TestExport(unittest.TestCase):
    def state(self):
        wake = pd.DataFrame([
            {"Substrate_or_Axis": "Sodium Fumarate", "Gene": "dctA", "KO_ID": "K11103", "Strains": "22/22", "Conservation_%": 100.0},
            {"Substrate_or_Axis": "D-Mannitol", "Gene": "mtlK", "KO_ID": "K10111", "Strains": "10/22", "Conservation_%": 45.5},
            {"Substrate_or_Axis": "D-Mannitol", "Gene": "mtlD", "KO_ID": "K00045", "Strains": "13/22", "Conservation_%": 59.1},
            {"Substrate_or_Axis": "Ribosome Dormancy", "Gene": "hpf", "KO_ID": "K05808", "Strains": "22/22", "Conservation_%": 100.0},
        ])
        flagged = pd.DataFrame([{"Category": "Safety Flag — AMR Keyword", "Confidence": "generic", "Protein_ID": "X.1",
                                 "Locus_Tag": "L1", "Coordinates_bp": "1..90", "GenBank_Product": "acriflavin resistance protein"}])
        ps = {"accession": "TEST123.1", "length_bp": 90000, "hypothetical_pct": 45.4, "flagged_df": flagged}
        return {"target_organism": "Pseudomonas aeruginosa", "wake_organism": "Pseudomonas aeruginosa",
                "wake_df": wake, "wake_total_strains": 22, "atlas_ncbi": None, "atlas_bacdive": None, "phage_scan": ps}

    def test_round_valid_and_priors(self):
        doc = gnoto_export.build_round(self.state())
        Round.model_validate(json.loads(json.dumps(doc)))
        names = {p["substrates"][0]["name"]: p for p in doc["wake_priors"]}
        self.assertNotIn("Ribosome Dormancy", names)
        self.assertAlmostEqual(names["D-Mannitol"]["prior_mean"], 0.523, places=3)
        self.assertEqual(names["D-Mannitol"]["scale"], "ko_support_fraction")
        self.assertEqual(doc["phages"][0]["flags"][0]["confidence"], "generic")
        self.assertEqual(len(doc["kegg_profile"]), 4)

    def test_warnings_and_control_specs(self):
        doc = gnoto_export.build_round(self.state())
        w = " | ".join(doc["warnings"])
        self.assertIn("lifestyle unverified", w)
        self.assertIn("dormancy_model not set", w)
        self.assertIn("mtlK", w)                      # 10/22 -> possible annotation gap
        self.assertNotIn("dctA (K11103)", w)          # 100% -> no gap warning
        self.assertIn("Na+", doc["design"]["constraints"]["control_specs"]["osmotic_control"])

    def test_low_hypothetical_warns(self):
        st = self.state(); st["phage_scan"]["hypothetical_pct"] = 1.4
        self.assertIn("heavily curated", " ".join(gnoto_export.build_round(st)["warnings"]))

    def test_prime_window_rules(self):
        base = gnoto_export.build_round(self.state())
        def run(order, win):
            d = json.loads(json.dumps(base))
            d["design"]["suggested_runs"] = [{
                "exp_id": "E1", "run_type": "treatment", "isolate_id": d["isolates"][0]["isolate_id"],
                "phage_id": "TEST123.1", "substrates": [{"name": "D-Mannitol", "conc_mM": 10}],
                "moi": 1.0, "dosing_order": order, "prime_window_h": win}]
            return Round.model_validate(d)
        run("simultaneous", 0); run("wake_first", 2)
        with self.assertRaises(ValueError): run("simultaneous", 3)
        with self.assertRaises(ValueError): run("wake_first", 0)

    def test_empty_state_raises(self):
        with self.assertRaises(ValueError):
            gnoto_export.build_round({"target_organism": "x"})


if __name__ == "__main__":
    unittest.main()
