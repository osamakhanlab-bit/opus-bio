"""Offline tests (no network). Run:  python -m unittest discover -s tests -v"""
import json, os, sys, unittest
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import bio_engine as be
import opus_export
from opus_schema import Round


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
        doc = opus_export.build_round(self.state())
        Round.model_validate(json.loads(json.dumps(doc)))
        names = {p["substrates"][0]["name"]: p for p in doc["wake_priors"]}
        self.assertNotIn("Ribosome Dormancy", names)
        self.assertAlmostEqual(names["D-Mannitol"]["prior_mean"], 0.523, places=3)
        self.assertEqual(names["D-Mannitol"]["scale"], "ko_support_fraction")
        self.assertEqual(doc["phages"][0]["flags"][0]["confidence"], "generic")
        self.assertEqual(len(doc["kegg_profile"]), 4)

    def test_empty_state_raises(self):
        with self.assertRaises(ValueError):
            opus_export.build_round({"target_organism": "x"})


if __name__ == "__main__":
    unittest.main()
