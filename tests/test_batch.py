"""Tests for the all-organism scan: zip contents, comparison matrix, failure handling, and the full
button flow in the Streamlit app with every network call replaced by a fake."""
import io, json, os, sys, unittest, zipfile
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pandas as pd
import bio_engine as be
import gnoto_export as gx


def wdf(pct_mtl, alt=""):
    rows = [
        {"Substrate_or_Axis": "D-Mannitol", "Gene": "mtlD", "KO_ID": "K00045", "Strains": "x/y",
         "Conservation_%": pct_mtl, "Route_Call": "alt_route_only" if alt else "primary_present", "Alt_Route_Strains": alt},
        {"Substrate_or_Axis": "Ribosome Dormancy", "Gene": "rmf", "KO_ID": "K03812", "Strains": "x/y",
         "Conservation_%": 59.1, "Route_Call": "primary_variable", "Alt_Route_Strains": ""},
    ]
    return pd.DataFrame(rows)


def ok(name, pct, alt=""):
    return {"label": name, "organism": name, "counts": {"PASS": 60, "WARN": 2, "FAIL": 0, "INFO": 5}, "online_ran": True,
            "notes": [], "dossier_md": f"# dossier {name}", "table_csv": "a,b\n1,2\n", "json_text": json.dumps({"o": name}),
            "fasta": f">{name}\nACGT\n", "wake_df": wdf(pct, alt)}


class TestBatchZip(unittest.TestCase):
    def build(self, results):
        raw = gx.build_batch_zip(results, "9.9.9", "2026-12-14 16:00 UTC")
        return zipfile.ZipFile(io.BytesIO(raw))

    def test_layout_and_content(self):
        z = self.build([ok("Escherichia coli", 0.0, "64/64"), ok("Pseudomonas aeruginosa", 95.5)])
        names = z.namelist()
        root = "Gnoto_v9.9.9_AllOrganisms_2026-12-14/"
        for f in ("00_SUMMARY.md", "01_cross_organism_KO_matrix.csv", "02_cross_organism_KO_long.csv",
                  "escherichia-coli/dossier.md", "escherichia-coli/ko_table.csv", "escherichia-coli/closedloop.json",
                  "escherichia-coli/sequences.fasta", "pseudomonas-aeruginosa/dossier.md"):
            self.assertIn(root + f, names)
        self.assertEqual(z.read(root + "escherichia-coli/dossier.md").decode(), "# dossier Escherichia coli")

    def test_matrix_shows_alt_route(self):
        z = self.build([ok("Escherichia coli", 0.0, "64/64"), ok("Pseudomonas aeruginosa", 95.5)])
        csv = z.read("Gnoto_v9.9.9_AllOrganisms_2026-12-14/01_cross_organism_KO_matrix.csv").decode()
        self.assertIn("0 (alt 100)", csv)
        self.assertIn("95.5", csv)
        self.assertIn("Escherichia coli", csv.splitlines()[0])

    def test_failed_organism_is_reported_not_fatal(self):
        z = self.build([ok("Escherichia coli", 100.0),
                        {"label": "K. pneumoniae", "organism": "Klebsiella pneumoniae", "error": "RuntimeError: boom"}])
        summ = z.read("Gnoto_v9.9.9_AllOrganisms_2026-12-14/00_SUMMARY.md").decode()
        self.assertIn("FAILED: RuntimeError: boom", summ)
        self.assertFalse([n for n in z.namelist() if "klebsiella" in n])

    def test_all_failed_still_makes_a_zip(self):
        z = self.build([{"label": "x", "organism": "x", "error": "e"}])
        self.assertIn("No successful runs", z.read("Gnoto_v9.9.9_AllOrganisms_2026-12-14/01_cross_organism_KO_matrix.csv").decode())

    def test_duplicate_names_do_not_overwrite(self):
        z = self.build([ok("Escherichia coli", 1.0), ok("Escherichia coli", 2.0)])
        self.assertEqual(len([n for n in z.namelist() if n.endswith("dossier.md")]), 2)


class TestAppBatchFlow(unittest.TestCase):
    """Press the real sidebar button with fake databases and check the ZIP the app offers."""

    def fake_everything(self):
        from unittest import mock
        def full(org):
            d = wdf(95.5)
            d["Organism"] = org
            d["Example_Locus"] = "x:1"
            d["Category"] = "Test"
            d["Biological_Role"] = "role"
            d["Status"] = "Variable"
            d["N_Loci_Example_Org"] = 1
            d["All_Loci_Example_Org"] = "x:1"
            d["Locus_Choice_Basis"] = "only_locus"
            d["Alt_Route"] = ""
            d["N_Missing"] = 1
            d["Missing_Strains"] = "q"
            d["Evidence_Type"] = "KEGG KO presence (not phenotypic proof)"
            d["Strains"] = "21/22"
            return d
        fake_wake = lambda org: (22, full(org), {"hpf": ["a:1", "b:2", "c:3"]})
        def ncbi(org, email):
            return {"organism": org, "tax_id": "1", "genome_strain": "S1", "accession": "GCF_1.1", "assembly_level": "Complete",
                    "biosample": "SAMN1", "genome_mb": 1.0, "gc_percent": 50.0, "gene_count": 10, "source_url": "u",
                    "retrieved_utc": "t", "lineage": "l", "recent_assemblies": pd.DataFrame()}
        def bacdive(org):
            return {"found": False}
        seq = "ATGAAACCCGGGTTTAAACCCGGGTTTAAACCCGGGTTTAAACCCGGGTTTAAACCCGGGTTTAAACCCGGGTTTAAACCCGGGTTTAAATAA" * 2
        patches = [
            mock.patch.object(be, "resolve_organism_name", lambda raw, email="": raw.strip()),
            mock.patch.object(be, "fetch_ncbi_genome_summary", ncbi),
            mock.patch.object(be, "fetch_bacdive_profile", bacdive),
            mock.patch.object(be, "fetch_kegg_organism_pathways", lambda org: ({}, pd.DataFrame())),
            mock.patch.object(be, "run_wake_and_lyse_conservation", fake_wake),
            mock.patch.object(be, "search_genbank_phages", lambda host, retmax=10, email="": pd.DataFrame()),
            mock.patch.object(be, "fetch_kegg_ortholog_records", lambda loci, **k: []),
            mock.patch.object(be, "fetch_kegg_ntseq", lambda locus: seq),
            mock.patch.object(be, "safe_get", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("offline"))),
        ]
        return patches

    def test_button_runs_all_six_and_offers_zip(self):
        from streamlit.testing.v1 import AppTest
        patches = self.fake_everything()
        for p in patches:
            p.start()
        try:
            at = AppTest.from_file(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "app.py"),
                                   default_timeout=120).run()
            btn = [b for b in at.sidebar.button if b.label.startswith("SCAN ALL 6 PRESETS")]
            self.assertTrue(btn, "batch button missing")
            btn[0].click().run()
            self.assertFalse(at.exception, [e.value for e in at.exception])
            res = at.session_state["batch_results"]
            self.assertEqual(len(res), 6)
            self.assertEqual([r["organism"] for r in res][:2], ["Pseudomonas aeruginosa", "Acinetobacter baumannii"])
            self.assertTrue(all(not r.get("error") for r in res), [r.get("error") for r in res])
            z = zipfile.ZipFile(io.BytesIO(at.session_state["batch_zip"]))
            self.assertEqual(len([n for n in z.namelist() if n.endswith("dossier.md")]), 6)
            self.assertEqual(len([n for n in z.namelist() if n.endswith("closedloop.json")]), 6)
        finally:
            for p in patches:
                p.stop()


if __name__ == "__main__":
    unittest.main()
