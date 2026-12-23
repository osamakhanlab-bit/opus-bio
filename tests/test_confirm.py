"""Offline tests for gnoto_confirm (no network, no BLAST+). Run:  python -m unittest discover -s tests -v"""
import os, sys, unittest
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import gnoto_confirm as gc
import gnoto_export
import gnoto_verify


def wake():
    return pd.DataFrame([
        {"Substrate_or_Axis": "Ribosome Dormancy", "Gene": "rmf", "KO_ID": "K03812", "Example_Locus": "eco:b0953",
         "Strains": "3/5", "Conservation_%": 60.0, "N_Missing": 2, "Missing_Strains": "ecx, ecy",
         "N_Loci_Example_Org": 1, "Status": "Variable (missing in 2/5: ecx, ecy)", "Evidence_Type": "KEGG KO presence"},
        {"Substrate_or_Axis": "Ribosome Dormancy", "Gene": "hpf", "KO_ID": "K05808", "Example_Locus": "eco:b3203",
         "Strains": "5/5", "Conservation_%": 100.0, "N_Missing": 0, "Missing_Strains": "",
         "N_Loci_Example_Org": 1, "Status": "Core", "Evidence_Type": "KEGG KO presence"},
    ])


def fake_getter(url):
    if "/aaseq" in url:
        return ">eco:b0953 rmf\nMKRQKRDRLERAHQRGYQAGIAGRSKEMCPYQTLNQRSQWLGGWREAMADRVVDQ\n"
    code = url.rsplit(":", 1)[-1]
    return f"ENTRY T0{code}\nDATA_SOURCE RefSeq (Assembly: GCF_{sum(map(ord, code)):09d}.1)\n"


class TestPureHelpers(unittest.TestCase):
    def test_parse_and_classify(self):
        hits = gc.parse_blast("chr1\t100\t250\t72.5\t100\t1e-20\t60.1\nchr2\t5\t40\t30.0\t40\t3.0\t12.0\n")
        self.assertEqual(len(hits), 2)
        call, best = gc.classify_hits(hits)
        self.assertEqual(call, "HIT"); self.assertEqual(best["sseqid"], "chr1")
        self.assertEqual(gc.classify_hits([hits[1]])[0], "WEAK_HIT")
        mk = lambda pid, cov: [{"sseqid": "c", "sstart": 1, "send": 9, "pident": pid, "qcov": cov, "evalue": 1e-50, "bitscore": 90.0}]
        self.assertEqual(gc.classify_hits(mk(47.6, 99))[0], "DIVERGENT")   # the paeo mtlK case: a paralog, not the gene
        self.assertEqual(gc.classify_hits(mk(55.8, 94))[0], "DIVERGENT")   # the paeo mtlD case
        self.assertEqual(gc.classify_hits(mk(100, 100))[0], "HIT")         # the rmf cases
        self.assertEqual(gc.classify_hits(mk(92, 100))[0], "HIT")
        self.assertEqual(gc.classify_hits([])[0], "NO_HIT")

    def test_bad_lines_ignored(self):
        self.assertEqual(gc.parse_blast("garbage\nchr\tx\ty\t1\t2\t3\t4"), [])

    def test_assembly_accession(self):
        self.assertEqual(gc.pick_assembly_accession("DATA_SOURCE  RefSeq (Assembly: GCF_000005845.2)"), "GCF_000005845.2")
        self.assertIsNone(gc.pick_assembly_accession("no accession here"))

    def test_fasta_parse(self):
        self.assertEqual(gc.parse_fasta_text(">h x\nAAA\nCC\n>h2\nGG\n"), ("h x", "AAACC"))

    def test_select_targets(self):
        self.assertEqual(list(gc.select_targets(wake())["Gene"]), ["rmf"])


class TestConfirmFlow(unittest.TestCase):
    def run_flow(self, blast):
        return gc.confirm_variable_kos(wake(), getter=fake_getter, fetch_genome=lambda acc: f"/fake/{acc}.fna", blast=blast)

    def test_rescue_counted_when_control_ok(self):
        df = self.run_flow(lambda q, s: [{"sseqid": "c", "sstart": 1, "send": 99, "pident": 80.0, "qcov": 100.0,
                                          "evalue": 1e-15, "bitscore": 50.0}])
        self.assertEqual(sorted(df["Role"].unique()), ["control", "missing"])
        out = gc.apply_confirmation(wake(), df)
        r = out[out["Gene"] == "rmf"].iloc[0]
        self.assertEqual(r["tBLASTn_Control"], "ok"); self.assertEqual(r["tBLASTn_Rescued"], 2)
        self.assertEqual(r["tBLASTn_Checked"], "2/2")
        self.assertEqual(r["Strains"], "3/5")            # KEGG numbers untouched
        self.assertEqual(out[out["Gene"] == "hpf"].iloc[0]["tBLASTn_Checked"], "")

    def test_failed_control_blocks_rescue(self):
        df = self.run_flow(lambda q, s: [])
        out = gc.apply_confirmation(wake(), df)
        r = out[out["Gene"] == "rmf"].iloc[0]
        self.assertEqual(r["tBLASTn_Control"], "FAILED"); self.assertEqual(r["tBLASTn_Rescued"], 0)
        self.assertEqual(gnoto_verify.verify_confirmation(out)[0]["Status"], gnoto_verify.WARN)

    def test_control_hits_but_missing_do_not(self):
        hit = [{"sseqid": "c", "sstart": 1, "send": 9, "pident": 90.0, "qcov": 100.0, "evalue": 1e-9, "bitscore": 40.0}]
        # control genome is 'eco' -> GCF_000000311.1
        df = self.run_flow(lambda q, s: hit if "000000311" in s else [])
        calls = dict(zip(df["Kegg_Org"], df["Call"]))
        self.assertEqual(calls, {"eco": "HIT", "ecx": "NO_HIT", "ecy": "NO_HIT"})
        out = gc.apply_confirmation(wake(), df)
        self.assertEqual(out[out["Gene"] == "rmf"].iloc[0]["tBLASTn_Rescued"], 0)
        row = gnoto_verify.verify_confirmation(out)[0]
        self.assertIn("no hidden copies", row["Check"]); self.assertEqual(row["Status"], gnoto_verify.INFO)

    def test_errors_do_not_raise(self):
        def boom(q, s): raise RuntimeError("blast died")
        df = self.run_flow(boom)
        self.assertTrue((df["Call"] == "ERROR").all())
        out = gc.apply_confirmation(wake(), df)
        self.assertEqual(out[out["Gene"] == "rmf"].iloc[0]["tBLASTn_Rescued"], 0)

    def test_max_genomes_cap_reported(self):
        df = gc.confirm_variable_kos(wake(), getter=fake_getter, fetch_genome=lambda a: "/x", blast=lambda q, s: [], max_genomes=1)
        self.assertIn("NOT_SEARCHED", set(df["Call"]))


class TestDivergent(unittest.TestCase):
    def test_divergent_not_rescued(self):
        div = [{"sseqid": "c", "sstart": 1, "send": 9, "pident": 50.0, "qcov": 99.0, "evalue": 1e-90, "bitscore": 90.0}]
        ctl = [{"sseqid": "c", "sstart": 1, "send": 9, "pident": 100.0, "qcov": 100.0, "evalue": 0.0, "bitscore": 99.0}]
        df = gc.confirm_variable_kos(wake(), getter=fake_getter, fetch_genome=lambda a: f"/fake/{a}.fna",
                                     blast=lambda q, s: ctl if "000000311" in s else div)
        out = gc.apply_confirmation(wake(), df)
        r = out[out["Gene"] == "rmf"].iloc[0]
        self.assertEqual((r["tBLASTn_Rescued"], r["tBLASTn_Divergent"]), (0, 2))
        row = gnoto_verify.verify_confirmation(out)[0]
        self.assertIn("no hidden copies", row["Check"]); self.assertIn("divergent", row["Detail"])


class TestExports(unittest.TestCase):
    def test_organism_zip_has_dossier_and_tblastn(self):
        import io, zipfile
        b = gnoto_export.build_organism_zip("Pseudomonas aeruginosa", "1.6.0", "2026-12-14 17:00 UTC", "# dossier",
                                           ko_csv="a,b\n1,2\n", tblastn_csv="Gene,Call\nrmf,HIT\n")
        names = zipfile.ZipFile(io.BytesIO(b)).namelist()
        self.assertTrue(any(n.endswith("/dossier.md") for n in names))
        self.assertTrue(any(n.endswith("/tblastn_results.csv") for n in names))
        self.assertTrue(any(n.endswith("/ko_table.csv") for n in names))
        z = zipfile.ZipFile(io.BytesIO(b))
        self.assertIn("rmf,HIT", z.read([n for n in names if n.endswith("tblastn_results.csv")][0]).decode())

    def test_organism_zip_without_confirmation_says_so(self):
        import io, zipfile
        b = gnoto_export.build_organism_zip("E. coli", "1.6.0", "2026-12-14 17:00 UTC", "# d")
        z = zipfile.ZipFile(io.BytesIO(b))
        txt = z.read([n for n in z.namelist() if n.endswith("tblastn_results.csv")][0]).decode()
        self.assertIn("has not been run", txt)

    def test_batch_zip_and_summary_carry_tblastn(self):
        import io, zipfile
        w = wake(); w["tBLASTn_Rescued"] = [2, 0]; w["tBLASTn_Checked"] = ["2/2", ""]; w["tBLASTn_Divergent"] = [0, 0]
        res = [{"label": "Ec", "organism": "Escherichia coli", "counts": {"PASS": 3}, "online_ran": True, "notes": [],
                "confirm_status": "yes", "dossier_md": "# d", "table_csv": "x", "json_text": None, "fasta": "",
                "tblastn_csv": "Gene,Call\nrmf,HIT\n", "wake_df": w}]
        zbytes = gnoto_export.build_batch_zip(res, "1.6.0", "2026-12-14 17:00 UTC")
        z = zipfile.ZipFile(io.BytesIO(zbytes))
        self.assertTrue(any(n.endswith("/tblastn_results.csv") for n in z.namelist()))
        summ = z.read([n for n in z.namelist() if n.endswith("00_SUMMARY.md")][0]).decode()
        self.assertIn("| tBLASTn |", summ); self.assertIn("| yes |", summ)
        mat = z.read([n for n in z.namelist() if n.endswith("01_cross_organism_KO_matrix.csv")][0]).decode()
        self.assertIn("tBLASTn +2", mat)


class TestIntegration(unittest.TestCase):
    def test_prior_uses_rescued(self):
        w = wake(); w["tBLASTn_Rescued"] = [2, 0]
        r = w[w["Gene"] == "rmf"].iloc[0]
        self.assertAlmostEqual(gnoto_export._effective_support(r), 100.0)   # 60% + 2/5
        w["tBLASTn_Rescued"] = [1, 0]
        self.assertAlmostEqual(gnoto_export._effective_support(w.iloc[0]), 80.0)

    def test_variable_info_row_skips_checked(self):
        w = wake(); w["tBLASTn_Checked"] = ["2/2", ""]; w["tBLASTn_Control"] = ["ok", ""]; w["tBLASTn_Rescued"] = [0, 0]
        rows = gnoto_verify.verify_wake_table(w, 5)
        self.assertFalse(any(r["Check"] == "Variable KOs need orthogonal confirmation" for r in rows))




class TestSplitOrf162(unittest.TestCase):
    """OPUS 1.6.2: high-identity hits whose best single HSP covers <85% of query are SPLIT_ORF, not rescued HITs."""

    def test_parse_8col_and_classify_split_orf(self):
        # Mimics M. tuberculosis mtg dctA: 100% ID, 100% qcovs across split HSPs, but best HSP covers only 73.7%
        line = "CP003233.1\t2734691\t2735776\t100.0\t100.0\t73.7\t0.0\t650.0\n"
        hits = gc.parse_blast(line)
        self.assertEqual(len(hits), 1)
        self.assertAlmostEqual(hits[0]["qcovhsp"], 73.7)
        call, best = gc.classify_hits(hits)
        self.assertEqual(call, "SPLIT_ORF")
        self.assertEqual(best["sseqid"], "CP003233.1")

    def test_split_orf_not_counted_as_rescued_but_tracked(self):
        ctl = [{"sseqid": "c", "sstart": 1, "send": 1473, "pident": 100.0, "qcov": 100.0, "qcovhsp": 100.0, "evalue": 0.0, "bitscore": 900.0}]
        spl = [{"sseqid": "c", "sstart": 1, "send": 1086, "pident": 100.0, "qcov": 100.0, "qcovhsp": 73.7, "evalue": 0.0, "bitscore": 650.0}]
        df = gc.confirm_variable_kos(wake(), getter=fake_getter, fetch_genome=lambda a: f"/fake/{a}.fna",
                                     blast=lambda q, s: ctl if "000000311" in s else spl)
        self.assertIn("Best_HSP_Cov_%", df.columns)
        out = gc.apply_confirmation(wake(), df)
        r = out[out["Gene"] == "rmf"].iloc[0]
        self.assertEqual(r["tBLASTn_Rescued"], 0)
        self.assertEqual(r["tBLASTn_Split_ORF"], 2)
        vrows = gnoto_verify.verify_confirmation(out)
        self.assertEqual(vrows[0]["Status"], gnoto_verify.WARN)
        self.assertIn("SPLIT_ORF", vrows[0]["Detail"])

    def test_cross_species_override_runs_on_zero_pct_ko(self):
        w = pd.DataFrame([{
            "Substrate_or_Axis": "Ribosome Dormancy", "Gene": "rmf", "KO_ID": "K03812",
            "Example_Locus": "Not found", "Strains": "0/2", "Conservation_%": 0.0,
            "N_Missing": 2, "Missing_Strains": "aba, abb", "N_Loci_Example_Org": 0,
            "Status": "KO not found", "Evidence_Type": "KEGG KO presence",
        }])
        hit = [{"sseqid": "c", "sstart": 1, "send": 210, "pident": 82.0, "qcov": 100.0, "qcovhsp": 100.0, "evalue": 1e-30, "bitscore": 110.0}]
        df = gc.confirm_variable_kos(
            w, scope="all_missing", getter=fake_getter, fetch_genome=lambda a: f"/fake/{a}.fna",
            blast=lambda q, s: hit,
            query_protein_override={"rmf": ("pae:PA3049 (P. aeruginosa)", "MKRQKRDRLERAHQRGYQ", "pae")},
        )
        self.assertEqual(len(df), 3)  # 1 donor control + 2 missing
        self.assertIn("cross-species query", df[df["Role"] == "missing"].iloc[0]["Note"])


if __name__ == "__main__":
    unittest.main()
