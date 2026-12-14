"""Offline tests for opus_confirm (no network, no BLAST+). Run:  python -m unittest discover -s tests -v"""
import os, sys, unittest
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import opus_confirm as oc
import opus_export
import opus_verify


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
        hits = oc.parse_blast("chr1\t100\t250\t72.5\t100\t1e-20\t60.1\nchr2\t5\t40\t30.0\t40\t3.0\t12.0\n")
        self.assertEqual(len(hits), 2)
        call, best = oc.classify_hits(hits)
        self.assertEqual(call, "HIT"); self.assertEqual(best["sseqid"], "chr1")
        self.assertEqual(oc.classify_hits([hits[1]])[0], "WEAK_HIT")
        self.assertEqual(oc.classify_hits([])[0], "NO_HIT")

    def test_bad_lines_ignored(self):
        self.assertEqual(oc.parse_blast("garbage\nchr\tx\ty\t1\t2\t3\t4"), [])

    def test_assembly_accession(self):
        self.assertEqual(oc.pick_assembly_accession("DATA_SOURCE  RefSeq (Assembly: GCF_000005845.2)"), "GCF_000005845.2")
        self.assertIsNone(oc.pick_assembly_accession("no accession here"))

    def test_fasta_parse(self):
        self.assertEqual(oc.parse_fasta_text(">h x\nAAA\nCC\n>h2\nGG\n"), ("h x", "AAACC"))

    def test_select_targets(self):
        self.assertEqual(list(oc.select_targets(wake())["Gene"]), ["rmf"])


class TestConfirmFlow(unittest.TestCase):
    def run_flow(self, blast):
        return oc.confirm_variable_kos(wake(), getter=fake_getter, fetch_genome=lambda acc: f"/fake/{acc}.fna", blast=blast)

    def test_rescue_counted_when_control_ok(self):
        df = self.run_flow(lambda q, s: [{"sseqid": "c", "sstart": 1, "send": 99, "pident": 80.0, "qcov": 100.0,
                                          "evalue": 1e-15, "bitscore": 50.0}])
        self.assertEqual(sorted(df["Role"].unique()), ["control", "missing"])
        out = oc.apply_confirmation(wake(), df)
        r = out[out["Gene"] == "rmf"].iloc[0]
        self.assertEqual(r["tBLASTn_Control"], "ok"); self.assertEqual(r["tBLASTn_Rescued"], 2)
        self.assertEqual(r["tBLASTn_Checked"], "2/2")
        self.assertEqual(r["Strains"], "3/5")            # KEGG numbers untouched
        self.assertEqual(out[out["Gene"] == "hpf"].iloc[0]["tBLASTn_Checked"], "")

    def test_failed_control_blocks_rescue(self):
        df = self.run_flow(lambda q, s: [])
        out = oc.apply_confirmation(wake(), df)
        r = out[out["Gene"] == "rmf"].iloc[0]
        self.assertEqual(r["tBLASTn_Control"], "FAILED"); self.assertEqual(r["tBLASTn_Rescued"], 0)
        self.assertEqual(opus_verify.verify_confirmation(out)[0]["Status"], opus_verify.WARN)

    def test_control_hits_but_missing_do_not(self):
        hit = [{"sseqid": "c", "sstart": 1, "send": 9, "pident": 90.0, "qcov": 100.0, "evalue": 1e-9, "bitscore": 40.0}]
        # control genome is 'eco' -> GCF_000000311.1
        df = self.run_flow(lambda q, s: hit if "000000311" in s else [])
        calls = dict(zip(df["Kegg_Org"], df["Call"]))
        self.assertEqual(calls, {"eco": "HIT", "ecx": "NO_HIT", "ecy": "NO_HIT"})
        out = oc.apply_confirmation(wake(), df)
        self.assertEqual(out[out["Gene"] == "rmf"].iloc[0]["tBLASTn_Rescued"], 0)
        row = opus_verify.verify_confirmation(out)[0]
        self.assertIn("no hidden copies", row["Check"]); self.assertEqual(row["Status"], opus_verify.INFO)

    def test_errors_do_not_raise(self):
        def boom(q, s): raise RuntimeError("blast died")
        df = self.run_flow(boom)
        self.assertTrue((df["Call"] == "ERROR").all())
        out = oc.apply_confirmation(wake(), df)
        self.assertEqual(out[out["Gene"] == "rmf"].iloc[0]["tBLASTn_Rescued"], 0)

    def test_max_genomes_cap_reported(self):
        df = oc.confirm_variable_kos(wake(), getter=fake_getter, fetch_genome=lambda a: "/x", blast=lambda q, s: [], max_genomes=1)
        self.assertIn("NOT_SEARCHED", set(df["Call"]))


class TestIntegration(unittest.TestCase):
    def test_prior_uses_rescued(self):
        w = wake(); w["tBLASTn_Rescued"] = [2, 0]
        r = w[w["Gene"] == "rmf"].iloc[0]
        self.assertAlmostEqual(opus_export._effective_support(r), 100.0)   # 60% + 2/5
        w["tBLASTn_Rescued"] = [1, 0]
        self.assertAlmostEqual(opus_export._effective_support(w.iloc[0]), 80.0)

    def test_variable_info_row_skips_checked(self):
        w = wake(); w["tBLASTn_Checked"] = ["2/2", ""]; w["tBLASTn_Control"] = ["ok", ""]; w["tBLASTn_Rescued"] = [0, 0]
        rows = opus_verify.verify_wake_table(w, 5)
        self.assertFalse(any(r["Check"] == "Variable KOs need orthogonal confirmation" for r in rows))


if __name__ == "__main__":
    unittest.main()
