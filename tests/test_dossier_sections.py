"""Dossier Sections 2b (tBLASTn) and 2c (cross-checks), and the one-click RUN EVERYTHING pipeline.

Two regressions are guarded here:
  1. Section 2b used to be gated out of `dossier.md` when tBLASTn had not run, so a reader saw no
     sign the confirmation step existed and could quote a KEGG absence as gene loss. An un-run step
     must now be stated, not omitted.
  2. The cross-check and the tBLASTn confirmation used to need their own clicks. One click must now
     run search + cross-check + tBLASTn in a single pass.
"""
import os, sys, unittest
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pandas as pd
import app
import gnoto_confirm as gc

RMF_AA = "MKPREFNNAQLSSAYARGYQDGQQQHSNAGQNSHALFNQGFADGFAQAQSQQSAGQAQ"
APP_PY = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "app.py")


def wake(variable=True):
    """KO table shaped like the real P. aeruginosa run (rmf 13/22 with nine 'missing' genomes)."""
    rows = [{"Substrate_or_Axis": "Sodium Fumarate", "Gene": "dctA", "KO_ID": "K11103",
             "Example_Locus": "pae:PA1183", "Strains": "22/22", "Conservation_%": 100.0,
             "N_Missing": 0, "Missing_Strains": "", "Status": "Core in KEGG set",
             "Evidence_Type": "KEGG KO presence"}]
    if variable:
        rows.append({"Substrate_or_Axis": "Ribosome Dormancy", "Gene": "rmf", "KO_ID": "K03812",
                     "Example_Locus": "pae:PA3049", "Strains": "13/22", "Conservation_%": 59.1,
                     "N_Missing": 9, "Missing_Strains": "paeb, paec, paei, paeo, paer",
                     "Status": "Variable (missing in 9/22: paeb, paec, paei, paeo, paer)",
                     "Evidence_Type": "KEGG KO presence"})
    return pd.DataFrame(rows)


def getter(url):
    if "/aaseq" in url:
        return ">pae:PA3049 rmf\n" + RMF_AA + "\n"
    code = url.rsplit(":", 1)[-1]
    return f"ENTRY T0{code}\nDATA_SOURCE RefSeq (Assembly: GCF_{sum(map(ord, code)):09d}.1)\n"


def confirm_df():
    """Drive the real classifier offline so the rendered audit reflects real filter behaviour."""
    hit = [{"sseqid": "contig_1", "sstart": 40100, "send": 40310, "slen": 6200000,
            "pident": 97.1, "qcov": 100.0, "qcovhsp": 100.0, "evalue": 2e-34, "bitscore": 131.0}]
    return gc.confirm_variable_kos(wake(), scope="all_missing", getter=getter,
                                   fetch_genome=lambda a: f"/fake/{a}.fna", blast=lambda q, s: hit)


def render(**state):
    state.setdefault("verify_online_df", None)
    app.st.session_state = state
    return "\n".join(app._dossier_tblastn_section() + app._dossier_crosscheck_section())


class TestSection2bAlwaysPresent(unittest.TestCase):
    def test_not_run_states_itself_and_names_unconfirmed_genes(self):
        md = render(confirm_df=None, wake_df=wake())
        self.assertIn("## 2b.", md)
        self.assertIn("NOT RUN", md)
        self.assertIn("unconfirmed annotation call", md)
        # The reader must see WHICH calls are unconfirmed, without opening anything else.
        self.assertIn("Calls Awaiting tBLASTn Confirmation", md)
        self.assertIn("rmf", md)
        self.assertIn("paeb", md)
        # A core KO is not awaiting anything.
        self.assertNotIn("dctA", md.split("Calls Awaiting tBLASTn Confirmation")[1])

    def test_nothing_to_confirm_is_distinguished_from_not_run(self):
        md = render(confirm_df=None, wake_df=wake(variable=False))
        self.assertIn("NOT APPLICABLE", md)
        self.assertNotIn("NOT RUN", md.split("## 2c.")[0])

    def test_empty_ko_table_still_renders_the_section(self):
        self.assertIn("## 2b.", render(confirm_df=None, wake_df=pd.DataFrame()))

    def test_a_crash_is_reported_as_a_crash_not_as_not_run(self):
        """A failed tBLASTn run left Section 2b claiming the step was never started."""
        md = render(confirm_df=None, wake_df=wake(), confirm_error="takes from 1 to 2 positional arguments but 3 were given")
        self.assertIn("FAILED", md)
        self.assertIn("positional arguments", md)
        self.assertIn("software fault, not a result", md)
        self.assertNotIn("NOT RUN", md.split("## 2c.")[0])


class TestSection2bCarriesTheAudit(unittest.TestCase):
    def setUp(self):
        self.cdf = confirm_df()

    def test_filter_audit_is_inline_not_only_in_the_csv(self):
        md = render(confirm_df=self.cdf, wake_df=gc.apply_confirmation(wake(), self.cdf))
        self.assertIn("Full Filter Audit", md)
        for col in ("Passed_Rescue", "Filter_Status", "Filter_Reason", "Cov_Gap_pp", "Edge_Dist_bp"):
            self.assertIn(col, md, f"{col} missing from inline audit")
        for org in self.cdf[self.cdf["Role"] == "missing"]["Kegg_Org"]:
            self.assertIn(org, md)

    def test_audit_rows_match_the_companion_csv_exactly(self):
        import gnoto_export
        rep = gc.build_filter_report_df(self.cdf)
        csv_rows = gnoto_export.build_tblastn_filter_csv(self.cdf).strip().splitlines()
        self.assertEqual(len(rep), len(csv_rows) - 1, "inline audit and CSV disagree on row count")

    def test_no_duplicate_per_genome_table(self):
        md = render(confirm_df=self.cdf, wake_df=gc.apply_confirmation(wake(), self.cdf))
        self.assertEqual(md.count("| control "), 1, "per-genome rows rendered more than once")

    def test_no_opus_branding_in_the_rendered_dossier(self):
        md = render(confirm_df=self.cdf, wake_df=gc.apply_confirmation(wake(), self.cdf))
        self.assertNotIn("OPUS", md)


class TestSection2cCrossChecks(unittest.TestCase):
    def test_online_crosscheck_absence_is_stated(self):
        md = render(confirm_df=None, wake_df=wake())
        self.assertIn("## 2c.", md)
        self.assertIn("single-source (KEGG only)", md)

    def test_online_crosscheck_rows_are_shown_when_present(self):
        online = pd.DataFrame([
            {"Module": "Online", "Check": "rmf pae:PA3049: KEGG says KO K03812", "Status": "PASS",
             "Detail": "expected K03812"},
            {"Module": "Online", "Check": "mtlK pae:PA2341: KEGG product", "Status": "WARN",
             "Detail": "maltose transporter, not mannitol"},
        ])
        md = render(confirm_df=None, wake_df=wake(), verify_online_df=online)
        self.assertIn("maltose transporter, not mannitol", md)
        self.assertIn("`PASS`: **1**", md)
        self.assertIn("`WARN`: **1**", md)

    def test_cross_species_query_is_flagged_as_a_lead_not_a_confirmation(self):
        w = pd.DataFrame([{
            "Substrate_or_Axis": "Ribosome Dormancy", "Gene": "rmf", "KO_ID": "K03812",
            "Example_Locus": "Not found", "Strains": "0/2", "Conservation_%": 0.0,
            "N_Missing": 2, "Missing_Strains": "aba, abb", "Status": "KO not found",
            "Evidence_Type": "KEGG KO presence",
        }])
        hit = [{"sseqid": "c", "sstart": 1, "send": 210, "slen": 400000, "pident": 82.0,
                "qcov": 100.0, "qcovhsp": 100.0, "evalue": 1e-30, "bitscore": 110.0}]
        cdf = gc.confirm_variable_kos(
            w, scope="all_missing", getter=getter, fetch_genome=lambda a: f"/fake/{a}.fna",
            blast=lambda q, s: hit,
            query_protein_override={"rmf": ("pae:PA3049 (P. aeruginosa)", RMF_AA, "pae")})
        md = render(confirm_df=cdf, wake_df=gc.apply_confirmation(w, cdf))
        self.assertIn("Cross-Species tBLASTn Provenance", md)
        self.assertIn("lead to check by hand", md)

    def test_same_species_query_says_so(self):
        cdf = confirm_df()
        md = render(confirm_df=cdf, wake_df=gc.apply_confirmation(wake(), cdf))
        self.assertIn("same-species KEGG locus", md)


class TestOneClickRunsEverything(unittest.TestCase):
    """Press the real top-bar button with fake databases; cross-check and tBLASTn must both fire."""

    def _patches(self, blast_ok):
        """Patch at the network/BLAST boundary, NOT at run_confirmation_current.

        Stubbing run_confirmation_current hides the progress-callback contract: confirm_variable_kos
        calls progress(msg, i, n) with three positional arguments, and a one-click wired to a
        two-argument callback raised TypeError at runtime while this test still passed. Letting the
        real confirmation run keeps that contract under test.
        """
        from unittest import mock
        import bio_engine as be
        import gnoto_verify
        from tests.test_batch import TestAppBatchFlow
        patches = TestAppBatchFlow().fake_everything()
        online = pd.DataFrame([{"Module": "Online", "Check": "rmf KO", "Status": "PASS", "Detail": "ok"}])
        patches.append(mock.patch.object(gnoto_verify, "run_online", lambda wdf, taxon="": online))
        patches.append(mock.patch.object(gc, "blast_available", lambda: blast_ok))
        if blast_ok:
            hit = [{"sseqid": "contig_1", "sstart": 40100, "send": 40310, "slen": 6200000,
                    "pident": 97.1, "qcov": 100.0, "qcovhsp": 100.0, "evalue": 2e-34, "bitscore": 131.0}]
            # Applied after the harness patches, so this getter wins over its offline stub.
            patches.append(mock.patch.object(be, "safe_get", staticmethod(getter)))
            patches.append(mock.patch.object(gc, "fetch_assembly_fasta", lambda acc, dest: f"/fake/{acc}.fna"))
            patches.append(mock.patch.object(gc, "run_tblastn", lambda q, s, runner=None: hit))
        return patches

    def _click(self, blast_ok):
        from streamlit.testing.v1 import AppTest
        patches = self._patches(blast_ok)
        for p in patches:
            p.start()
        try:
            at = AppTest.from_file(APP_PY, default_timeout=180).run()
            btn = [b for b in at.button if b.label.startswith("RUN EVERYTHING")]
            self.assertTrue(btn, f"one-click button missing; saw {[b.label for b in at.button]}")
            at.text_input[0].set_value("Pseudomonas aeruginosa")
            btn[0].click().run()
            self.assertFalse(at.exception, [e.value for e in at.exception])
            return at
        finally:
            for p in reversed(patches):
                p.stop()

    def test_one_click_runs_crosscheck_and_tblastn(self):
        at = self._click(blast_ok=True)
        # Cross-check ran without its own click.
        self.assertIsNotNone(at.session_state["verify_online_df"])
        # tBLASTn ran without its own click.
        cdf = at.session_state["confirm_df"]
        self.assertIsNotNone(cdf)
        self.assertFalse(cdf.empty)
        summary = at.session_state["last_full_run_summary"]
        self.assertIn("Cross-check:", summary)
        self.assertIn("tBLASTn:", summary)

    def test_one_click_without_blast_still_reports_the_skip(self):
        at = self._click(blast_ok=False)
        self.assertIsNotNone(at.session_state["verify_online_df"])
        self.assertIn("BLAST+", at.session_state["last_full_run_summary"])

    def test_batch_path_does_not_double_run_the_two_stages(self):
        """run_complete_pipeline defaults to False/False so the batch scanner stages them itself."""
        import inspect
        sig = inspect.signature(app.run_complete_pipeline)
        self.assertIs(sig.parameters["with_crosscheck"].default, False)
        self.assertIs(sig.parameters["with_tblastn"].default, False)


if __name__ == "__main__":
    unittest.main()
