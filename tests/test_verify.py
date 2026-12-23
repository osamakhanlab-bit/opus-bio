"""Offline tests for the 1.3.1 fixes and the verification layer. Run: python -m unittest discover -s tests -v"""
import os, sys, unittest
import pandas as pd
import requests
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import bio_engine as be
import gnoto_verify as gv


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
        rows = pd.DataFrame(gv.verify_fusion(self.fr()))
        self.assertEqual(rows[rows.Status == gv.FAIL].shape[0], 0, rows.to_string())

    def test_old_24aa_leader_is_caught(self):
        sc = be.M13_COAT_SCAFFOLDS[list(be.M13_COAT_SCAFFOLDS)[0]]
        old = sc["signal_seq"]
        try:
            sc["signal_seq"] = old + "A"
            rows = pd.DataFrame(gv.verify_fusion(self.fr()))
            self.assertGreater(rows[rows.Status == gv.FAIL].shape[0], 0)
        finally:
            sc["signal_seq"] = old


class TestWakeTable(unittest.TestCase):
    def test_rmf_missing_list_must_be_complete(self):
        base = {"Gene": "rmf", "Strains": "13/22", "Conservation_%": 59.1, "Example_Locus": "pae:PA3049", "Status": "Variable"}
        good = pd.DataFrame([{**base, "Missing_Strains": ",".join(f"s{i}" for i in range(9))}])
        bad = pd.DataFrame([{**base, "Missing_Strains": "s1, s2, s3, s4, s5"}])  # the 1.3.0 truncation bug
        self.assertEqual(pd.DataFrame(gv.verify_wake_table(good, 22)).query("Status=='FAIL'").shape[0], 0)
        self.assertGreater(pd.DataFrame(gv.verify_wake_table(bad, 22)).query("Status=='FAIL'").shape[0], 0)


class TestPrimers(unittest.TestCase):
    def test_roundtrip_on_designed_primers(self):
        import random
        random.seed(4)
        tpl = "".join(random.choice("ACGT") for _ in range(600))
        df, err = be.design_pcr_primers("t", tpl, 120, 300, 62.0, 3)
        self.assertFalse(err)
        res = pd.DataFrame(gv.verify_primers(df, tpl))
        self.assertEqual(res[res.Status == gv.FAIL].shape[0], 0, res.to_string())

    def test_wrong_template_fails(self):
        tpl = "ACGT" * 150
        df = pd.DataFrame([{"Pair": 1, "Forward_5to3": "GGGGGGGGGGGGGGGGGGGG", "Reverse_5to3": "CCCCCCCCCCCCCCCCCCCC",
                            "Fwd_Tm_C": 60, "Rev_Tm_C": 60, "Amplicon_bp": 100}])
        self.assertGreater(pd.DataFrame(gv.verify_primers(df, tpl)).query("Status=='FAIL'").shape[0], 0)


class TestOnlineWithFakeGetter(unittest.TestCase):
    def test_flags_wrong_ko_and_wrong_product(self):
        wake = pd.DataFrame([{"Gene": "hpf", "KO_ID": "K05808", "Example_Locus": "pae:PA4463"}])
        def getter(url, params=None, expect_json=False, **kw):
            if "kegg" in url:
                return "DEFINITION  (RefSeq) hypothetical\nORTHOLOGY   K99999\nAASEQ\n  102\n"
            return {"results": [{"primaryAccession": "Q9HUX1", "sequence": {"length": 102},
                                 "proteinDescription": {"recommendedName": {"fullName": {"value": "Elongation factor Tu"}}}}]}
        r = gv.run_online(wake, getter)
        self.assertIn(gv.FAIL, set(r.Status))   # KO mismatch
        self.assertIn(gv.WARN, set(r.Status))   # product mismatch

    def test_network_down_gives_skip_not_crash(self):
        wake = pd.DataFrame([{"Gene": "hpf", "KO_ID": "K05808", "Example_Locus": "pae:PA4463"}])
        def getter(*a, **k): raise ConnectionError("down")
        self.assertEqual(set(gv.run_online(wake, getter).Status), {gv.SKIP})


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
        rows = pd.DataFrame(gv.verify_primers(df, tpl))
        self.assertEqual(rows[rows.Status == gv.WARN].shape[0], 0, rows.to_string())
        self.assertEqual(rows[rows.Status == gv.FAIL].shape[0], 0, rows.to_string())


class TestOnlineCrossCheck(unittest.TestCase):
    """run_online with a fake getter: no network, but the real query strings and verdicts."""

    def wake(self, gene="dadX", ko="K01775", locus="pae:PA4930"):
        return pd.DataFrame([{"Gene": gene, "KO_ID": ko, "Example_Locus": locus,
                              "Substrate_or_Axis": "L-Alanine", "Conservation_%": 100.0, "Strains": "22/22"}])

    def fake(self, kegg_name, uniprot_name="catabolic alanine racemase", aa=358):
        calls = []

        def getter(url, params=None, expect_json=False, timeout=30):
            calls.append((url, dict(params or {})))
            if "rest.kegg.jp" in url:
                return f"ENTRY       x CDS\nDEFINITION  {kegg_name}\nORTHOLOGY   K01775 alr\nAASEQ       {aa}\n"
            return {"results": [{"primaryAccession": "P00000", "entryType": "UniProtKB reviewed (Swiss-Prot)",
                                 "proteinDescription": {"recommendedName": {"fullName": {"value": uniprot_name}}},
                                 "sequence": {"length": aa}}]}
        return getter, calls

    def rows(self, df):
        return {r["Check"]: r["Status"] for _, r in df.iterrows()}

    def test_wrong_paralog_fails_on_kegg_name_alone(self):
        getter, _ = self.fake("(RefSeq) biosynthetic alanine racemase", uniprot_name="alanine racemase, biosynthetic")
        df = gv.run_online(self.wake(), getter=getter)
        bad = [r for _, r in df.iterrows() if r["Status"] == gv.FAIL]
        self.assertTrue(any("KEGG product" in r["Check"] for r in bad), df.to_string())
        self.assertIn("different paralog", bad[0]["Detail"])

    def test_correct_paralog_passes(self):
        getter, _ = self.fake("(RefSeq) catabolic alanine racemase DadX")
        df = gv.run_online(self.wake(), getter=getter)
        self.assertNotIn(gv.FAIL, set(df["Status"]))

    def test_uniprot_xref_query_is_quoted(self):
        getter, calls = self.fake("(RefSeq) catabolic alanine racemase DadX")
        gv.run_online(self.wake(), getter=getter, taxon="287")
        q = [c[1].get("query") for c in calls if "uniprot" in c[0]]
        self.assertTrue(q, "no UniProt call made")
        self.assertEqual(q[0], 'xref:"kegg-pae:PA4930"')

    def test_uniprot_error_reports_status_code(self):
        class Resp:
            status_code = 400
            text = "invalid query"
            url = "https://rest.uniprot.org/uniprotkb/search"
            request = None
        err = requests.HTTPError("400 Client Error"); err.response = Resp()

        def getter(url, params=None, expect_json=False, timeout=30):
            if "rest.kegg.jp" in url:
                return "DEFINITION  (RefSeq) catabolic alanine racemase DadX\nORTHOLOGY   K01775 alr\nAASEQ       358\n"
            raise err
        df = gv.run_online(self.wake(), getter=getter)
        detail = " ".join(df[df["Status"] == gv.SKIP]["Detail"])
        self.assertIn("HTTP 400", detail)
        self.assertIn("invalid query", detail)

    def test_uninformative_kegg_name_is_info_not_pass(self):
        getter, _ = self.fake("(RefSeq) hypothetical protein", uniprot_name="hibernation promoting factor", aa=102)
        df = gv.run_online(self.wake(gene="hpf", ko="K05808", locus="pae:PA4463"), getter=getter)
        st = self.rows(df)
        self.assertEqual([v for k, v in st.items() if "KEGG product" in k], [gv.INFO])


class TestParalogColumn(unittest.TestCase):
    def test_multiple_loci_in_one_genome_warns(self):
        df = pd.DataFrame([{"Gene": "dadX", "KO_ID": "K01775", "Example_Locus": "pae:PA4930",
                            "Strains": "22/22", "Conservation_%": 100.0, "Missing_Strains": "",
                            "N_Loci_Example_Org": 2, "All_Loci_Example_Org": "pae:PA4930, pae:PA5303"}])
        out = gv.verify_wake_table(df, 22)
        hit = [r for r in out if "several genes" in r["Check"]]
        self.assertTrue(hit)
        self.assertEqual(hit[0]["Status"], gv.WARN)
        self.assertIn("pae:PA5303", hit[0]["Detail"])

    def test_single_locus_no_warning(self):
        df = pd.DataFrame([{"Gene": "dctA", "KO_ID": "K11103", "Example_Locus": "pae:PA0119",
                            "Strains": "22/22", "Conservation_%": 100.0, "Missing_Strains": "",
                            "N_Loci_Example_Org": 1, "All_Loci_Example_Org": "pae:PA0119"}])
        self.assertFalse([r for r in gv.verify_wake_table(df, 22) if "several genes" in r["Check"]])


class TestLocusPicker(unittest.TestCase):
    """K01775 lists both alanine racemases in one genome; dadX must not resolve to alr."""

    LIST = ("pae:PA4930\talr; biosynthetic alanine racemase\n"
            "pae:PA5302\tdadX; catabolic alanine racemase\n")

    def getter(self, txt=None):
        def g(url, params=None, expect_json=False, timeout=30):
            return self.LIST if txt is None else txt
        return g

    def test_picks_by_symbol(self):
        loc, basis = be.pick_representative_locus(["pae:PA4930", "pae:PA5302"], "dadX", getter=self.getter())
        self.assertEqual((loc, basis), ("pae:PA5302", "symbol"))

    def test_picks_other_paralog_for_alr(self):
        loc, _ = be.pick_representative_locus(["pae:PA4930", "pae:PA5302"], "alr", getter=self.getter())
        self.assertEqual(loc, "pae:PA4930")

    def test_picks_by_definition_when_symbol_absent(self):
        txt = "pae:PA0001\thypothetical protein\npae:PA0002\tribosome modulation factor Rmf\n"
        loc, basis = be.pick_representative_locus(["pae:PA0001", "pae:PA0002"], "rmf", getter=self.getter(txt))
        self.assertEqual((loc, basis), ("pae:PA0002", "definition"))

    def test_single_locus_needs_no_lookup(self):
        def boom(*a, **k):
            raise AssertionError("should not call KEGG for a single locus")
        self.assertEqual(be.pick_representative_locus(["pae:PA0119"], "dctA", getter=boom),
                         ("pae:PA0119", "only_locus"))

    def test_unresolvable_is_flagged_arbitrary(self):
        txt = "pae:PA0001\thypothetical protein\npae:PA0002\thypothetical protein\n"
        loc, basis = be.pick_representative_locus(["pae:PA0001", "pae:PA0002"], "mtlK", getter=self.getter(txt))
        self.assertEqual(basis, "arbitrary")
        df = pd.DataFrame([{"Gene": "mtlK", "KO_ID": "K10111", "Example_Locus": loc, "Strains": "22/22",
                            "Conservation_%": 100.0, "Missing_Strains": "", "N_Loci_Example_Org": 2,
                            "All_Loci_Example_Org": txt, "Locus_Choice_Basis": basis}])
        hit = [r for r in gv.verify_wake_table(df, 22) if "right paralog" in r["Check"]]
        self.assertEqual(hit[0]["Status"], gv.WARN)

    def test_kegg_unreachable_does_not_crash(self):
        def boom(*a, **k):
            raise RuntimeError("network down")
        loc, basis = be.pick_representative_locus(["pae:PA4930", "pae:PA5302"], "dadX", getter=boom)
        self.assertEqual((loc, basis), ("pae:PA4930", "arbitrary"))


class TestParalogWording(unittest.TestCase):
    def row(self, basis):
        return pd.DataFrame([{"Gene": "dadX", "KO_ID": "K01775", "Example_Locus": "pae:PA5302", "Strains": "22/22",
                              "Conservation_%": 100.0, "Missing_Strains": "", "N_Loci_Example_Org": 2,
                              "All_Loci_Example_Org": "pae:PA4930, pae:PA5302", "Locus_Choice_Basis": basis}])

    def test_resolved_by_symbol_is_info_not_warn(self):
        out = gv.verify_wake_table(self.row("symbol"), 22)
        hit = [r for r in out if "Paralogs present" in r["Check"]]
        self.assertEqual(hit[0]["Status"], gv.INFO)
        self.assertIn("used pae:PA5302", hit[0]["Detail"])
        self.assertFalse([r for r in out if r["Check"] == "One KO, several genes in the same genome"])

    def test_arbitrary_still_warns(self):
        out = gv.verify_wake_table(self.row("arbitrary"), 22)
        self.assertEqual([r["Status"] for r in out if r["Check"] == "One KO, several genes in the same genome"], [gv.WARN])



class TestRouteAwareKoTable(unittest.TestCase):
    """'KO absent' must not be reported as 'cannot use the substrate' (S. aureus aceE / mannitol cases)."""

    CODES = {"sau", "sav", "saw"}

    def getter(self, ko_to_orgs):
        def g(url, params=None, expect_json=False, timeout=30):
            ko = url.rsplit("ko:", 1)[1]
            return "\n".join(f"ko:{ko}\t{o}:X{i}" for i, o in enumerate(ko_to_orgs.get(ko, [])))
        return g

    def test_alt_route_found(self):
        r = be.alt_route_presence("aceE", self.CODES, getter=self.getter({"K00161": ["sau", "sav", "saw"], "K00162": ["sau", "sav", "saw"]}))
        self.assertEqual(r["n"], 3)
        self.assertIn("K00161", r["label"])

    def test_two_subunit_route_needs_both(self):
        r = be.alt_route_presence("aceE", self.CODES, getter=self.getter({"K00161": ["sau", "sav", "saw"], "K00162": ["sau"]}))
        self.assertEqual(r["n"], 1)

    def test_gene_without_alt_route_and_unreachable_kegg(self):
        self.assertEqual(be.alt_route_presence("hpf", self.CODES)["n"], 0)
        def boom(*a, **k):
            raise RuntimeError("down")
        self.assertEqual(be.alt_route_presence("aceE", self.CODES, getter=boom)["n"], 0)

    def test_alt_route_ko_ids_are_defined_once_each(self):
        for gene, routes in be.ALT_ROUTES.items():
            self.assertTrue(all(len(r) == 3 and r[0].startswith("K") and len(r[0]) == 6 for r in routes), gene)

    def test_malk_hit_does_not_support_mannitol(self):
        st, det = gv.check_product_name("mtlK", "Maltose/maltodextrin import ATP-binding protein MalK")
        self.assertEqual(st, gv.WARN)
        self.assertIn("MALTOSE", det)
        st2, _ = gv.check_product_name("mtlK", "Probable ATP-binding component of ABC maltose/mannitol transporter")
        self.assertEqual(st2, gv.PASS)

    def test_sigma54_modulation_is_a_known_hpf_name(self):
        st, _ = gv.check_product_name("hpf", "(GenBank) putative sigma(54) modulation protein RpoX")
        self.assertEqual(st, gv.PASS)

    def test_status_wording_helper_rows(self):
        df = pd.DataFrame([
            {"Gene": "aceE", "KO_ID": "K00163", "Strains": "0/3", "Conservation_%": 0.0, "Missing_Strains": "sau, sav, saw",
             "Example_Locus": "Not found", "Route_Call": "alt_route_only", "Alt_Route": "K00161 pdhA", "Alt_Route_Strains": "3/3"},
            {"Gene": "dctA", "KO_ID": "K11103", "Strains": "0/3", "Conservation_%": 0.0, "Missing_Strains": "sau, sav, saw",
             "Example_Locus": "Not found", "Route_Call": "no_route_found", "Alt_Route": "", "Alt_Route_Strains": ""}])
        out = pd.DataFrame(gv.verify_wake_table(df, 3))
        self.assertTrue(out["Check"].str.contains("alternative route").any())
        self.assertTrue(out["Check"].str.contains("No KEGG route found").any())
        self.assertIn("not that the organism cannot use it", " ".join(out["Detail"]))


class TestGenotypePhenotype(unittest.TestCase):
    def table(self, mtl_call, ace_call="primary_present", dad_call="primary_present"):
        def row(axis, gene, call, pct):
            return {"Substrate_or_Axis": axis, "Gene": gene, "Route_Call": call, "Conservation_%": pct}
        return pd.DataFrame([
            row("D-Mannitol", "mtlD", mtl_call, 0.0 if mtl_call in ("no_route_found", "alt_route_only") else 100.0),
            row("Sodium Pyruvate", "aceE", ace_call, 100.0),
            row("L-Alanine", "dadX", "primary_present", 100.0),
            row("L-Alanine", "dadA", dad_call, 0.0 if dad_call == "no_route_found" else 100.0),
        ])

    def run_check(self, df, positives):
        bd = {"found": True, "carbon_substrates_all": positives, "strain_designation": "X"}
        return pd.DataFrame(gv.verify_concordance(df, bd))

    def test_discordant_mannitol_is_flagged(self):
        out = self.run_check(self.table("no_route_found"), ["D-mannitol"])
        row = out[out["Check"].str.contains("Mannitol")].iloc[0]
        self.assertEqual(row["Status"], gv.WARN)
        self.assertIn("DISCORDANT", row["Detail"])

    def test_alt_route_makes_it_concordant(self):
        out = self.run_check(self.table("alt_route_only"), ["D-mannitol"])
        self.assertEqual(out[out["Check"].str.contains("Mannitol")].iloc[0]["Status"], gv.PASS)

    def test_alanine_decided_by_dadA_not_dadX(self):
        out = self.run_check(self.table("primary_present", dad_call="no_route_found"), ["L-alanine"])
        self.assertEqual(out[out["Check"].str.contains("Alanine")].iloc[0]["Status"], gv.WARN)

    def test_unlisted_is_info_not_negative(self):
        out = self.run_check(self.table("no_route_found"), ["D-glucose"])
        self.assertEqual(list(out["Status"]), [gv.INFO])
        self.assertIn("no evidence either way", out.iloc[0]["Detail"])

    def test_no_bacdive_no_rows(self):
        self.assertEqual(gv.verify_concordance(self.table("no_route_found"), None), [])
        self.assertEqual(gv.verify_concordance(self.table("no_route_found"), {"found": True, "carbon_substrates": []}), [])

    def test_old_table_without_route_column_still_works(self):
        df = self.table("primary_present").drop(columns=["Route_Call"])
        out = self.run_check(df, ["pyruvate"])
        self.assertEqual(out.iloc[0]["Status"], gv.PASS)


def _rand_dna(seed, n=400):
    import random
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


class TestDiverseStrainPick(unittest.TestCase):
    A, B, C = _rand_dna(1), _rand_dna(2), _rand_dna(3)

    def recs(self):
        mk = lambda i, s: {"id": i, "seq": s}
        return [mk("k12a", self.A), mk("k12b", self.A), mk("k12c", self.A), mk("o157", self.B), mk("other", self.C)]

    def test_identical_clones_not_picked_together(self):
        pick = be.select_diverse_records(self.recs(), 3)
        ids = [r["id"] for r in pick]
        self.assertEqual(ids[0], "k12a")
        self.assertEqual({"o157", "other"} - set(ids), set())
        self.assertEqual(len(set(r["seq"] for r in pick)), 3)

    def test_distance_bounds(self):
        self.assertEqual(be.kmer_distance(self.A, self.A), 0.0)
        self.assertGreater(be.kmer_distance(self.A, self.B), 0.9)

    def test_spread_sample_covers_the_whole_list(self):
        items = list(range(64))
        s = be.spread_sample(items, 10)
        self.assertEqual(s[0], 0)
        self.assertEqual(s[-1], 63)
        self.assertEqual(len(s), 10)
        self.assertEqual(be.spread_sample([1, 2], 10), [1, 2])

    def test_fetch_diverse_end_to_end_with_fake_kegg(self):
        seqs = {f"eco:{i}": (self.A if i < 6 else self.B if i < 9 else self.C) for i in range(12)}
        orig = be.fetch_kegg_ntseq
        be.fetch_kegg_ntseq = lambda locus: seqs[locus]
        try:
            plain = be.fetch_kegg_ortholog_records(list(seqs), max_count=3)
            div = be.fetch_kegg_ortholog_records(list(seqs), max_count=3, diverse=True)
        finally:
            be.fetch_kegg_ntseq = orig
        self.assertEqual(len({r["seq"] for r in plain}), 1)   # the old behaviour: three clones
        self.assertEqual(len({r["seq"] for r in div}), 3)     # now three different sequences
        self.assertIn("diverse", div[0]["selection"])


class TestAltRouteOnlineCheck(unittest.TestCase):
    def wake(self):
        return pd.DataFrame([{"Gene": "aceE", "KO_ID": "K00163", "Example_Locus": "Not found", "Substrate_or_Axis": "Sodium Pyruvate",
                              "Conservation_%": 0.0, "Strains": "0/3"}])

    def test_wrong_ko_id_is_a_fail(self):
        getter = lambda url, params=None, expect_json=False, timeout=30: "ENTRY K00161\nNAME  something unrelated\n"
        df = gv.run_online(self.wake(), getter=getter)
        self.assertIn(gv.FAIL, set(df["Status"]))

    def test_right_ko_id_passes(self):
        getter = lambda url, params=None, expect_json=False, timeout=30: "ENTRY K00161\nNAME  pyruvate dehydrogenase E1 component subunit alpha\n"
        df = gv.run_online(self.wake(), getter=getter)
        self.assertEqual(set(df["Status"]), {gv.PASS})

    def test_unreachable_is_skip(self):
        def boom(*a, **k):
            raise RuntimeError("down")
        self.assertEqual(set(gv.run_online(self.wake(), getter=boom)["Status"]), {gv.SKIP})
