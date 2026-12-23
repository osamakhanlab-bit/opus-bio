"""Offline tests for the Gnoto 2.0.0 Autonomous Discovery Agent (memory, miner, viral/bacterial cycle, digest)."""
import json
import os
import shutil
import sys
import tempfile
import unittest
from unittest import mock

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import bio_engine as be
import gnoto_agent
import gnoto_export
import gnoto_miner
from gnoto_memory import GnotoMemory, cached_genome_fetcher


def _make_wake_df(org, rows):
    full = []
    for r in rows:
        base = {
            "Organism": org, "Substrate_or_Axis": r["axis"], "Gene": r["gene"], "KO_ID": r["ko"],
            "Example_Locus": r.get("locus", "Not found"), "Locus_Choice_Basis": r.get("basis", "only_locus"),
            "N_Loci_Example_Org": r.get("n_loci", 1), "All_Loci_Example_Org": r.get("all_loci", r.get("locus", "")),
            "Strains": r["strains"], "Conservation_%": r["pct"], "Route_Call": r["call"],
            "Alt_Route": r.get("alt_route", ""), "Alt_Route_Strains": r.get("alt_strains", ""),
            "N_Missing": r.get("n_missing", 0), "Missing_Strains": r.get("missing", ""),
            "tBLASTn_Checked": r.get("tb_chk", ""), "tBLASTn_Rescued": r.get("tb_resc", 0),
            "tBLASTn_Split_ORF": r.get("tb_spl", 0), "tBLASTn_Divergent": r.get("tb_div", 0),
        }
        full.append(base)
    return pd.DataFrame(full)


class TestGnotoMemoryAndMiner(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="gnoto_agent_test_")
        self.db_path = os.path.join(self.tmp, "gnoto_memory.db")
        self.mem = GnotoMemory(self.db_path)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _seed_two_bacteria_and_viruses(self):
        # 1. Acinetobacter baumannii: 3x dctA paralogs, 0% rmf, phage GC mismatch (+11.5%), BacDive discordance
        ab_wake = _make_wake_df("Acinetobacter baumannii", [
            {"axis": "Sodium Fumarate", "gene": "dctA", "ko": "K11103", "locus": "acb:A1S_0935", "basis": "arbitrary",
             "n_loci": 3, "all_loci": "acb:A1S_0935, acb:A1S_2196, acb:A1S_2280", "strains": "21/22", "pct": 95.5,
             "call": "primary_variable", "n_missing": 1, "missing": "abm", "tb_chk": "1/1", "tb_div": 1},
            {"axis": "Sodium Pyruvate", "gene": "aceE", "ko": "K00163", "locus": "acb:A1S_3328", "strains": "22/22",
             "pct": 100.0, "call": "primary_present"},
            {"axis": "Ribosome Dormancy", "gene": "rmf", "ko": "K03812", "locus": "Not found", "strains": "0/22",
             "pct": 0.0, "call": "no_route_found", "n_missing": 22},
        ])
        ab_tb = pd.DataFrame([
            {"Gene": "dctA", "KO_ID": "K11103", "Kegg_Org": "acb", "Assembly": "GCA_000015425.1", "Role": "control",
             "Call": "HIT", "Identity_%": 100.0, "Query_Cov_%": 100.0, "Best_HSP_Cov_%": 100.0, "Evalue": "0.0e+00", "Best_Hit": "x:1-1260", "Note": ""},
            {"Gene": "dctA", "KO_ID": "K11103", "Kegg_Org": "abm", "Assembly": "GCA_000069205.1", "Role": "missing",
             "Call": "DIVERGENT", "Identity_%": 48.5, "Query_Cov_%": 100.0, "Best_HSP_Cov_%": 80.5, "Evalue": "6.6e-102", "Best_Hit": "y:1-1014", "Note": ""},
        ])
        ab_vdf = pd.DataFrame([
            {"Module": "Atlas", "Check": "Assembly", "Status": "PASS", "Detail": "ok"},
            {"Module": "Genotype-Phenotype", "Check": "D-Mannitol: KO route vs BacDive", "Status": "WARN", "Detail": "DISCORDANT"},
        ])
        self.mem.save_bacterial_run(
            organism="Acinetobacter baumannii", gnoto_version=be.GNOTO_VERSION,
            ncbi={"tax_id": "470", "genome_strain": "ATCC 19606", "accession": "GCF_009035845.1", "assembly_level": "Complete",
                  "genome_mb": 4.0, "gc_percent": 39.0, "gene_count": 3832, "lineage": "Bacteria"},
            bacdive={"found": True, "bacdive_id": "8093", "strain_designation": "2208"},
            wake_df=ab_wake, confirm_df=ab_tb,
            phage_scan={"accession": "QB442061.1", "description": "Acinetobacter phage", "length_bp": 59502,
                        "gc_percent": 50.51, "cds_count": 73, "hypothetical_pct": 61.6,
                        "n_specific_flags": 1, "n_generic_flags": 2,
                        "useful": {"lysis_endolysin": ["a"], "tail_fiber_rbp": ["b"], "depolymerase": []},
                        "classification": "Uncertain"},
            verify_df=ab_vdf, closedloop_doc={"gnoto_version": be.GNOTO_VERSION},
        )

        # 2. Mycobacterium tuberculosis: SPLIT_ORF across two genes in same assembly (mtg) + S. aureus pathway swap
        mtb_wake = _make_wake_df("Mycobacterium tuberculosis", [
            {"axis": "Sodium Fumarate", "gene": "dctA", "ko": "K11103", "locus": "mtu:Rv2443", "strains": "27/34",
             "pct": 79.4, "call": "primary_variable", "n_missing": 7, "tb_chk": "7/7", "tb_resc": 4, "tb_spl": 3},
            {"axis": "Ribosome Rescue", "gene": "hflX", "ko": "K03665", "locus": "mtu:Rv2725c", "strains": "33/34",
             "pct": 97.1, "call": "primary_variable", "n_missing": 1, "tb_chk": "1/1", "tb_resc": 0, "tb_spl": 1},
        ])
        mtb_tb = pd.DataFrame([
            {"Gene": "dctA", "KO_ID": "K11103", "Kegg_Org": "mtg", "Assembly": "GCA_000277085.1", "Role": "missing",
             "Call": "SPLIT_ORF", "Identity_%": 100.0, "Query_Cov_%": 100.0, "Best_HSP_Cov_%": 73.7, "Evalue": "0.0", "Best_Hit": "c:1-1086", "Note": ""},
            {"Gene": "hflX", "KO_ID": "K03665", "Kegg_Org": "mtg", "Assembly": "GCA_000277085.1", "Role": "missing",
             "Call": "SPLIT_ORF", "Identity_%": 100.0, "Query_Cov_%": 100.0, "Best_HSP_Cov_%": 82.2, "Evalue": "0.0", "Best_Hit": "c:1-1221", "Note": ""},
        ])
        self.mem.save_bacterial_run(
            organism="Mycobacterium tuberculosis", gnoto_version=be.GNOTO_VERSION,
            ncbi={"tax_id": "1773", "genome_strain": "H37Rv", "accession": "GCF_000195955.2", "assembly_level": "Complete",
                  "genome_mb": 4.41, "gc_percent": 65.5, "gene_count": 4008, "lineage": "Bacteria"},
            bacdive={"found": False}, wake_df=mtb_wake, confirm_df=mtb_tb, phage_scan=None,
            verify_df=pd.DataFrame([{"Module": "Atlas", "Check": "ok", "Status": "PASS", "Detail": "ok"}]),
            closedloop_doc={"gnoto_version": be.GNOTO_VERSION},
        )

        # 3. Staphylococcus aureus: alt-route swap on aceE (pdhA/pdhB) + Pseudomonas aeruginosa donor for rmf
        sa_wake = _make_wake_df("Staphylococcus aureus", [
            {"axis": "Sodium Pyruvate", "gene": "aceE", "ko": "K00163", "locus": "Not found", "strains": "0/53",
             "pct": 0.0, "call": "alt_route_only", "alt_route": "K00161 pdhA + K00162 pdhB", "alt_strains": "53/53"},
        ])
        self.mem.save_bacterial_run(
            organism="Staphylococcus aureus", gnoto_version=be.GNOTO_VERSION,
            ncbi={"tax_id": "1280", "genome_strain": "NCTC 8325", "accession": "GCF_000013425.1", "assembly_level": "Complete",
                  "genome_mb": 2.82, "gc_percent": 33.0, "gene_count": 2872, "lineage": "Bacteria"},
            bacdive={"found": False}, wake_df=sa_wake, confirm_df=None, phage_scan=None,
            verify_df=pd.DataFrame([{"Module": "Atlas", "Check": "ok", "Status": "PASS", "Detail": "ok"}]),
            closedloop_doc={"gnoto_version": be.GNOTO_VERSION},
        )

        pa_wake = _make_wake_df("Pseudomonas aeruginosa", [
            {"axis": "Ribosome Dormancy", "gene": "rmf", "ko": "K03812", "locus": "pae:PA3049", "strains": "22/22",
             "pct": 100.0, "call": "primary_present"},
        ])
        self.mem.save_bacterial_run(
            organism="Pseudomonas aeruginosa", gnoto_version=be.GNOTO_VERSION,
            ncbi={"tax_id": "287", "genome_strain": "PAO1", "accession": "GCF_000006765.1", "assembly_level": "Complete",
                  "genome_mb": 6.26, "gc_percent": 66.6, "gene_count": 5600, "lineage": "Bacteria"},
            bacdive={"found": False}, wake_df=pa_wake, confirm_df=None, phage_scan=None,
            verify_df=pd.DataFrame([{"Module": "Atlas", "Check": "ok", "Status": "PASS", "Detail": "ok"}]),
            closedloop_doc={"gnoto_version": be.GNOTO_VERSION},
        )

        # 4. Two viruses
        self.mem.save_viral_profile({
            "virus_name": "Pseudomonas phage phiKZ", "tax_id": "169683", "accession": "NC_004629.1",
            "description": "Pseudomonas phage phiKZ", "genome_bp": 280334, "gc_percent": 36.8,
            "cds_count": 306, "hypothetical_pct": 74.5, "coding_density_pct": 91.2,
            "lineage": "Viruses", "host_hint": "Pseudomonas aeruginosa",
            "detected_domains": {"rdrp_polymerase": 2, "capsid_structural": 4},
        }, be.GNOTO_VERSION)
        self.mem.save_viral_profile({
            "virus_name": "Dengue virus", "tax_id": "12637", "accession": "NC_001477.1",
            "description": "Dengue virus 1", "genome_bp": 10735, "gc_percent": 46.7,
            "cds_count": 1, "hypothetical_pct": 0.0, "coding_density_pct": 94.8,
            "lineage": "Viruses", "host_hint": "Homo sapiens",
            "detected_domains": {"rdrp_polymerase": 1, "protease": 1, "surface_entry": 1},
        }, be.GNOTO_VERSION)

    def test_persistence_freshness_and_donor_lookup(self):
        self._seed_two_bacteria_and_viruses()
        self.assertFalse(self.mem.is_due("Acinetobacter baumannii", refresh_days=90))
        self.assertTrue(self.mem.is_due("Burkholderia cepacia", refresh_days=90))
        donor = self.mem.find_donor_locus("rmf", exclude_slug="acinetobacter-baumannii")
        self.assertEqual(donor, ("pae:PA3049", "Pseudomonas aeruginosa"))

    def test_miner_detects_all_patterns_and_novelty(self):
        self._seed_two_bacteria_and_viruses()
        fake_oa = lambda url, params=None, expect_json=True: {"meta": {"count": 2}}
        findings, followups = gnoto_miner.mine_all_patterns(self.mem, check_literature=True, openalex_getter=fake_oa)
        cats = {f["category"] for f in findings}
        self.assertIn("PARALOG_EXPANSION", cats)
        self.assertIn("PATHWAY_SWAP", cats)
        self.assertIn("SPLIT_ORF_PSEUDOGENE", cats)
        self.assertIn("INTRASPECIES_GENE_LOSS", cats)
        self.assertIn("CROSS_SPECIES_AUDIT_CANDIDATE", cats)
        self.assertIn("GENOTYPE_PHENOTYPE_DISCORDANCE", cats)
        self.assertIn("PHAGE_HOST_GC_ANOMALY", cats)
        self.assertIn("VIRAL_DARK_MATTER", cats)
        # Artifact critic should spot that mtg has SPLIT_ORF in BOTH dctA and hflX
        split_f = [f for f in findings if f["category"] == "SPLIT_ORF_PSEUDOGENE"]
        self.assertTrue(any("ARTIFACT CHECK" in f["evidence_summary"] for f in split_f))
        # OpenAlex count=2 -> HIGH_NOVELTY_LEAD
        self.assertTrue(all(f["novelty_status"] == "HIGH_NOVELTY_LEAD" for f in findings))
        # Sister comparators recommended for A. baumannii
        self.assertTrue(any("Acinetobacter calcoaceticus" == x["organism"] for x in followups))

        # Export matrix and digest
        mat = gnoto_miner.export_cross_organism_matrix(self.mem, os.path.join(self.tmp, "mat.csv"))
        self.assertFalse(mat.empty)
        self.assertIn("Mycobacterium tuberculosis", mat.columns)
        digest = gnoto_miner.write_discovery_digest(self.mem, findings, followups, os.path.join(self.tmp, "DIGEST.md"))
        self.assertIn("Gnoto 2.0.0 — Autonomous Discovery Digest", digest)
        self.assertIn("HIGH_NOVELTY_LEAD", digest)

    def test_closedloop_json_162_tblastn_warnings(self):
        w = _make_wake_df("Pseudomonas aeruginosa", [
            {"axis": "Ribosome Dormancy", "gene": "rmf", "ko": "K03812", "locus": "pae:PA3049",
             "strains": "13/22", "pct": 59.1, "call": "primary_variable", "tb_chk": "9/9", "tb_resc": 9},
            {"axis": "Sodium Fumarate", "gene": "dctA", "ko": "K11103", "locus": "mtu:Rv2443",
             "strains": "27/34", "pct": 79.4, "call": "primary_variable", "tb_chk": "7/7", "tb_resc": 4, "tb_spl": 3},
        ])
        doc = gnoto_export.build_round({"target_organism": "Test Org", "wake_organism": "Test Org",
                                       "wake_df": w, "wake_total_strains": 22})
        joined = " | ".join(doc["warnings"])
        # rmf was 100% rescued -> stale "may be an annotation/gene-call gap" warning suppressed
        self.assertNotIn("rmf (K03812) present in 13/22", joined)
        # dctA has 3 split ORFs -> explicit split-ORF warning emitted
        self.assertIn("split/truncated ORF", joined)
        self.assertEqual(doc["kegg_profile"][0]["tblastn_rescued"], 9)
        self.assertEqual(doc["kegg_profile"][1]["tblastn_split_orf"], 3)

    def test_agent_cycle_runs_offline_and_respects_freshness(self):
        qpath = os.path.join(self.tmp, "scan_queue.json")
        gnoto_agent.save_queue({
            "refresh_days": 90,
            "email": "test@example.com",
            "items": [
                {"organism": "Escherichia coli", "domain": "bacteria"},
                {"organism": "Dengue virus", "domain": "virus"},
            ],
        }, qpath)

        def fake_bact(org, **kw):
            kw["memory"].save_bacterial_run(
                organism=org, gnoto_version=be.GNOTO_VERSION,
                ncbi={"tax_id": "562", "genome_strain": "K-12", "accession": "GCF_000005845.2", "assembly_level": "Complete",
                      "genome_mb": 4.6, "gc_percent": 50.8, "gene_count": 4300, "lineage": "Bacteria"},
                bacdive={"found": False},
                wake_df=_make_wake_df(org, [{"axis": "Sodium Pyruvate", "gene": "aceE", "ko": "K00163", "locus": "eco:b0114",
                                             "strains": "64/64", "pct": 100.0, "call": "primary_present"}]),
                confirm_df=None, phage_scan=None,
                verify_df=pd.DataFrame([{"Module": "Atlas", "Check": "ok", "Status": "PASS", "Detail": "ok"}]),
                closedloop_doc=None,
            )
            return {"slug": "escherichia-coli", "organism": org, "kegg_genomes": 64, "verify_summary": "PASS: 1"}

        def fake_vir(org, email):
            return {
                "virus_name": org, "tax_id": "12637", "accession": "NC_001477.1", "description": org,
                "genome_bp": 10735, "gc_percent": 46.7, "cds_count": 1, "hypothetical_pct": 0.0,
                "coding_density_pct": 94.8, "lineage": "Viruses", "host_hint": "Homo sapiens",
                "detected_domains": {"rdrp_polymerase": 1},
            }

        with mock.patch.object(gnoto_agent, "scan_bacterial_organism", side_effect=fake_bact), \
             mock.patch.object(gnoto_agent, "scan_viral_organism", side_effect=fake_vir):
            out1 = gnoto_agent.run_agent_cycle(queue_path=qpath, db_path=self.db_path, max_orgs=5)
            self.assertEqual(len(out1["scanned"]), 2)
            self.assertEqual(out1["errors"], [])
            self.assertTrue(os.path.exists(os.path.join(self.tmp, "DISCOVERY_DIGEST.md")))

            # Second run within refresh_days skips both cleanly
            out2 = gnoto_agent.run_agent_cycle(queue_path=qpath, db_path=self.db_path, max_orgs=5)
            self.assertEqual(out2["scanned"], [])
            self.assertEqual(len(out2["skipped_fresh"]), 2)


if __name__ == "__main__":
    unittest.main()
