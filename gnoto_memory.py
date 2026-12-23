"""Persistent SQLite knowledge base and disk FASTA cache for the Gnoto v2.0.0 Autonomous Discovery Agent.

Stores every bacterial, phage, and viral scan permanently across runs so the discovery agent can:
  - Skip organisms scanned within their freshness window (`refresh_days`)
  - Re-analyze ALL stored organisms against newly scanned taxa at ZERO API cost
  - Reuse downloaded assembly FASTA (.fna) files on disk across tBLASTn & cross-species audits
  - Track compiled research leads and literature novelty counts over time

Zero Streamlit dependency. Uses Python's standard-library sqlite3.
"""
from __future__ import annotations

import datetime
import json
import os
import re
import sqlite3
from typing import Callable, Optional

import pandas as pd

import gnoto_confirm as gc

DEFAULT_DB_PATH = os.path.join("data", "gnoto_memory.db")
DEFAULT_CACHE_DIR = os.path.join("data", "genome_cache")


def slugify(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", (name or "organism").lower()).strip("-")[:60] or "organism"


def utc_iso() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


SCHEMA_SQL = """
PRAGMA foreign_keys = ON;

CREATE TABLE IF NOT EXISTS organisms (
    slug TEXT PRIMARY KEY,
    organism TEXT NOT NULL,
    domain TEXT NOT NULL DEFAULT 'bacteria',
    tax_id TEXT,
    genome_strain TEXT,
    accession TEXT,
    assembly_level TEXT,
    genome_mb REAL,
    gc_percent REAL,
    gene_count INTEGER,
    lineage TEXT,
    bacdive_id TEXT,
    bacdive_strain TEXT,
    strain_match INTEGER,
    kegg_genomes INTEGER DEFAULT 0,
    last_scanned_utc TEXT NOT NULL,
    gnoto_version TEXT,
    fail_count INTEGER DEFAULT 0,
    warn_count INTEGER DEFAULT 0,
    pass_count INTEGER DEFAULT 0,
    discordant_substrates TEXT,
    closedloop_json TEXT
);

CREATE TABLE IF NOT EXISTS ko_profiles (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    organism_slug TEXT NOT NULL,
    scan_utc TEXT NOT NULL,
    substrate_or_axis TEXT NOT NULL,
    gene TEXT NOT NULL,
    ko_id TEXT NOT NULL,
    example_locus TEXT,
    locus_choice_basis TEXT,
    n_loci_example_org INTEGER DEFAULT 1,
    all_loci_example_org TEXT,
    n_present INTEGER DEFAULT 0,
    n_total INTEGER DEFAULT 0,
    conservation_pct REAL DEFAULT 0.0,
    route_call TEXT,
    alt_route TEXT,
    alt_route_pct REAL DEFAULT 0.0,
    tblastn_checked TEXT,
    tblastn_rescued INTEGER DEFAULT 0,
    tblastn_split_orf INTEGER DEFAULT 0,
    tblastn_contig_break INTEGER DEFAULT 0,
    tblastn_divergent INTEGER DEFAULT 0,
    tblastn_bucket TEXT,
    missing_strains TEXT,
    UNIQUE(organism_slug, gene)
);

CREATE TABLE IF NOT EXISTS tblastn_hits (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    organism_slug TEXT NOT NULL,
    scan_utc TEXT NOT NULL,
    gene TEXT NOT NULL,
    ko_id TEXT NOT NULL,
    query_source TEXT DEFAULT 'same_species',
    kegg_org TEXT,
    assembly TEXT,
    role TEXT,
    call TEXT,
    bucket TEXT,
    identity_pct REAL,
    query_cov_pct REAL,
    best_hsp_cov_pct REAL,
    cov_gap_pp REAL,
    query_len_aa INTEGER,
    subject_len_bp INTEGER,
    edge_dist_bp INTEGER,
    evalue TEXT,
    opus_163_call TEXT,
    reclassified_vs_163 INTEGER DEFAULT 0,
    filter_status TEXT,
    filter_reason TEXT,
    best_hit TEXT,
    note TEXT
);

CREATE TABLE IF NOT EXISTS phages (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    organism_slug TEXT NOT NULL,
    scan_utc TEXT NOT NULL,
    phage_id TEXT NOT NULL,
    description TEXT,
    length_bp INTEGER,
    gc_percent REAL,
    host_gc_percent REAL,
    gc_delta REAL,
    cds_count INTEGER,
    hypothetical_pct REAL,
    specific_flags INTEGER DEFAULT 0,
    generic_flags INTEGER DEFAULT 0,
    lysis_count INTEGER DEFAULT 0,
    tail_rbp_count INTEGER DEFAULT 0,
    depolymerase_count INTEGER DEFAULT 0,
    classification TEXT,
    UNIQUE(organism_slug, phage_id)
);

CREATE TABLE IF NOT EXISTS viral_profiles (
    slug TEXT PRIMARY KEY,
    virus_name TEXT NOT NULL,
    tax_id TEXT,
    accession TEXT,
    description TEXT,
    genome_bp INTEGER,
    gc_percent REAL,
    cds_count INTEGER,
    hypothetical_pct REAL,
    coding_density_pct REAL,
    lineage TEXT,
    host_hint TEXT,
    detected_domains_json TEXT,
    last_scanned_utc TEXT NOT NULL,
    gnoto_version TEXT
);

CREATE TABLE IF NOT EXISTS findings (
    finding_id TEXT PRIMARY KEY,
    created_utc TEXT NOT NULL,
    updated_utc TEXT NOT NULL,
    category TEXT NOT NULL,
    severity TEXT NOT NULL,
    organisms_json TEXT NOT NULL,
    gene_or_feature TEXT,
    title TEXT NOT NULL,
    evidence_summary TEXT NOT NULL,
    novelty_papers_count INTEGER,
    novelty_status TEXT DEFAULT 'UNCHECKED',
    proposed_followup TEXT,
    status TEXT DEFAULT 'OPEN'
);

CREATE TABLE IF NOT EXISTS scan_history (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    run_utc TEXT NOT NULL,
    organism TEXT NOT NULL,
    domain TEXT NOT NULL,
    status TEXT NOT NULL,
    elapsed_sec REAL,
    note TEXT
);
"""


class GnotoMemory:
    """Thin SQLite persistence layer for Gnoto autonomous discovery runs."""

    def __init__(self, db_path: str = DEFAULT_DB_PATH):
        self.db_path = db_path
        parent = os.path.dirname(os.path.abspath(db_path))
        if parent:
            os.makedirs(parent, exist_ok=True)
        self._init_db()

    def _connect(self) -> sqlite3.Connection:
        conn = sqlite3.connect(self.db_path)
        conn.row_factory = sqlite3.Row
        return conn

    def _init_db(self):
        with self._connect() as conn:
            conn.executescript(SCHEMA_SQL)

    def last_scanned(self, organism: str, domain: str = "bacteria") -> Optional[datetime.datetime]:
        slug = slugify(organism)
        table = "viral_profiles" if domain == "virus" else "organisms"
        with self._connect() as conn:
            row = conn.execute(f"SELECT last_scanned_utc FROM {table} WHERE slug = ?", (slug,)).fetchone()
        if not row or not row["last_scanned_utc"]:
            return None
        try:
            return datetime.datetime.strptime(row["last_scanned_utc"], "%Y-%m-%dT%H:%M:%SZ").replace(
                tzinfo=datetime.timezone.utc
            )
        except ValueError:
            return None

    def is_due(self, organism: str, domain: str = "bacteria", refresh_days: int = 90) -> bool:
        ts = self.last_scanned(organism, domain=domain)
        if ts is None:
            return True
        age_days = (datetime.datetime.now(datetime.timezone.utc) - ts).total_seconds() / 86400.0
        return age_days >= float(refresh_days)

    def save_bacterial_run(
        self,
        *,
        organism: str,
        gnoto_version: str,
        ncbi: Optional[dict],
        bacdive: Optional[dict],
        wake_df: pd.DataFrame,
        confirm_df: Optional[pd.DataFrame],
        phage_scan: Optional[dict],
        verify_df: pd.DataFrame,
        closedloop_doc: Optional[dict],
        query_source: str = "same_species",
    ) -> str:
        slug = slugify(organism)
        now = utc_iso()
        counts = verify_df["Status"].value_counts().to_dict() if verify_df is not None and not verify_df.empty else {}
        discordant = []
        if verify_df is not None and not verify_df.empty:
            disc_rows = verify_df[
                (verify_df["Module"] == "Genotype-Phenotype") & (verify_df["Status"] == "WARN")
            ]
            discordant = [str(r["Check"]) for _, r in disc_rows.iterrows()]

        strain_match = None
        if ncbi and bacdive and bacdive.get("found"):
            from bio_engine import check_strain_match
            ok, _ = check_strain_match(ncbi.get("genome_strain", ""), bacdive.get("strain_designation", ""))
            strain_match = 1 if ok else 0

        n_kegg = 0
        if wake_df is not None and not wake_df.empty:
            try:
                n_kegg = int(str(wake_df.iloc[0]["Strains"]).split("/")[1])
            except Exception:
                n_kegg = 0

        with self._connect() as conn:
            conn.execute(
                """
                INSERT INTO organisms (
                    slug, organism, domain, tax_id, genome_strain, accession, assembly_level,
                    genome_mb, gc_percent, gene_count, lineage, bacdive_id, bacdive_strain,
                    strain_match, kegg_genomes, last_scanned_utc, gnoto_version,
                    fail_count, warn_count, pass_count, discordant_substrates, closedloop_json
                ) VALUES (?, ?, 'bacteria', ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                ON CONFLICT(slug) DO UPDATE SET
                    organism=excluded.organism, tax_id=excluded.tax_id, genome_strain=excluded.genome_strain,
                    accession=excluded.accession, assembly_level=excluded.assembly_level,
                    genome_mb=excluded.genome_mb, gc_percent=excluded.gc_percent, gene_count=excluded.gene_count,
                    lineage=excluded.lineage, bacdive_id=excluded.bacdive_id, bacdive_strain=excluded.bacdive_strain,
                    strain_match=excluded.strain_match, kegg_genomes=excluded.kegg_genomes,
                    last_scanned_utc=excluded.last_scanned_utc, gnoto_version=excluded.gnoto_version,
                    fail_count=excluded.fail_count, warn_count=excluded.warn_count, pass_count=excluded.pass_count,
                    discordant_substrates=excluded.discordant_substrates, closedloop_json=excluded.closedloop_json
                """,
                (
                    slug, organism,
                    str((ncbi or {}).get("tax_id", "")),
                    str((ncbi or {}).get("genome_strain", "")),
                    str((ncbi or {}).get("accession", "")),
                    str((ncbi or {}).get("assembly_level", "")),
                    (ncbi or {}).get("genome_mb"),
                    (ncbi or {}).get("gc_percent"),
                    (ncbi or {}).get("gene_count"),
                    str((ncbi or {}).get("lineage", "")),
                    str((bacdive or {}).get("bacdive_id", "")) if (bacdive and bacdive.get("found")) else None,
                    str((bacdive or {}).get("strain_designation", "")) if (bacdive and bacdive.get("found")) else None,
                    strain_match, n_kegg, now, gnoto_version,
                    int(counts.get("FAIL", 0)), int(counts.get("WARN", 0)), int(counts.get("PASS", 0)),
                    "; ".join(discordant),
                    json.dumps(closedloop_doc) if closedloop_doc else None,
                ),
            )

            if wake_df is not None and not wake_df.empty:
                for _, r in wake_df.iterrows():
                    strains = str(r.get("Strains", "0/0"))
                    n_pres, n_tot = (int(x) for x in strains.split("/")) if "/" in strains else (0, 0)
                    alt_str = str(r.get("Alt_Route_Strains", "") or "")
                    alt_pct = 0.0
                    if "/" in alt_str:
                        a, b = alt_str.split("/")
                        if a.isdigit() and b.isdigit() and int(b) > 0:
                            alt_pct = round(100.0 * int(a) / int(b), 1)
                    conn.execute(
                        """
                        INSERT INTO ko_profiles (
                            organism_slug, scan_utc, substrate_or_axis, gene, ko_id, example_locus,
                            locus_choice_basis, n_loci_example_org, all_loci_example_org,
                            n_present, n_total, conservation_pct, route_call, alt_route, alt_route_pct,
                            tblastn_checked, tblastn_rescued, tblastn_split_orf, tblastn_contig_break, tblastn_divergent, tblastn_bucket, missing_strains
                        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                        ON CONFLICT(organism_slug, gene) DO UPDATE SET
                            scan_utc=excluded.scan_utc, example_locus=excluded.example_locus,
                            locus_choice_basis=excluded.locus_choice_basis,
                            n_loci_example_org=excluded.n_loci_example_org,
                            all_loci_example_org=excluded.all_loci_example_org,
                            n_present=excluded.n_present, n_total=excluded.n_total,
                            conservation_pct=excluded.conservation_pct, route_call=excluded.route_call,
                            alt_route=excluded.alt_route, alt_route_pct=excluded.alt_route_pct,
                            tblastn_checked=excluded.tblastn_checked, tblastn_rescued=excluded.tblastn_rescued,
                            tblastn_split_orf=excluded.tblastn_split_orf,
                            tblastn_contig_break=excluded.tblastn_contig_break,
                            tblastn_divergent=excluded.tblastn_divergent,
                            tblastn_bucket=excluded.tblastn_bucket,
                            missing_strains=excluded.missing_strains
                        """,
                        (
                            slug, now, str(r["Substrate_or_Axis"]), str(r["Gene"]), str(r["KO_ID"]),
                            str(r.get("Example_Locus", "")), str(r.get("Locus_Choice_Basis", "")),
                            int(r.get("N_Loci_Example_Org", 1) or 1), str(r.get("All_Loci_Example_Org", "")),
                            n_pres, n_tot, float(r.get("Conservation_%", 0.0)),
                            str(r.get("Route_Call", "")), str(r.get("Alt_Route", "")), alt_pct,
                            str(r.get("tBLASTn_Checked", "") or ""),
                            int(r.get("tBLASTn_Rescued", 0) or 0),
                            int(r.get("tBLASTn_Split_ORF", 0) or 0),
                            int(r.get("tBLASTn_Contig_Break", 0) or 0),
                            int(r.get("tBLASTn_Divergent", 0) or 0),
                            str(r.get("tBLASTn_Bucket", "") or ""),
                            str(r.get("Missing_Strains", "")),
                        ),
                    )

            if confirm_df is not None and not confirm_df.empty:
                conn.execute("DELETE FROM tblastn_hits WHERE organism_slug = ? AND query_source = ?", (slug, query_source))
                for _, r in confirm_df.iterrows():
                    conn.execute(
                        """
                        INSERT INTO tblastn_hits (
                            organism_slug, scan_utc, gene, ko_id, query_source, kegg_org, assembly, role, call,
                            bucket, identity_pct, query_cov_pct, best_hsp_cov_pct, cov_gap_pp,
                            query_len_aa, subject_len_bp, edge_dist_bp, evalue,
                            opus_163_call, reclassified_vs_163, filter_status, filter_reason, best_hit, note
                        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                        """,
                        (
                            slug, now, str(r["Gene"]), str(r["KO_ID"]), query_source,
                            str(r.get("Kegg_Org", "")), str(r.get("Assembly", "")),
                            str(r.get("Role", "")), str(r.get("Call", "")),
                            str(r.get("Bucket", r.get("Call", ""))),
                            None if pd.isna(r.get("Identity_%")) else float(r["Identity_%"]),
                            None if pd.isna(r.get("Query_Cov_%")) else float(r["Query_Cov_%"]),
                            None if pd.isna(r.get("Best_HSP_Cov_%")) else float(r["Best_HSP_Cov_%"]),
                            None if pd.isna(r.get("Cov_Gap_pp")) else float(r["Cov_Gap_pp"]),
                            None if pd.isna(r.get("Query_Len_aa")) else int(r["Query_Len_aa"]),
                            None if pd.isna(r.get("Subject_Len_bp")) else int(r["Subject_Len_bp"]),
                            None if pd.isna(r.get("Edge_Dist_bp")) else int(r["Edge_Dist_bp"]),
                            str(r.get("Evalue", "")),
                            str(r.get("Legacy_Call", r.get("OPUS_163_Call", r.get("Call", "")))),
                            1 if bool(r.get("Reclassified_vs_Legacy", r.get("Reclassified_vs_163", False))) else 0,
                            str(r.get("Filter_Status", "")),
                            str(r.get("Filter_Reason", "")),
                            str(r.get("Best_Hit", "")), str(r.get("Note", "") or ""),
                        ),
                    )

            if phage_scan:
                host_gc = (ncbi or {}).get("gc_percent")
                ph_gc = phage_scan.get("gc_percent")
                gc_delta = round(float(ph_gc) - float(host_gc), 2) if (host_gc is not None and ph_gc is not None) else None
                u = phage_scan.get("useful", {})
                conn.execute(
                    """
                    INSERT INTO phages (
                        organism_slug, scan_utc, phage_id, description, length_bp, gc_percent,
                        host_gc_percent, gc_delta, cds_count, hypothetical_pct,
                        specific_flags, generic_flags, lysis_count, tail_rbp_count, depolymerase_count, classification
                    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                    ON CONFLICT(organism_slug, phage_id) DO UPDATE SET
                        scan_utc=excluded.scan_utc, length_bp=excluded.length_bp, gc_percent=excluded.gc_percent,
                        host_gc_percent=excluded.host_gc_percent, gc_delta=excluded.gc_delta,
                        cds_count=excluded.cds_count, hypothetical_pct=excluded.hypothetical_pct,
                        specific_flags=excluded.specific_flags, generic_flags=excluded.generic_flags,
                        lysis_count=excluded.lysis_count, tail_rbp_count=excluded.tail_rbp_count,
                        depolymerase_count=excluded.depolymerase_count, classification=excluded.classification
                    """,
                    (
                        slug, now, str(phage_scan["accession"]), str(phage_scan.get("description", "")),
                        int(phage_scan.get("length_bp", 0)), ph_gc, host_gc, gc_delta,
                        int(phage_scan.get("cds_count", 0)), float(phage_scan.get("hypothetical_pct", 0.0)),
                        int(phage_scan.get("n_specific_flags", 0)), int(phage_scan.get("n_generic_flags", 0)),
                        len(u.get("lysis_endolysin", [])), len(u.get("tail_fiber_rbp", [])),
                        len(u.get("depolymerase", [])), str(phage_scan.get("classification", "")),
                    ),
                )
        return slug

    def save_viral_profile(self, profile: dict, gnoto_version: str) -> str:
        slug = slugify(profile["virus_name"])
        now = utc_iso()
        with self._connect() as conn:
            conn.execute(
                """
                INSERT INTO viral_profiles (
                    slug, virus_name, tax_id, accession, description, genome_bp, gc_percent,
                    cds_count, hypothetical_pct, coding_density_pct, lineage, host_hint,
                    detected_domains_json, last_scanned_utc, gnoto_version
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                ON CONFLICT(slug) DO UPDATE SET
                    virus_name=excluded.virus_name, tax_id=excluded.tax_id, accession=excluded.accession,
                    description=excluded.description, genome_bp=excluded.genome_bp, gc_percent=excluded.gc_percent,
                    cds_count=excluded.cds_count, hypothetical_pct=excluded.hypothetical_pct,
                    coding_density_pct=excluded.coding_density_pct, lineage=excluded.lineage,
                    host_hint=excluded.host_hint, detected_domains_json=excluded.detected_domains_json,
                    last_scanned_utc=excluded.last_scanned_utc, gnoto_version=excluded.gnoto_version
                """,
                (
                    slug, profile["virus_name"], str(profile.get("tax_id", "")),
                    str(profile.get("accession", "")), str(profile.get("description", "")),
                    int(profile.get("genome_bp", 0)), profile.get("gc_percent"),
                    int(profile.get("cds_count", 0)), profile.get("hypothetical_pct"),
                    profile.get("coding_density_pct"), str(profile.get("lineage", "")),
                    str(profile.get("host_hint", "")),
                    json.dumps(profile.get("detected_domains", {})), now, gnoto_version,
                ),
            )
        return slug

    def upsert_findings(self, findings: list[dict]):
        now = utc_iso()
        with self._connect() as conn:
            for f in findings:
                conn.execute(
                    """
                    INSERT INTO findings (
                        finding_id, created_utc, updated_utc, category, severity, organisms_json,
                        gene_or_feature, title, evidence_summary, novelty_papers_count,
                        novelty_status, proposed_followup, status
                    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 'OPEN')
                    ON CONFLICT(finding_id) DO UPDATE SET
                        updated_utc=excluded.updated_utc, severity=excluded.severity,
                        organisms_json=excluded.organisms_json, title=excluded.title,
                        evidence_summary=excluded.evidence_summary,
                        novelty_papers_count=COALESCE(excluded.novelty_papers_count, findings.novelty_papers_count),
                        novelty_status=CASE WHEN excluded.novelty_status != 'UNCHECKED' THEN excluded.novelty_status ELSE findings.novelty_status END,
                        proposed_followup=excluded.proposed_followup
                    """,
                    (
                        f["finding_id"], now, now, f["category"], f["severity"],
                        json.dumps(f.get("organisms", [])), f.get("gene_or_feature", ""),
                        f["title"], f["evidence_summary"], f.get("novelty_papers_count"),
                        f.get("novelty_status", "UNCHECKED"), f.get("proposed_followup", ""),
                    ),
                )

    def log_history(self, organism: str, domain: str, status: str, elapsed_sec: float, note: str = ""):
        with self._connect() as conn:
            conn.execute(
                "INSERT INTO scan_history (run_utc, organism, domain, status, elapsed_sec, note) VALUES (?, ?, ?, ?, ?, ?)",
                (utc_iso(), organism, domain, status, round(float(elapsed_sec), 2), note[:400]),
            )

    def load_table(self, table: str) -> pd.DataFrame:
        allowed = {"organisms", "ko_profiles", "tblastn_hits", "phages", "viral_profiles", "findings", "scan_history"}
        if table not in allowed:
            raise ValueError(f"Unknown table: {table}")
        with self._connect() as conn:
            return pd.read_sql_query(f"SELECT * FROM {table}", conn)

    def find_donor_locus(self, gene: str, exclude_slug: str = "") -> Optional[tuple[str, str]]:
        """Find a verified 100%-conserved KEGG locus for `gene` in another stored organism (for cross-species tBLASTn)."""
        with self._connect() as conn:
            row = conn.execute(
                """
                SELECT k.example_locus, o.organism
                FROM ko_profiles k
                JOIN organisms o ON o.slug = k.organism_slug
                WHERE k.gene = ? AND k.organism_slug != ?
                  AND k.example_locus LIKE '%:%'
                  AND k.conservation_pct >= 95.0
                  AND o.fail_count = 0
                ORDER BY k.conservation_pct DESC, k.n_total DESC
                LIMIT 1
                """,
                (gene, exclude_slug),
            ).fetchone()
        return (row["example_locus"], row["organism"]) if row else None


def cached_genome_fetcher(cache_dir: str = DEFAULT_CACHE_DIR) -> Callable[[str], str]:
    """Return a `fetch_genome(acc)` callback for `gnoto_confirm.confirm_variable_kos()` that caches
    every downloaded assembly FASTA permanently on disk so reruns never re-download the same genome."""
    os.makedirs(cache_dir, exist_ok=True)

    def _fetch(acc: str) -> str:
        return gc.fetch_assembly_fasta(acc, cache_dir)

    return _fetch
