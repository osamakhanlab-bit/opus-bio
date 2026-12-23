"""Headless Autonomous Discovery Agent for Gnoto v2.0.0 (formerly OPUS 1.6.3) (Bacteria, Phages & Viruses).

Runs completely outside Streamlit (local cron, VM, or GitHub Actions).
  - Polite rate limiting (respects NCBI_API_KEY if set; keeps KEGG <= 2 req/s)
  - Persistent SQLite memory (`data/gnoto_memory.db`) + disk FASTA cache (`data/genome_cache/`)
  - Automatically skips organisms scanned within `refresh_days` unless `--force`
  - Supports cross-species tBLASTn (`--cross-species`) on 0%-KO genes using verified donor proteins in DB
  - Includes a dedicated viral genome profiler (NCBI Taxonomy + GenBank CDS conserved-domain screen)
  - Re-analyzes the ENTIRE knowledge base after every batch and compiles `data/DISCOVERY_DIGEST.md`

Usage:
  python gnoto_agent.py run --max-orgs 4 --check-literature
  python gnoto_agent.py reanalyze --check-literature
  python gnoto_agent.py queue --add "Burkholderia cepacia" --domain bacteria
  python gnoto_agent.py status
"""
from __future__ import annotations

import argparse
import json
import os
import re
import time
from typing import Optional

import pandas as pd
from Bio import Entrez, SeqIO

import bio_engine as be
import gnoto_confirm as gc
import gnoto_export as gx
import gnoto_miner
import gnoto_verify as gv
from gnoto_memory import DEFAULT_CACHE_DIR, DEFAULT_DB_PATH, GnotoMemory, cached_genome_fetcher

DEFAULT_QUEUE_PATH = "scan_queue.json"

VIRAL_DOMAIN_KEYWORDS = {
    "rdrp_polymerase": [r"rna[- ]dependent rna polymerase", r"rdrp", r"dna polymerase", r"polymerase"],
    "helicase": [r"helicase"],
    "protease": [r"protease", r"peptidase", r"proteinase"],
    "capsid_structural": [r"capsid", r"nucleocapsid", r"matrix protein", r"coat protein", r"major head"],
    "surface_entry": [r"spike", r"glycoprotein", r"envelope", r"hemagglutinin", r"neuraminidase", r"tail fiber", r"receptor[- ]binding"],
    "integrase_rt": [r"integrase", r"reverse transcriptase"],
    "lysis_module": [r"endolysin", r"holin", r"spanin", r"lysozyme"],
}


def load_queue(path: str = DEFAULT_QUEUE_PATH) -> dict:
    if not os.path.exists(path):
        return {"refresh_days": 90, "email": os.environ.get("NCBI_EMAIL", "gnoto.agent@example.com"), "items": []}
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def save_queue(q: dict, path: str = DEFAULT_QUEUE_PATH):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(q, fh, indent=2)


def configure_ncbi(email: str):
    Entrez.email = email or os.environ.get("NCBI_EMAIL", "gnoto.agent@example.com")
    api_key = os.environ.get("NCBI_API_KEY", "").strip()
    if api_key:
        Entrez.api_key = api_key


def scan_viral_organism(virus_query: str, email: str) -> dict:
    """Dedicated NCBI viral genome profiler (does NOT use bacterial KEGG/BacDive)."""
    configure_ncbi(email)
    time.sleep(be.REQUEST_DELAY)
    sh = Entrez.esearch(db="taxonomy", term=f"{virus_query}[Scientific Name] OR {virus_query}", retmax=1)
    srec = Entrez.read(sh)
    sh.close()
    tax_id, sci_name, lineage = "N/A", virus_query.strip(), "N/A"
    if srec.get("IdList"):
        tax_id = srec["IdList"][0]
        time.sleep(be.REQUEST_DELAY)
        fh = Entrez.efetch(db="taxonomy", id=tax_id, retmode="xml")
        trec = Entrez.read(fh)
        fh.close()
        if trec:
            sci_name = str(trec[0].get("ScientificName", sci_name))
            lineage = str(trec[0].get("Lineage", "N/A"))

    # Prefer RefSeq complete viral genomes first, then GenBank complete genomes
    ids = []
    for q in (
        f'"{sci_name}"[Organism] AND "complete genome"[Title] AND srcdb_refseq[PROP]',
        f'"{sci_name}"[Organism] AND "complete genome"[Title]',
        f'"{virus_query}"[Title] AND "complete genome"[Title]',
    ):
        time.sleep(be.REQUEST_DELAY)
        nh = Entrez.esearch(db="nucleotide", term=q, retmax=3, sort="relevance")
        nrec = Entrez.read(nh)
        nh.close()
        ids = nrec.get("IdList", [])
        if ids:
            break

    if not ids:
        raise RuntimeError(f"No complete viral genome found in NCBI Nucleotide for '{virus_query}'.")

    time.sleep(be.REQUEST_DELAY)
    gh = Entrez.efetch(db="nucleotide", id=ids[0], rettype="gbwithparts", retmode="text")
    rec = SeqIO.read(gh, "genbank")
    gh.close()

    seq_str = str(rec.seq).upper()
    cds_count, hypo_count, cds_bp = 0, 0, 0
    dom_hits = {k: 0 for k in VIRAL_DOMAIN_KEYWORDS}
    host_hint = ""
    for feat in rec.features:
        if feat.type == "source" and not host_hint:
            host_hint = str((feat.qualifiers.get("host") or [""])[0])
        if feat.type != "CDS":
            continue
        cds_count += 1
        cds_bp += sum(int(p.end) - int(p.start) for p in getattr(feat.location, "parts", [feat.location]))
        prod = feat.qualifiers.get("product", [None])[0]
        if be.classify_annotation(prod) != "named":
            hypo_count += 1
        prod_low = (prod or "").lower()
        for dkey, pats in VIRAL_DOMAIN_KEYWORDS.items():
            if any(re.search(p, prod_low) for p in pats):
                dom_hits[dkey] += 1

    return {
        "virus_name": sci_name,
        "tax_id": tax_id,
        "accession": rec.id,
        "description": rec.description,
        "genome_bp": len(seq_str),
        "gc_percent": be.calc_gc_percent(seq_str),
        "cds_count": cds_count,
        "hypothetical_pct": round(100.0 * hypo_count / max(cds_count, 1), 1),
        "coding_density_pct": round(100.0 * cds_bp / max(len(seq_str), 1), 1),
        "lineage": lineage,
        "host_hint": host_hint,
        "detected_domains": {k: v for k, v in dom_hits.items() if v > 0},
    }


def scan_bacterial_organism(
    raw_org: str,
    *,
    email: str,
    memory: GnotoMemory,
    cache_dir: str = DEFAULT_CACHE_DIR,
    run_online: bool = True,
    run_tblastn: bool = True,
    max_genomes: int = 60,
    cross_species: bool = False,
) -> dict:
    """Headless equivalent of Gnoto v2.0.0's complete search + online verify + cached tBLASTn."""
    configure_ncbi(email)
    org = be.resolve_organism_name(raw_org, email=email)
    ncbi = be.fetch_ncbi_genome_summary(org, email=email)
    bacdive = be.fetch_bacdive_profile(org)
    tot, wake_df, _loci_map = be.run_wake_and_lyse_conservation(org)

    phages_df = be.search_genbank_phages(org, retmax=5, email=email)
    phage_scan = None
    if not phages_df.empty:
        top_acc = str(phages_df.iloc[0]["Accession"])
        try:
            phage_scan = be.scan_phage_genbank(top_acc, email=email)
        except Exception:
            phage_scan = None

    confirm_df = pd.DataFrame()
    if run_tblastn and gc.blast_available() and wake_df is not None and not wake_df.empty:
        fetcher = cached_genome_fetcher(cache_dir)
        overrides = {}
        scope = "variable"
        if cross_species:
            scope = "all_missing"
            for _, r in wake_df[wake_df["Conservation_%"] == 0.0].iterrows():
                gene = str(r["Gene"])
                donor = memory.find_donor_locus(gene, exclude_slug=memory_slug(org))
                if donor:
                    try:
                        hdr, seq = gc.fetch_query_protein(donor[0])
                        overrides[gene] = (f"{donor[0]} ({donor[1]})", seq, donor[0].split(":")[0])
                    except Exception:
                        pass
        confirm_df = gc.confirm_variable_kos(
            wake_df, scope=scope, max_genomes=int(max_genomes),
            fetch_genome=fetcher, query_protein_override=overrides or None,
        )
        if not confirm_df.empty:
            wake_df = gc.apply_confirmation(wake_df, confirm_df)

    state = {
        "target_organism": org, "wake_organism": org,
        "atlas_ncbi": ncbi, "atlas_bacdive": bacdive,
        "wake_df": wake_df, "wake_total_strains": tot,
        "phage_scan": phage_scan,
        "align_pairs": pd.DataFrame(), "align_matrix": pd.DataFrame(),
        "fusion_result": None, "primer_df": pd.DataFrame(), "primer_template": "",
    }
    vdf = gv.run_offline(state)
    if run_online and wake_df is not None and not wake_df.empty:
        try:
            on_df = gv.run_online(wake_df, taxon=str((ncbi or {}).get("tax_id") or ""))
            if not on_df.empty:
                vdf = pd.concat([vdf, on_df], ignore_index=True)
        except Exception:
            pass

    cl_doc = None
    try:
        cl_doc = gx.build_round(state)
    except Exception:
        cl_doc = None

    slug = memory.save_bacterial_run(
        organism=org, gnoto_version=be.GNOTO_VERSION,
        ncbi=ncbi, bacdive=bacdive, wake_df=wake_df,
        confirm_df=confirm_df if not confirm_df.empty else None,
        phage_scan=phage_scan, verify_df=vdf, closedloop_doc=cl_doc,
        query_source="cross_species" if cross_species else "same_species",
    )
    return {"slug": slug, "organism": org, "kegg_genomes": tot, "verify_summary": gv.summarize(vdf)}


def memory_slug(name: str) -> str:
    from gnoto_memory import slugify
    return slugify(name)


def run_agent_cycle(
    *,
    queue_path: str = DEFAULT_QUEUE_PATH,
    db_path: str = DEFAULT_DB_PATH,
    cache_dir: str = DEFAULT_CACHE_DIR,
    max_orgs: int = 4,
    only_organism: Optional[str] = None,
    force: bool = False,
    run_tblastn: bool = True,
    max_genomes: int = 60,
    cross_species: bool = False,
    check_literature: bool = False,
    auto_enqueue_followups: bool = False,
    delay: float = 0.5,
) -> dict:
    """Execute one bounded autonomous discovery cycle and re-analyze the entire DB."""
    be.REQUEST_DELAY = max(float(delay), 0.35)
    memory = GnotoMemory(db_path)
    q = load_queue(queue_path)
    refresh_days = int(q.get("refresh_days", 90))
    email = os.environ.get("NCBI_EMAIL") or q.get("email") or "gnoto.agent@example.com"

    items = q.get("items", [])
    if only_organism:
        items = [{"organism": only_organism, "domain": "bacteria"}]
        force = True

    scanned, skipped, errors = [], [], []
    for item in items:
        if len(scanned) >= int(max_orgs):
            break
        org = item["organism"]
        domain = item.get("domain", "bacteria").lower()
        if not force and not memory.is_due(org, domain=domain, refresh_days=refresh_days):
            skipped.append(org)
            continue

        t0 = time.time()
        try:
            if domain == "virus":
                vp = scan_viral_organism(org, email=email)
                memory.save_viral_profile(vp, gnoto_version=be.GNOTO_VERSION)
                elapsed = time.time() - t0
                memory.log_history(vp["virus_name"], "virus", "OK", elapsed, f"acc={vp['accession']}")
                scanned.append(vp["virus_name"])
            else:
                res = scan_bacterial_organism(
                    org, email=email, memory=memory, cache_dir=cache_dir,
                    run_tblastn=run_tblastn, max_genomes=max_genomes, cross_species=cross_species,
                )
                elapsed = time.time() - t0
                memory.log_history(res["organism"], "bacteria", "OK", elapsed, res["verify_summary"])
                scanned.append(res["organism"])
        except Exception as exc:
            elapsed = time.time() - t0
            msg = f"{type(exc).__name__}: {exc}"
            memory.log_history(org, domain, "ERROR", elapsed, msg)
            errors.append((org, msg))

    # Re-analyze EVERYTHING in gnoto_memory.db across all organisms (zero NCBI/KEGG cost)
    findings, suggested = gnoto_miner.mine_all_patterns(memory, check_literature=check_literature)
    data_dir = os.path.dirname(os.path.abspath(db_path)) or "data"
    gnoto_miner.export_cross_organism_matrix(memory, os.path.join(data_dir, "cross_organism_KO_matrix.csv"))
    gnoto_miner.write_discovery_digest(memory, findings, suggested, os.path.join(data_dir, "DISCOVERY_DIGEST.md"))

    if auto_enqueue_followups and suggested:
        existing_names = {i["organism"].lower() for i in q.get("items", [])}
        added = 0
        for s in suggested:
            if s["organism"].lower() not in existing_names:
                q.setdefault("items", []).append({"organism": s["organism"], "domain": s["domain"], "reason": s["reason"]})
                existing_names.add(s["organism"].lower())
                added += 1
        if added:
            save_queue(q, queue_path)

    return {
        "scanned": scanned,
        "skipped_fresh": skipped,
        "errors": errors,
        "n_findings": len(findings),
        "n_suggested_followups": len(suggested),
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=f"Gnoto {be.GNOTO_VERSION} Autonomous Discovery Agent")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_run = sub.add_parser("run", help="Run a scheduled batch of organism scans and re-analyze all memory")
    p_run.add_argument("--queue", default=DEFAULT_QUEUE_PATH)
    p_run.add_argument("--db", default=DEFAULT_DB_PATH)
    p_run.add_argument("--cache-dir", default=DEFAULT_CACHE_DIR)
    p_run.add_argument("--max-orgs", type=int, default=4)
    p_run.add_argument("--only", default=None, help="Scan a single named organism immediately")
    p_run.add_argument("--force", action="store_true", help="Ignore refresh_days freshness cache")
    p_run.add_argument("--no-tblastn", action="store_true")
    p_run.add_argument("--max-genomes", type=int, default=60)
    p_run.add_argument("--cross-species", action="store_true", help="Run cross-species tBLASTn on 0%-KO genes using DB donors")
    p_run.add_argument("--check-literature", action="store_true", help="Check OpenAlex paper counts for each finding")
    p_run.add_argument("--auto-enqueue", action="store_true", help="Append suggested sister comparators to scan_queue.json")
    p_run.add_argument("--delay", type=float, default=0.5, help="Polite per-request delay in seconds (>=0.35)")

    p_re = sub.add_parser("reanalyze", help="Re-mine all stored organisms at zero NCBI/KEGG API cost")
    p_re.add_argument("--db", default=DEFAULT_DB_PATH)
    p_re.add_argument("--check-literature", action="store_true")

    p_q = sub.add_parser("queue", help="View or append targets to scan_queue.json")
    p_q.add_argument("--queue", default=DEFAULT_QUEUE_PATH)
    p_q.add_argument("--add", default=None, help="Organism or virus name to add")
    p_q.add_argument("--domain", choices=["bacteria", "virus"], default="bacteria")
    p_q.add_argument("--reason", default="manual queue addition")

    p_st = sub.add_parser("status", help="Show database coverage and top open leads")
    p_st.add_argument("--db", default=DEFAULT_DB_PATH)

    args = ap.parse_args(argv)
    if args.cmd == "run":
        out = run_agent_cycle(
            queue_path=args.queue, db_path=args.db, cache_dir=args.cache_dir,
            max_orgs=args.max_orgs, only_organism=args.only, force=args.force,
            run_tblastn=not args.no_tblastn, max_genomes=args.max_genomes,
            cross_species=args.cross_species, check_literature=args.check_literature,
            auto_enqueue_followups=args.auto_enqueue, delay=args.delay,
        )
        print(json.dumps(out, indent=2))
    elif args.cmd == "reanalyze":
        mem = GnotoMemory(args.db)
        findings, suggested = gnoto_miner.mine_all_patterns(mem, check_literature=args.check_literature)
        data_dir = os.path.dirname(os.path.abspath(args.db)) or "data"
        gnoto_miner.export_cross_organism_matrix(mem, os.path.join(data_dir, "cross_organism_KO_matrix.csv"))
        gnoto_miner.write_discovery_digest(mem, findings, suggested, os.path.join(data_dir, "DISCOVERY_DIGEST.md"))
        print(json.dumps({"n_findings": len(findings), "n_suggested_followups": len(suggested)}, indent=2))
    elif args.cmd == "queue":
        q = load_queue(args.queue)
        if args.add:
            q.setdefault("items", []).append({"organism": args.add, "domain": args.domain, "reason": args.reason})
            save_queue(q, args.queue)
            print(f"Added {args.add} ({args.domain}) to {args.queue}")
        else:
            print(json.dumps(q, indent=2))
    elif args.cmd == "status":
        mem = GnotoMemory(args.db)
        print(f"Bacteria stored : {len(mem.load_table('organisms'))}")
        print(f"Viruses stored  : {len(mem.load_table('viral_profiles'))}")
        f = mem.load_table("findings")
        print(f"Open findings   : {len(f)}")
        if not f.empty:
            print(f[["severity", "category", "novelty_status", "title"]].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
