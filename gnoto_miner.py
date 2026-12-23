"""Cross-organism pattern miner, artifact critic, and literature novelty checker for Gnoto v2.0.0 (formerly OPUS 1.6.3).

Reads the persistent SQLite knowledge base (`gnoto_memory.db`) and re-analyzes ALL scanned bacteria,
phages, and viruses together at ZERO NCBI/KEGG/BacDive API cost. Flags candidate research leads,
filters known artifacts, optionally checks literature saturation via the free OpenAlex API,
compiles `DISCOVERY_DIGEST.md`, and recommends follow-up organisms/reruns for `scan_queue.json`.
"""
from __future__ import annotations

import hashlib
import json
import os
import time
from typing import Callable, Optional

import pandas as pd
import requests

import bio_engine as be
from gnoto_memory import GnotoMemory, utc_iso

# Curated sister-species comparators suggested automatically when an organism shows a standout anomaly
SISTER_COMPARATORS = {
    "Pseudomonas aeruginosa": ["Pseudomonas putida", "Pseudomonas fluorescens"],
    "Acinetobacter baumannii": ["Acinetobacter calcoaceticus", "Acinetobacter nosocomialis"],
    "Escherichia coli": ["Salmonella enterica", "Shigella flexneri"],
    "Klebsiella pneumoniae": ["Klebsiella oxytoca", "Enterobacter cloacae"],
    "Staphylococcus aureus": ["Staphylococcus epidermidis", "Bacillus subtilis"],
    "Mycobacterium tuberculosis": ["Mycobacterium smegmatis", "Mycobacterium bovis"],
}


def _fid(category: str, key: str) -> str:
    return f"{category[:12].lower()}_{hashlib.sha1(f'{category}:{key}'.encode()).hexdigest()[:10]}"


def check_openalex_novelty(query_terms: str, getter: Optional[Callable] = None) -> tuple[Optional[int], str]:
    """Query the free OpenAlex REST API (no key required) for publication volume on a candidate lead.
    Returns (paper_count_or_None, status_label)."""
    url = "https://api.openalex.org/works"
    params = {"search": query_terms, "per-page": 1}
    try:
        if getter:
            data = getter(url, params=params, expect_json=True)
        else:
            time.sleep(0.25)
            r = requests.get(url, params=params, headers={"User-Agent": f"Gnoto-Miner/{be.GNOTO_VERSION}"}, timeout=20)
            r.raise_for_status()
            data = r.json()
        cnt = int((data.get("meta") or {}).get("count", 0))
        if cnt < 5:
            return cnt, "HIGH_NOVELTY_LEAD"
        if cnt <= 25:
            return cnt, "EMERGING_TOPIC"
        return cnt, "WELL_STUDIED"
    except Exception:
        return None, "UNCHECKED"


def mine_all_patterns(
    memory: GnotoMemory,
    *,
    check_literature: bool = False,
    openalex_getter: Optional[Callable] = None,
) -> tuple[list[dict], list[dict]]:
    """Re-analyze the entire persistent database and return (findings, suggested_queue_items).
    Quarantines any organism with `fail_count > 0` so corrupted scans never create false leads."""
    orgs_df = memory.load_table("organisms")
    ko_df = memory.load_table("ko_profiles")
    tb_df = memory.load_table("tblastn_hits")
    ph_df = memory.load_table("phages")
    vir_df = memory.load_table("viral_profiles")

    findings: list[dict] = []
    followup_queue: list[dict] = []

    clean_orgs = orgs_df[orgs_df["fail_count"].fillna(0) == 0].copy() if not orgs_df.empty else pd.DataFrame()
    clean_slugs = set(clean_orgs["slug"]) if not clean_orgs.empty else set()
    slug_to_name = dict(zip(clean_orgs["slug"], clean_orgs["organism"])) if not clean_orgs.empty else {}

    if not ko_df.empty and clean_slugs:
        ko_clean = ko_df[ko_df["organism_slug"].isin(clean_slugs)].copy()

        # 1. Paralog copy-number expansion (>=2 loci for one KO in the same genome)
        par = ko_clean[ko_clean["n_loci_example_org"].fillna(1).astype(int) >= 2]
        for _, r in par.iterrows():
            org = slug_to_name.get(r["organism_slug"], r["organism_slug"])
            n_loc = int(r["n_loci_example_org"])
            sev = "HIGH" if n_loc >= 3 else "MEDIUM"
            findings.append({
                "finding_id": _fid("paralog", f"{org}:{r['gene']}"),
                "category": "PARALOG_EXPANSION",
                "severity": sev,
                "organisms": [org],
                "gene_or_feature": str(r["gene"]),
                "title": f"{org}: {n_loc}x paralog expansion of {r['gene']} ({r['ko_id']})",
                "evidence_summary": (
                    f"{n_loc} loci share {r['ko_id']} in the example genome ({r['all_loci_example_org']}); "
                    f"choice basis='{r['locus_choice_basis']}'. Multi-copy redundancy can buffer substrate uptake/catabolism "
                    "or confound single-gene knockouts."
                ),
                "proposed_followup": f"Compare {r['gene']} copy number across sister species and check transcriptional regulation.",
                "lit_query": f'"{org}" "{r["gene"]}" paralog OR redundancy',
            })

        # 2. Cross-organism metabolic pathway swaps (primary vs alt_route_only)
        for gene, grp in ko_clean.groupby("gene"):
            prim_orgs = [slug_to_name[s] for s in grp[grp["route_call"].isin(["primary_present", "primary_variable"])]["organism_slug"]]
            alt_orgs = [slug_to_name[s] for s in grp[grp["route_call"] == "alt_route_only"]["organism_slug"]]
            if prim_orgs and alt_orgs:
                alt_label = grp[grp["route_call"] == "alt_route_only"]["alt_route"].iloc[0]
                findings.append({
                    "finding_id": _fid("route_swap", f"{gene}"),
                    "category": "PATHWAY_SWAP",
                    "severity": "HIGH",
                    "organisms": prim_orgs + alt_orgs,
                    "gene_or_feature": str(gene),
                    "title": f"Cross-pathogen pathway dichotomy on {gene}: primary route vs {alt_label}",
                    "evidence_summary": (
                        f"Primary KO ({grp['ko_id'].iloc[0]}) present in {', '.join(prim_orgs)}; "
                        f"swapped to alternative route ({alt_label}) in {', '.join(alt_orgs)}. "
                        "A naive single-KO screen would misclassify alt-route pathogens as substrate-negative."
                    ),
                    "proposed_followup": "Test whether alternative-route uptake kinetics alter persister awakening speed or dose-response.",
                    "lit_query": f'"{gene}" "{alt_label.split()[0]}" persister OR dormancy',
                })

        # 3. MalK / orphan transporter trap (mtlK present while mtlD primary is 0%)
        for slug, grp in ko_clean.groupby("organism_slug"):
            gmap = grp.set_index("gene")
            if "mtlK" in gmap.index and "mtlD" in gmap.index:
                if float(gmap.loc["mtlK", "conservation_pct"]) >= 80.0 and float(gmap.loc["mtlD", "conservation_pct"]) == 0.0:
                    org = slug_to_name.get(slug, slug)
                    findings.append({
                        "finding_id": _fid("malk_trap", org),
                        "category": "ANNOTATION_ARTIFACT_GUARD",
                        "severity": "MEDIUM",
                        "organisms": [org],
                        "gene_or_feature": "mtlK/mtlD",
                        "title": f"{org}: K10111 (mtlK) present ({gmap.loc['mtlK', 'conservation_pct']}%) without K00045 (mtlD)",
                        "evidence_summary": (
                            f"Primary mtlD (K00045) is 0%, while mtlK (K10111) is {gmap.loc['mtlK', 'conservation_pct']}% "
                            f"(alt-route mtlD={gmap.loc['mtlD', 'alt_route_pct']}%). K10111 is likely the maltose ABC ATPase (MalK), "
                            "not a mannitol transporter — verify PTS mannitol pathway instead."
                        ),
                        "proposed_followup": "Verify K02800 (mtlA) + K00009 (mtlD-1P) conservation rather than K10111.",
                        "lit_query": f'"{org}" mannitol PTS MalK',
                    })

        # 4. tBLASTn audit: Split-ORF / Frameshift clusters vs Intact Annotation Gaps vs True Loss
        if not tb_df.empty:
            tb_clean = tb_df[(tb_df["organism_slug"].isin(clean_slugs)) & (tb_df["role"] == "missing")].copy()

            # 4a-0. Contig-edge breaks (assembly fragmentation <=75 bp from contig end)
            breaks = tb_clean[tb_clean["call"] == "CONTIG_BREAK"]
            if not breaks.empty:
                for (slug, gene), bgrp in breaks.groupby(["organism_slug", "gene"]):
                    org = slug_to_name.get(slug, slug)
                    strains = sorted(set(bgrp["kegg_org"].astype(str)))
                    findings.append({
                        "finding_id": _fid("contig_brk", f"{org}:{gene}"),
                        "category": "CONTIG_BREAK_FRAGMENTATION",
                        "severity": "LOW",
                        "organisms": [org],
                        "gene_or_feature": str(gene),
                        "title": f"{org}: {len(bgrp)} CONTIG_BREAK hit(s) in {gene} ({', '.join(strains[:5])})",
                        "evidence_summary": (
                            f"High-identity match (>=70% ID, best HSP <85% cov) ending <=75 bp from a contig edge in "
                            f"{', '.join(strains)}: assembly fragmentation artifact, not biological gene loss."
                        ),
                        "proposed_followup": f"Check long-read/complete assembly of {', '.join(strains[:3])} to resolve {gene}.",
                        "lit_query": f'"{org}" "{gene}" assembly break OR contig',
                    })

            # 4a. Split-ORF clusters (distinguish multi-gene assembly artifact vs gene-specific pseudogenization)
            splits = tb_clean[tb_clean["call"] == "SPLIT_ORF"]
            if not splits.empty:
                for (slug, gene), sgrp in splits.groupby(["organism_slug", "gene"]):
                    org = slug_to_name.get(slug, slug)
                    strains = sorted(set(sgrp["kegg_org"].astype(str)))
                    # Check if those same assemblies also have split ORFs in OTHER genes (assembly quality confounder!)
                    other_genes = splits[(splits["organism_slug"] == slug) & (splits["kegg_org"].isin(strains)) & (splits["gene"] != gene)]
                    confounder = ""
                    sev = "HIGH"
                    if not other_genes.empty:
                        other_list = sorted(set(other_genes["gene"].astype(str)))
                        confounder = (
                            f" ARTIFACT CHECK: the same assembly(ies) also show SPLIT_ORF in {', '.join(other_list)}, "
                            "suggesting possible sequencing indels/assembly frameshifts rather than isolated gene decay."
                        )
                        sev = "MEDIUM"
                    findings.append({
                        "finding_id": _fid("split_orf", f"{org}:{gene}"),
                        "category": "SPLIT_ORF_PSEUDOGENE",
                        "severity": sev,
                        "organisms": [org],
                        "gene_or_feature": str(gene),
                        "title": f"{org}: {len(sgrp)} SPLIT_ORF hit(s) in {gene} ({', '.join(strains[:5])})",
                        "evidence_summary": (
                            f"High-identity tBLASTn match (>=70% ID, >=80% total cov) with shortened best single HSP (<85% cov) "
                            f"in {', '.join(strains)}.{confounder}"
                        ),
                        "proposed_followup": f"Inspect raw nucleotide alignment/reading frame of {gene} in {', '.join(strains[:3])} for genuine premature stops vs homopolymer indels.",
                        "lit_query": f'"{org}" "{gene}" frameshift OR pseudogene',
                    })

            # 4b. Confirmed intact short-ORF / annotation gaps
            rescued = tb_clean[tb_clean["call"] == "HIT"]
            for (slug, gene), rgrp in rescued.groupby(["organism_slug", "gene"]):
                if len(rgrp) >= 3:
                    org = slug_to_name.get(slug, slug)
                    findings.append({
                        "finding_id": _fid("annot_gap", f"{org}:{gene}"),
                        "category": "ANNOTATION_GAP_RESCUED",
                        "severity": "MEDIUM",
                        "organisms": [org],
                        "gene_or_feature": str(gene),
                        "title": f"{org}: {len(rgrp)} 'missing' KEGG genomes carry intact {gene} in raw DNA",
                        "evidence_summary": (
                            f"tBLASTn rescued {len(rgrp)} intact single-frame copies (median ID="
                            f"{rgrp['identity_pct'].median():.1f}%, median best-HSP cov={rgrp['best_hsp_cov_pct'].median():.1f}%). "
                            "Demonstrates systematic KEGG gene-calling blind spot (especially for short ORFs)."
                        ),
                        "proposed_followup": f"Audit {gene} across closely related sister species using tBLASTn before claiming gene loss.",
                        "lit_query": f'"{org}" "{gene}" unannotated OR annotation gap',
                    })

            # 4c. Divergent-only / true intraspecies gene loss outliers
            div_or_loss = tb_clean[tb_clean["call"].isin(["DIVERGENT", "NO_HIT"])]
            for (slug, gene), dgrp in div_or_loss.groupby(["organism_slug", "gene"]):
                org = slug_to_name.get(slug, slug)
                strains = sorted(set(dgrp["kegg_org"].astype(str)))
                # 1.6.3: only NO_HIT supports "absent". DIVERGENT (35-70% identity) is usually a paralog, so it is
                # reported as a weaker lead and never as "confirmed absence" (A. baumannii dctA/abm was a paralog).
                solid = bool((dgrp["call"] == "NO_HIT").all())
                findings.append({
                    "finding_id": _fid("true_loss", f"{org}:{gene}"),
                    "category": "INTRASPECIES_GENE_LOSS",
                    "severity": "HIGH" if solid else "MEDIUM",
                    "organisms": [org],
                    "gene_or_feature": str(gene),
                    "title": (f"{org}: no hit for canonical {gene} in {len(dgrp)} strain(s) ({', '.join(strains[:4])})" if solid else
                              f"{org}: only a DIVERGENT homolog of {gene} in {len(dgrp)} strain(s) ({', '.join(strains[:4])}); possible paralog, loss NOT shown"),
                    "evidence_summary": (
                        f"tBLASTn found no intact ortholog in {', '.join(strains)} "
                        f"(calls: {', '.join(sorted(set(dgrp['call'])))}). "
                        + ("Candidate natural knockout lineage for wake-up specificity." if solid else
                           "A single-HSP 35-70% identity hit (qcovhsp>=35%, E<=1e-3) is usually another paralog of the same KO, so this is not evidence of gene loss; check the other loci of the KO.")
                    ),
                    "proposed_followup": f"Check lineage/metadata of {', '.join(strains[:3])} and compare with sister species.",
                    "lit_query": f'"{org}" "{gene}" deletion OR mutant dormancy',
                })
                for sis in SISTER_COMPARATORS.get(org, []):
                    followup_queue.append({"organism": sis, "domain": "bacteria", "reason": f"Sister comparator for {org} {gene} outlier"})

        # 5. Cross-species tBLASTn opportunities (0% KO in organism A, >=95% in organism B)
        zeros = ko_clean[(ko_clean["conservation_pct"] == 0.0) & (ko_clean["route_call"] == "no_route_found")]
        for _, r in zeros.iterrows():
            donor = memory.find_donor_locus(str(r["gene"]), exclude_slug=str(r["organism_slug"]))
            if donor and str(r["gene"]) in {"rmf", "hpf", "dctA", "hflX"}:
                org = slug_to_name.get(r["organism_slug"], r["organism_slug"])
                findings.append({
                    "finding_id": _fid("xspecies", f"{org}:{r['gene']}"),
                    "category": "CROSS_SPECIES_AUDIT_CANDIDATE",
                    "severity": "MEDIUM",
                    "organisms": [org, donor[1]],
                    "gene_or_feature": str(r["gene"]),
                    "title": f"{org} has 0% KEGG {r['gene']}: test raw DNA with {donor[1]} donor ({donor[0]})",
                    "evidence_summary": (
                        f"KEGG lists 0/{int(r['n_total'])} genomes with {r['gene']} ({r['ko_id']}) in {org}, while {donor[1]} "
                        f"carries verified {donor[0]}. Cross-species tBLASTn distinguishes true evolutionary absence from species-wide annotation bias."
                    ),
                    "proposed_followup": f'Run `python gnoto_agent.py run --only "{org}" --cross-species`.',
                    "lit_query": f'"{org}" "{r["gene"]}" homolog OR ribosome hibernation',
                })

    # 6. Genotype-Phenotype discordances
    if not clean_orgs.empty:
        for _, r in clean_orgs.iterrows():
            disc = str(r.get("discordant_substrates") or "").strip()
            if disc:
                findings.append({
                    "finding_id": _fid("geno_pheno", r["organism"]),
                    "category": "GENOTYPE_PHENOTYPE_DISCORDANCE",
                    "severity": "HIGH",
                    "organisms": [r["organism"]],
                    "gene_or_feature": disc,
                    "title": f"{r['organism']}: BacDive positive substrate(s) lack mapped Gnoto KO route",
                    "evidence_summary": f"Discordant check(s): {disc}. Indicates an unmapped metabolic pathway or alternative transporter.",
                    "proposed_followup": "Inspect KEGG pathways for alternative transporters/dehydrogenases and expand ALT_ROUTES.",
                    "lit_query": f'"{r["organism"]}" {disc.split(":")[0]} transporter metabolism',
                })

    # 7. Host-Phage GC% anomalies & lysogeny bias
    if not ph_df.empty and clean_slugs:
        ph_clean = ph_df[ph_df["organism_slug"].isin(clean_slugs)].copy()
        for _, r in ph_clean.iterrows():
            org = slug_to_name.get(r["organism_slug"], r["organism_slug"])
            if pd.notna(r.get("gc_delta")) and abs(float(r["gc_delta"])) >= 8.0:
                findings.append({
                    "finding_id": _fid("phage_gc", f"{org}:{r['phage_id']}"),
                    "category": "PHAGE_HOST_GC_ANOMALY",
                    "severity": "MEDIUM",
                    "organisms": [org],
                    "gene_or_feature": str(r["phage_id"]),
                    "title": f"{org} phage {r['phage_id']}: {float(r['gc_delta']):+.1f}% GC mismatch vs host",
                    "evidence_summary": (
                        f"Phage GC={r['gc_percent']}% vs host GC={r['host_gc_percent']}% (delta {float(r['gc_delta']):+.2f}%, "
                        f"length {int(r['length_bp']):,} bp, specific_flags={int(r['specific_flags'])}). "
                        "Large host-phage GC divergence can signal recent host jump, broad host range, or translational codon tension."
                    ),
                    "proposed_followup": "Compare codon adaptation index (CAI) and tRNA gene content of this phage against its host.",
                    "lit_query": f'"{org}" phage "GC content" host range OR codon adaptation',
                })

    # 8. Cross-virus comparative patterns
    if not vir_df.empty and len(vir_df) >= 2:
        med_gc = float(vir_df["gc_percent"].dropna().median()) if not vir_df["gc_percent"].dropna().empty else None
        for _, r in vir_df.iterrows():
            doms = json.loads(r.get("detected_domains_json") or "{}")
            if float(r.get("hypothetical_pct") or 0) >= 60.0:
                findings.append({
                    "finding_id": _fid("viral_dark", r["virus_name"]),
                    "category": "VIRAL_DARK_MATTER",
                    "severity": "MEDIUM",
                    "organisms": [r["virus_name"]],
                    "gene_or_feature": str(r.get("accession", "")),
                    "title": f"{r['virus_name']} ({r['accession']}): {r['hypothetical_pct']}% uncharacterized CDS",
                    "evidence_summary": (
                        f"Genome {int(r['genome_bp']):,} bp, GC={r['gc_percent']}% (viral set median={med_gc}%), "
                        f"detected conserved signatures: {doms or 'none'}."
                    ),
                    "proposed_followup": "Run HMM profile search (VOGDB/PHROGs/Pfam) or Foldseek structure matching on hypothetical ORFs.",
                    "lit_query": f'"{r["virus_name"]}" hypothetical protein structure function',
                })

    # Optional literature novelty check via OpenAlex
    for f in findings:
        if check_literature and f.get("lit_query"):
            cnt, status = check_openalex_novelty(f["lit_query"], getter=openalex_getter)
            f["novelty_papers_count"] = cnt
            f["novelty_status"] = status
        else:
            f["novelty_papers_count"] = None
            f["novelty_status"] = "UNCHECKED"

    # Sort HIGH severity & HIGH_NOVELTY_LEAD first
    sev_rank = {"HIGH": 0, "MEDIUM": 1, "LOW": 2}
    nov_rank = {"HIGH_NOVELTY_LEAD": 0, "EMERGING_TOPIC": 1, "UNCHECKED": 2, "WELL_STUDIED": 3}
    findings.sort(key=lambda x: (sev_rank.get(x["severity"], 9), nov_rank.get(x["novelty_status"], 9), x["title"]))

    memory.upsert_findings(findings)
    # Deduplicate suggested followups that aren't already in DB
    existing_slugs = set(orgs_df["slug"]) if not orgs_df.empty else set()
    seen_q, dedup_q = set(), []
    for item in followup_queue:
        key = item["organism"].lower()
        if key not in seen_q and item["organism"].lower().replace(" ", "-") not in existing_slugs:
            seen_q.add(key)
            dedup_q.append(item)
    return findings, dedup_q


def export_cross_organism_matrix(memory: GnotoMemory, out_csv: str) -> pd.DataFrame:
    """Export the live cross-organism KO conservation matrix from SQLite (all clean bacteria)."""
    orgs = memory.load_table("organisms")
    kos = memory.load_table("ko_profiles")
    if orgs.empty or kos.empty:
        return pd.DataFrame()
    s2n = dict(zip(orgs["slug"], orgs["organism"]))
    kos = kos[kos["organism_slug"].isin(s2n)].copy()
    kos["Organism"] = kos["organism_slug"].map(s2n)

    def _cell(r):
        txt = f"{float(r['conservation_pct']):g}"
        if float(r.get("alt_route_pct") or 0) > 0:
            txt += f" (alt {float(r['alt_route_pct']):.0f})"
        resc = int(r.get("tblastn_rescued") or 0)
        spl = int(r.get("tblastn_split_orf") or 0)
        brk = int(r.get("tblastn_contig_break") or 0)
        tags = []
        if resc > 0:
            tags.append(f"+{resc}")
        if spl > 0:
            tags.append(f"{spl} split")
        if brk > 0:
            tags.append(f"{brk} break")
        if tags:
            txt += f" (tBLASTn {', '.join(tags)})"
        return txt

    kos["cell"] = kos.apply(_cell, axis=1)
    order = list(dict.fromkeys(zip(kos["substrate_or_axis"], kos["gene"])))
    mat = kos.pivot(index=["substrate_or_axis", "gene"], columns="Organism", values="cell")
    mat = mat.reindex(pd.MultiIndex.from_tuples(order, names=["Substrate_or_Axis", "Gene"])).fillna("n/a").reset_index()
    parent = os.path.dirname(os.path.abspath(out_csv))
    if parent:
        os.makedirs(parent, exist_ok=True)
    mat.to_csv(out_csv, index=False)
    return mat


def write_discovery_digest(
    memory: GnotoMemory,
    findings: list[dict],
    suggested_queue: list[dict],
    out_md: str = os.path.join("data", "DISCOVERY_DIGEST.md"),
) -> str:
    """Compile a structured, human-auditable Markdown research digest from persistent memory."""
    orgs = memory.load_table("organisms")
    virs = memory.load_table("viral_profiles")
    lines = [
        f"# Gnoto {be.GNOTO_VERSION} — Autonomous Discovery Digest",
        f"- **Updated:** {utc_iso()}",
        f"- **Tracked Bacteria:** {len(orgs)} | **Tracked Viruses:** {len(virs)} | **Active Candidate Leads:** {len(findings)}",
        "- **Standard:** Automated pattern detection flags computational hypotheses and filters known artifacts; wet-lab and manual sequence verification remain mandatory.",
        "",
    ]

    if not orgs.empty:
        lines.append("## 1. Bacterial Knowledge Base Coverage")
        cov = orgs[["organism", "genome_strain", "kegg_genomes", "gc_percent", "fail_count", "warn_count", "pass_count", "last_scanned_utc"]]
        lines.append(be.df_to_md(cov))
        lines.append("")

    if not virs.empty:
        lines.append("## 2. Viral Knowledge Base Coverage")
        vcov = virs[["virus_name", "accession", "genome_bp", "gc_percent", "cds_count", "hypothetical_pct", "last_scanned_utc"]]
        lines.append(be.df_to_md(vcov))
        lines.append("")

    lines.append("## 3. Ranked Candidate Research Leads & Artifact Flags")
    if not findings:
        lines.append("_No multi-organism anomalies flagged yet — scan additional organisms to expand comparisons._")
    else:
        for i, f in enumerate(findings, 1):
            nov = f["novelty_status"]
            if f.get("novelty_papers_count") is not None:
                nov += f" ({f['novelty_papers_count']} OpenAlex works)"
            lines += [
                f"### {i}. [{f['severity']} | {f['category']}] {f['title']}",
                f"- **Organism(s):** {', '.join(f.get('organisms', []))} | **Feature:** `{f.get('gene_or_feature', '')}` | **Literature Novelty:** `{nov}`",
                f"- **Evidence:** {f['evidence_summary']}",
                f"- **Proposed Next Step:** {f['proposed_followup']}",
                "",
            ]

    if suggested_queue:
        lines.append("## 4. Suggested Follow-Up Scans (Adaptive Queue Candidates)")
        for item in suggested_queue:
            lines.append(f"- **{item['organism']}** (`{item['domain']}`): {item['reason']}")
        lines.append("")

    text = "\n".join(lines)
    parent = os.path.dirname(os.path.abspath(out_md))
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(out_md, "w", encoding="utf-8") as fh:
        fh.write(text)
    return text
