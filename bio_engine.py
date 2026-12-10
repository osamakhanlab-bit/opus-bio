import io
import re
import timeimport datetime
import io
import re
import time
import urllib.parse
import pandas as pd
import primer3
import requests
from Bio import Align, Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

OPUS_VERSION = "1.1.0"
REQUEST_DELAY = 0.35

HEADERS = {
    "User-Agent": f"OPUS-BioWorkbench/{OPUS_VERSION} (Academic Research Tool)",
    "Accept": "application/json",
}

# ------------------------------------------------------------------------------
# UTILITY HELPERS
# ------------------------------------------------------------------------------
def utc_now_str() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")


def safe_get(url: str, params: dict = None, expect_json: bool = False, timeout: int = 30):
    time.sleep(REQUEST_DELAY)
    r = requests.get(url, params=params, headers=HEADERS, timeout=timeout)
    r.raise_for_status()
    return r.json() if expect_json else r.text.strip()


def df_to_md(df: pd.DataFrame) -> str:
    if df is None or df.empty:
        return "_No records available._"
    try:
        return df.to_markdown(index=False)
    except Exception:
        return df.to_string(index=False)


def calc_gc_percent(seq: str) -> float:
    s = re.sub(r"[^ACGTacgt]", "", seq or "").upper()
    if not s:
        return 0.0
    return round(100.0 * (s.count("G") + s.count("C")) / len(s), 2)


def normalize_strain_token(text: str) -> str:
    if not text or text.lower() in {"n/a", "not listed", "unknown", "—"}:
        return ""
    return re.sub(r"[^a-z0-9]+", "", text.lower())


def check_strain_match(ncbi_strain: str, bacdive_strain: str):
    """Compare NCBI reference genome strain vs BacDive phenotypic strain."""
    n_tok = normalize_strain_token(ncbi_strain)
    b_tok = normalize_strain_token(bacdive_strain)
    if not n_tok or not b_tok:
        return (
            False,
            "Strain identity could not be matched automatically across NCBI and BacDive. "
            "Treat genomic and phenotypic values as separate source records.",
        )
    if n_tok in b_tok or b_tok in n_tok:
        return (
            True,
            f"Strain labels overlap (`{ncbi_strain}` vs. `{bacdive_strain}`). "
            "Still cite both NCBI and BacDive accessions independently.",
        )
    return (
        False,
        f"STRAIN MISMATCH: NCBI reference genome is `{ncbi_strain}`, whereas the BacDive "
        f"phenotypic record is `{bacdive_strain}`. Do NOT merge these as one isolate.",
    )


# ------------------------------------------------------------------------------
# 1. NCBI DATASETS v2 & TAXONOMY ENGINE (WITH GENOME STRAIN PROVENANCE)
# ------------------------------------------------------------------------------
def fetch_ncbi_genome_summary(organism: str, email: str = "opus.research@example.com") -> dict:
    Entrez.email = email or "opus.research@example.com"
    retrieved = utc_now_str()
    result = {
        "organism": organism.strip(),
        "tax_id": "N/A",
        "accession": "N/A",
        "genome_strain": "Not specified",
        "biosample": "N/A",
        "assembly_level": "N/A",
        "genome_mb": None,
        "gc_percent": None,
        "gene_count": None,
        "lineage": "N/A",
        "recent_assemblies": pd.DataFrame(),
        "source_url": "",
        "retrieved_utc": retrieved,
        "error": None,
    }

    try:
        # Step 1: Resolve NCBI Taxonomy ID & Lineage
        handle = Entrez.esearch(db="taxonomy", term=f"{organism.strip()}[Scientific Name]", retmax=1)
        rec = Entrez.read(handle)
        handle.close()
        if not rec.get("IdList"):
            handle = Entrez.esearch(db="taxonomy", term=organism.strip(), retmax=1)
            rec = Entrez.read(handle)
            handle.close()
        if not rec.get("IdList"):
            result["error"] = f"No NCBI Taxonomy record found for '{organism}'."
            return result

        tax_id = rec["IdList"][0]
        result["tax_id"] = tax_id

        th = Entrez.efetch(db="taxonomy", id=tax_id, retmode="xml")
        trec = Entrez.read(th)
        th.close()
        if trec:
            result["organism"] = trec[0].get("ScientificName", organism.strip())
            result["lineage"] = trec[0].get("Lineage", "N/A")

        # Step 2: Query NCBI Datasets v2 REST API (Reference first, fallback to top assemblies)
        base_url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{tax_id}/dataset_report"
        data = safe_get(
            base_url,
            params={"filters.reference_only": "true", "page_size": 5},
            expect_json=True,
        )
        reports = data.get("reports", [])
        if not reports:
            data = safe_get(base_url, params={"page_size": 5}, expect_json=True)
            reports = data.get("reports", [])

        if reports:
            top = reports[0]
            acc = top.get("accession", "N/A")
            asm_info = top.get("assembly_info", {})
            asm_stats = top.get("assembly_stats", {})
            org_info = top.get("organism", {})
            infra = org_info.get("infraspecific_names", {}) or {}
            gene_counts = (top.get("annotation_info", {}) or {}).get("stats", {}).get("gene_counts", {})

            strain = (
                infra.get("strain")
                or infra.get("isolate")
                or asm_info.get("biosample", {}).get("description", {}).get("organism", {}).get("infraspecific_names", {}).get("strain")
                or "Not specified"
            )
            total_bp = asm_stats.get("total_sequence_length")
            result["accession"] = acc
            result["genome_strain"] = strain
            result["biosample"] = asm_info.get("biosample", {}).get("accession", "N/A")
            result["assembly_level"] = asm_info.get("assembly_level", "N/A")
            result["genome_mb"] = round(int(total_bp) / 1e6, 2) if total_bp else None
            result["gc_percent"] = (
                round(float(asm_stats["gc_percent"]), 2)
                if asm_stats.get("gc_percent") is not None
                else None
            )
            result["gene_count"] = gene_counts.get("total")
            result["source_url"] = f"https://www.ncbi.nlm.nih.gov/datasets/genome/{acc}/"

            rows = []
            for r in reports[:5]:
                r_org = r.get("organism", {}) or {}
                r_infra = r_org.get("infraspecific_names", {}) or {}
                r_stats = r.get("assembly_stats", {}) or {}
                r_asm = r.get("assembly_info", {}) or {}
                bp = r_stats.get("total_sequence_length")
                rows.append({
                    "Accession": r.get("accession", "N/A"),
                    "Strain": r_infra.get("strain") or r_infra.get("isolate") or "N/A",
                    "Level": r_asm.get("assembly_level", "N/A"),
                    "Size_Mbp": round(int(bp) / 1e6, 2) if bp else None,
                    "GC_%": round(float(r_stats["gc_percent"]), 1) if r_stats.get("gc_percent") is not None else None,
                    "RefSeq_Category": r_asm.get("refseq_category", "—"),
                })
            result["recent_assemblies"] = pd.DataFrame(rows)
    except Exception as exc:
        result["error"] = f"NCBI query warning: {exc}"

    return result


# ------------------------------------------------------------------------------
# 2. BACDIVE API v2 (OPEN ACCESS SINCE FEB 2026 — STRAIN-TAGGED PHENOTYPES)
# ------------------------------------------------------------------------------
def _as_list(obj):
    if obj is None:
        return []
    return obj if isinstance(obj, list) else [obj]


def fetch_bacdive_profile(organism: str) -> dict:
    retrieved = utc_now_str()
    out = {
        "found": False,
        "bacdive_id": "N/A",
        "strain_designation": "N/A",
        "is_type_strain": "Unknown",
        "species_name": organism.strip(),
        "gram_stain": "Not listed",
        "cell_shape": "Not listed",
        "motility": "Not listed",
        "oxygen_tolerance": "Not listed",
        "spore_formation": "Not listed",
        "biosafety_level": "Not listed",
        "optimal_temp_c": "Not listed",
        "optimal_ph": "Not listed",
        "culture_media": [],
        "carbon_substrates": [],
        "isolation_sources": [],
        "record_url": "",
        "retrieved_utc": retrieved,
    }

    parts = [p for p in organism.strip().split() if p]
    if not parts:
        return out

    try:
        if len(parts) >= 2:
            url = f"https://api.bacdive.dsmz.de/v2/taxon/{urllib.parse.quote(parts[0])}/{urllib.parse.quote(parts[1])}"
        else:
            url = f"https://api.bacdive.dsmz.de/v2/taxon/{urllib.parse.quote(parts[0])}"

        search_json = safe_get(url, expect_json=True)
        ids = search_json.get("results", [])
        if not ids:
            return out

        # Fetch up to first 5 records and prefer a curated type strain if present
        batch_ids = ";".join(str(x) for x in ids[:5])
        detail_json = safe_get(f"https://api.bacdive.dsmz.de/v2/fetch/{batch_ids}", expect_json=True)
        results_map = detail_json.get("results", {})
        if not results_map:
            return out

        chosen_id = None
        chosen_rec = None
        for bid, rec in results_map.items():
            tax = rec.get("Name and taxonomic classification", {}) or {}
            is_ts = str(tax.get("type strain", "")).strip().lower() == "yes"
            if chosen_rec is None or is_ts:
                chosen_id = str(bid)
                chosen_rec = rec
                if is_ts:
                    break

        if not chosen_rec:
            return out

        out["found"] = True
        out["bacdive_id"] = chosen_id
        out["record_url"] = f"https://bacdive.dsmz.de/strain/{chosen_id}"

        tax = chosen_rec.get("Name and taxonomic classification", {}) or {}
        out["species_name"] = tax.get("species", organism.strip())
        out["is_type_strain"] = tax.get("type strain", "Unknown")
        ext_links = chosen_rec.get("External links", {}) or {}
        cc_nums = ext_links.get("culture collection no.", "")
        strain_desig = tax.get("strain designation", "")
        label_parts = [p for p in [strain_desig, cc_nums] if p]
        out["strain_designation"] = " / ".join(label_parts) if label_parts else f"BacDive {chosen_id}"

        # Morphology
        morph = chosen_rec.get("Morphology", {}) or {}
        for cm in _as_list(morph.get("cell morphology")):
            if isinstance(cm, dict):
                if cm.get("gram stain") and out["gram_stain"] == "Not listed":
                    out["gram_stain"] = f"Gram-{cm['gram stain']}"
                if cm.get("cell shape") and out["cell_shape"] == "Not listed":
                    out["cell_shape"] = str(cm["cell shape"])
                if cm.get("motility") and out["motility"] == "Not listed":
                    out["motility"] = "Motile" if str(cm["motility"]).lower() == "yes" else f"Motility: {cm['motility']}"

        # Physiology & Metabolism
        phys = chosen_rec.get("Physiology and metabolism", {}) or {}
        for ox in _as_list(phys.get("oxygen tolerance")):
            if isinstance(ox, dict) and ox.get("oxygen tolerance"):
                out["oxygen_tolerance"] = str(ox["oxygen tolerance"])
                break

        for sp in _as_list(phys.get("spore formation")):
            if isinstance(sp, dict) and sp.get("spore formation"):
                val = str(sp["spore formation"]).lower()
                out["spore_formation"] = "Spore-forming" if val == "yes" else "Non-spore-forming"
                break

        substrates = set()
        for mu in _as_list(phys.get("metabolite utilization")):
            if isinstance(mu, dict):
                activity = str(mu.get("utilization activity", "")).strip()
                if activity in {"+", "positive", "yes"} and mu.get("metabolite"):
                    substrates.add(str(mu["metabolite"]))
        out["carbon_substrates"] = sorted(substrates)[:25]

        # Culture & Growth Conditions
        cg = chosen_rec.get("Culture and growth conditions", {}) or {}
        media = set()
        for m in _as_list(cg.get("culture medium")):
            if isinstance(m, dict) and m.get("name"):
                media.add(str(m["name"]))
        out["culture_media"] = sorted(media)[:12]

        for t in _as_list(cg.get("culture temp")):
            if isinstance(t, dict) and t.get("temperature"):
                ttype = str(t.get("type", "")).lower()
                temp_str = f"{t['temperature']} °C"
                if ttype == "optimum" or out["optimal_temp_c"] == "Not listed":
                    out["optimal_temp_c"] = temp_str
                    if ttype == "optimum":
                        break

        for ph in _as_list(cg.get("culture pH")):
            if isinstance(ph, dict) and ph.get("pH"):
                ptype = str(ph.get("type", "")).lower()
                if ptype == "optimum" or out["optimal_ph"] == "Not listed":
                    out["optimal_ph"] = str(ph["pH"])
                    if ptype == "optimum":
                        break

        # Isolation & Safety
        iso = chosen_rec.get("Isolation, sampling and environmental information", {}) or {}
        sources = set()
        for s in _as_list(iso.get("isolation")):
            if isinstance(s, dict) and s.get("sample type/isolated from"):
                sources.add(str(s["sample type/isolated from"]))
        out["isolation_sources"] = sorted(sources)[:10]

        safety = chosen_rec.get("Safety information", {}) or {}
        for r in _as_list(safety.get("risk assessment")):
            if isinstance(r, dict) and r.get("biosafety level"):
                out["biosafety_level"] = f"BSL-{r['biosafety level']}"
                break

    except Exception:
        return out

    return out


# ------------------------------------------------------------------------------
# 3. KEGG REST ENGINE & WAKE-AND-LYSE CROSS-STRAIN KO CONSERVATION
# ------------------------------------------------------------------------------
def fetch_kegg_organism_pathways(organism: str):
    orgs = {}
    pways_df = pd.DataFrame()
    try:
        query = urllib.parse.quote(organism.strip())
        text = safe_get(f"https://rest.kegg.jp/find/genome/{query}")
        for line in text.splitlines():
            cols = line.split("\t")
            if len(cols) >= 2:
                meta = cols[1]
                code = meta.split(",")[0].split(";")[0].strip()
                if code and len(code) <= 6 and code.islower():
                    orgs[code] = meta
        if orgs:
            first_code = next(iter(orgs.keys()))
            ptxt = safe_get(f"https://rest.kegg.jp/list/pathway/{first_code}")
            rows = []
            for line in ptxt.splitlines():
                cols = line.split("\t")
                if len(cols) >= 2:
                    rows.append({"Pathway_ID": cols[0], "Pathway_Name": cols[1]})
            pways_df = pd.DataFrame(rows)
    except Exception:
        pass
    return orgs, pways_df


WAKE_TARGETS = [
    # Verified Pseudomonas aeruginosa PAO1 loci
    ("Sodium Fumarate", "dctA", "pae:PA1183", "Metabolite Uptake", "C4-dicarboxylate (fumarate/malate) uptake transporter"),
    ("Sodium Pyruvate", "aceE", "pae:PA5015", "Central Metabolism", "Pyruvate dehydrogenase E1 entry into TCA cycle"),
    ("L-Alanine", "dadX", "pae:PA5302", "Amino-Acid Catabolism", "Catabolic alanine racemase (L-Ala -> D-Ala)"),
    ("L-Alanine", "dadA", "pae:PA5304", "Amino-Acid Catabolism", "D-amino acid dehydrogenase (D-Ala -> pyruvate)"),
    ("D-Mannitol", "mtlK", "pae:PA2341", "Metabolite Uptake", "Mannitol/maltose ABC transporter ATP-binding subunit"),
    ("D-Mannitol", "mtlD", "pae:PA2342", "Sugar-Alcohol Catabolism", "Mannitol-2-dehydrogenase (mannitol -> fructose)"),
    ("Ribosome Dormancy", "hpf", "pae:PA4463", "Ribosome Preservation", "Hibernation promoting factor: preserves/stabilizes ribosomes during starvation (NOT a simple wake switch)"),
    ("Ribosome Dormancy", "rmf", "pae:PA3049", "Ribosome Preservation", "Ribosome modulation factor: auxiliary dormancy factor (variable across P. aeruginosa)"),
    ("Ribosome Rescue", "hflX", "pae:PA4943", "Ribosome Reactivation", "GTPase HflX: associated with splitting/rescuing hibernating 100S/70S ribosomes"),
]


def run_wake_and_lyse_conservation():
    """
    Computes live KEGG Ortholog (KO) presence across complete P. aeruginosa genomes in KEGG.
    Explicitly distinguishes KO gene presence from experimental substrate utilization.
    """
    gtxt = safe_get("https://rest.kegg.jp/find/genome/Pseudomonas%20aeruginosa")
    pa_codes = set()
    for line in gtxt.splitlines():
        cols = line.split("\t")
        if len(cols) >= 2 and "Pseudomonas aeruginosa" in cols[1]:
            code = cols[1].split(",")[0].split(";")[0].strip()
            if code and code.isalpha() and code.islower():
                pa_codes.add(code)

    total = len(pa_codes)
    if total == 0:
        return 0, pd.DataFrame()

    # Batch resolve PAO1 loci -> KEGG KO IDs dynamically
    locus_str = "+".join(t[2] for t in WAKE_TARGETS)
    ko_txt = safe_get(f"https://rest.kegg.jp/link/ko/{locus_str}")
    locus_to_ko = {}
    for line in ko_txt.splitlines():
        cols = line.split("\t")
        if len(cols) >= 2:
            locus_to_ko[cols[0].strip()] = cols[1].strip()

    rows = []
    for substrate, gene, locus, cat, role in WAKE_TARGETS:
        ko_id = locus_to_ko.get(locus, "")
        present_orgs = set()
        if ko_id:
            try:
                links = safe_get(f"https://rest.kegg.jp/link/genes/{ko_id}")
                for ln in links.splitlines():
                    parts = ln.split("\t")
                    if len(parts) >= 2 and ":" in parts[1]:
                        org_code = parts[1].split(":")[0]
                        if org_code in pa_codes:
                            present_orgs.add(org_code)
            except Exception:
                pass

        n_hit = len(present_orgs)
        pct = round(100.0 * n_hit / total, 1)
        missing = sorted(pa_codes - present_orgs)
        status = (
            "Core in KEGG set (verify in clinical isolates)"
            if n_hit == total
            else f"Variable (missing in: {', '.join(missing[:5])})"
        )
        rows.append({
            "Substrate_or_Axis": substrate,
            "Gene": gene,
            "PAO1_Locus": locus,
            "KO_ID": ko_id.replace("ko:", "") if ko_id else "Unmapped",
            "Category": cat,
            "Biological_Role": role,
            "Strains": f"{n_hit}/{total}",
            "Conservation_%": pct,
            "Status": status,
            "Evidence_Type": "KEGG KO presence (not phenotypic proof)",
        })

    return total, pd.DataFrame(rows)


def fetch_kegg_ntseq(kegg_locus: str) -> str:
    txt = safe_get(f"https://rest.kegg.jp/get/{kegg_locus.strip()}/ntseq")
    lines = [l.strip() for l in txt.splitlines() if l.strip() and not l.startswith(">")]
    return "".join(lines).upper()


# ------------------------------------------------------------------------------
# 4. PAIRWISE ALIGNMENT & MATRIX DIFF (WITH COVERAGE, GAPS & TRUNCATION GUARD)
# ------------------------------------------------------------------------------
def fetch_fasta_by_accession(acc: str, email: str = "opus.research@example.com", max_len: int = 4000):
    Entrez.email = email or "opus.research@example.com"
    acc_clean = acc.strip()
    for db in ("nucleotide", "protein"):
        try:
            time.sleep(REQUEST_DELAY)
            handle = Entrez.efetch(db=db, id=acc_clean, rettype="fasta", retmode="text")
            raw = handle.read()
            handle.close()
            rec = next(SeqIO.parse(io.StringIO(raw), "fasta"), None)
            if rec:
                full_seq = str(rec.seq).upper()
                truncated = len(full_seq) > max_len
                comp_seq = full_seq[:max_len] if truncated else full_seq
                return {
                    "id": rec.id,
                    "description": rec.description,
                    "seq": comp_seq,
                    "full_length": len(full_seq),
                    "compared_length": len(comp_seq),
                    "truncated": truncated,
                    "db": db,
                }
        except Exception:
            continue
    return None


def compute_pairwise_identity_matrix(records: list, mode: str = "global", max_len: int = 4000):
    aligner = Align.PairwiseAligner()
    aligner.mode = mode if mode in {"global", "local"} else "global"
    aligner.match_score = 1.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -2.0
    aligner.extend_gap_score = -0.5

    ids = [r["id"] for r in records]
    mat = pd.DataFrame(index=ids, columns=ids, dtype=float)
    pair_rows = []

    for i, ra in enumerate(records):
        mat.iloc[i, i] = 100.0
        for j in range(i + 1, len(records)):
            rb = records[j]
            sa = ra["seq"][:max_len]
            sb = rb["seq"][:max_len]
            trunc_a = ra.get("truncated", False) or len(ra["seq"]) > max_len or ra.get("full_length", len(sa)) > len(sa)
            trunc_b = rb.get("truncated", False) or len(rb["seq"]) > max_len or rb.get("full_length", len(sb)) > len(sb)

            aln = aligner.align(sa, sb)[0]
            blocks_a, blocks_b = aln.aligned
            cov_a_bases = sum(int(e - s) for s, e in blocks_a)
            cov_b_bases = sum(int(e - s) for s, e in blocks_b)

            try:
                cnt = aln.counts()
                matches = int(cnt.identities)
                mismatches = int(cnt.mismatches)
                gaps = int(cnt.gaps)
                aligned_cols = max(matches + mismatches + gaps, 1)
            except Exception:
                matches = sum(
                    1
                    for (s1, e1), (s2, e2) in zip(blocks_a, blocks_b)
                    for c1, c2 in zip(sa[s1:e1], sb[s2:e2])
                    if c1 == c2
                )
                aligned_cols = max(int(aln.shape[1]), 1)
                gaps = max(aligned_cols - cov_a_bases, 0)

            ident = round(100.0 * matches / aligned_cols, 2)
            q_cov_compared = round(100.0 * cov_a_bases / max(len(sa), 1), 1)
            s_cov_compared = round(100.0 * cov_b_bases / max(len(sb), 1), 1)
            q_cov_full = round(100.0 * cov_a_bases / max(ra.get("full_length", len(sa)), 1), 1)
            s_cov_full = round(100.0 * cov_b_bases / max(rb.get("full_length", len(sb)), 1), 1)

            mat.iloc[i, j] = ident
            mat.iloc[j, i] = ident

            dup_flag = (
                "Check for duplicate record (100% identical)"
                if ident == 100.0 and not (trunc_a or trunc_b)
                else ("Identical compared prefix (TRUNCATED)" if ident == 100.0 else "Distinct")
            )

            pair_rows.append({
                "Seq_A": ra["id"],
                "Seq_B": rb["id"],
                "Mode": aligner.mode,
                "Full_Len_A": ra.get("full_length", len(sa)),
                "Full_Len_B": rb.get("full_length", len(sb)),
                "Compared_Len_A": len(sa),
                "Compared_Len_B": len(sb),
                "Truncated": "YES (Prefix only)" if (trunc_a or trunc_b) else "No",
                "Aligned_Cols": aligned_cols,
                "Matches": matches,
                "Gaps": gaps,
                "Identity_%": ident,
                "Query_Cov_Full_%": q_cov_full,
                "Subject_Cov_Full_%": s_cov_full,
                "Query_Cov_Compared_%": q_cov_compared,
                "Subject_Cov_Compared_%": s_cov_compared,
                "Duplicate_Check": dup_flag,
                "Preview": str(aln)[:1400],
            })

    return mat, pd.DataFrame(pair_rows)


# ------------------------------------------------------------------------------
# 5. EVIDENCE-AWARE PHAGE SAFETY & MODULE SCANNER
# ------------------------------------------------------------------------------
SAFETY_KEYWORDS = {
    "integrase_lysogeny": [
        "integrase", "excisionase", "repressor", "ci repressor", "cro repressor",
        "transposase", "recombinase", "parA", "parB", "prophage", "lysogeny", "antirepressor",
    ],
    "toxin_virulence": [
        "toxin", "hemolysin", "enterotoxin", "cytotoxin", "exotoxin", "virulence",
        "shiga", "cholera", "superantigen", "leukocidin", "adhesin",
    ],
    "amr_genes": [
        "beta-lactamase", "lactamase", "resistance", "efflux", "mecA", "vanA",
        "aminoglycoside", "tetracycline", "chloramphenicol", "macrolide", "dihydrofolate",
    ],
}

USEFUL_KEYWORDS = {
    "lysis_endolysin": ["endolysin", "lysozyme", "holin", "spanin", "muramidase", "lysis", "peptidoglycan hydrolase"],
    "tail_fiber_rbp": ["tail fiber", "tail spike", "tailspike", "receptor binding", "baseplate", "tail protein"],
    "depolymerase": ["depolymerase", "pectate lyase", "hyaluronidase", "sialidase", "glycosyl hydrolase"],
}


def search_genbank_phages(host_kw: str, retmax: int = 10, email: str = "opus.research@example.com") -> pd.DataFrame:
    Entrez.email = email or "opus.research@example.com"
    q = (
        f'("{host_kw.strip()} phage"[Title] OR "{host_kw.strip()} virus"[Title]) '
        f'AND "complete genome"[Title] AND 20000:350000[SLEN] NOT "prophage"[Title]'
    )
    time.sleep(REQUEST_DELAY)
    sh = Entrez.esearch(db="nucleotide", term=q, retmax=retmax, sort="date")
    srec = Entrez.read(sh)
    sh.close()
    ids = srec.get("IdList", [])
    if not ids:
        return pd.DataFrame()

    time.sleep(REQUEST_DELAY)
    sumh = Entrez.esummary(db="nucleotide", id=",".join(ids))
    sums = Entrez.read(sumh)
    sumh.close()
    rows = []
    for item in sums:
        rows.append({
            "Accession": item.get("AccessionVersion", item.get("Caption", "")),
            "Length_bp": int(item.get("Length", 0)),
            "CreateDate": item.get("CreateDate", ""),
            "Title": item.get("Title", ""),
        })
    return pd.DataFrame(rows)


def scan_phage_genbank(accession: str, email: str = "opus.research@example.com") -> dict:
    Entrez.email = email or "opus.research@example.com"
    acc = accession.strip()
    time.sleep(REQUEST_DELAY)
    handle = Entrez.efetch(db="nucleotide", id=acc, rettype="gbwithparts", retmode="text")
    rec = SeqIO.read(handle, "genbank")
    handle.close()

    seq_str = str(rec.seq).upper()
    flags = {k: [] for k in SAFETY_KEYWORDS}
    useful = {k: [] for k in USEFUL_KEYWORDS}
    flagged_rows = []
    module_rows = []

    cds_count = 0
    hypothetical_count = 0

    for feat in rec.features:
        if feat.type != "CDS":
            continue
        cds_count += 1
        prod = feat.qualifiers.get("product", ["hypothetical protein"])[0]
        prod_low = prod.lower()
        protein_id = feat.qualifiers.get("protein_id", ["N/A"])[0]
        locus_tag = feat.qualifiers.get("locus_tag", ["N/A"])[0]
        start_bp = int(feat.location.start) + 1
        end_bp = int(feat.location.end)
        length_bp = max(end_bp - start_bp + 1, 1)
        coord_str = f"{start_bp}..{end_bp}"

        if "hypothetical" in prod_low or "uncharacterized" in prod_low or "unknown function" in prod_low:
            hypothetical_count += 1

        category = "Hypothetical / Other"
        matched_safety = False

        for fkey, kw_list in SAFETY_KEYWORDS.items():
            hits = [kw for kw in kw_list if kw.lower() in prod_low]
            if hits:
                matched_safety = True
                flags[fkey].append(f"{prod} ({protein_id}, {coord_str})")
                cat_label = {
                    "integrase_lysogeny": "Safety Flag — Lysogeny Keyword",
                    "toxin_virulence": "Safety Flag — Toxin/Virulence Keyword",
                    "amr_genes": "Safety Flag — AMR Keyword",
                }[fkey]
                category = cat_label
                flagged_rows.append({
                    "Category": cat_label,
                    "Matched_Keyword": ", ".join(hits),
                    "Protein_ID": protein_id,
                    "Locus_Tag": locus_tag,
                    "Coordinates_bp": coord_str,
                    "Length_bp": length_bp,
                    "GenBank_Product": prod,
                    "Evidence_Level": "GenBank text match (unverified)",
                    "Review_Status": "Manual BLAST / CARD / VFDB / Pharokka check required",
                })
                break

        if not matched_safety:
            if any(kw in prod_low for kw in USEFUL_KEYWORDS["depolymerase"]):
                useful["depolymerase"].append(f"{prod} ({coord_str})")
                category = "Depolymerase"
            elif any(kw in prod_low for kw in USEFUL_KEYWORDS["lysis_endolysin"]):
                useful["lysis_endolysin"].append(f"{prod} ({coord_str})")
                category = "Lysis Cassette"
            elif any(kw in prod_low for kw in USEFUL_KEYWORDS["tail_fiber_rbp"]):
                useful["tail_fiber_rbp"].append(f"{prod} ({coord_str})")
                category = "Tail Fiber / RBP"
            elif any(kw in prod_low for kw in ["capsid", "head", "portal", "scaffold", "sheath", "neck", "virion"]):
                category = "Structural / Capsid"
            elif any(kw in prod_low for kw in ["polymerase", "helicase", "primase", "terminase", "ligase", "nuclease", "methyltransferase"]):
                category = "DNA Replication / Packaging"

        module_rows.append({
            "Protein_ID": protein_id,
            "Locus_Tag": locus_tag,
            "Product": prod,
            "Category": category,
            "Start_bp": start_bp,
            "End_bp": end_bp,
            "Length_bp": length_bp,
        })

    hypo_pct = round(100.0 * hypothetical_count / max(cds_count, 1), 1)
    total_flags = sum(len(v) for v in flags.values())

    if total_flags > 0:
        classification = (
            f"Uncertain — {total_flags} GenBank annotation flag(s) detected; manual review required "
            "(verify homology, E-value, and domain function with Pharokka / CARD / VFDB)."
        )
    else:
        classification = (
            f"Preliminary — No lysogeny/toxin/AMR keywords in GenBank product strings "
            f"({hypo_pct}% of CDS are hypothetical/uncharacterized). Does NOT prove obligately lytic "
            "lifecycle; confirm independently with Pharokka, CheckV, and CARD/VFDB."
        )

    return {
        "accession": rec.id,
        "description": rec.description,
        "length_bp": len(seq_str),
        "gc_percent": calc_gc_percent(seq_str),
        "cds_count": cds_count,
        "hypothetical_count": hypothetical_count,
        "hypothetical_pct": hypo_pct,
        "classification": classification,
        "flags": flags,
        "flagged_df": pd.DataFrame(flagged_rows),
        "useful": useful,
        "modules_df": pd.DataFrame(module_rows),
        "fasta": f">{rec.id} {rec.description}\n{seq_str}\n",
        "source_url": f"https://www.ncbi.nlm.nih.gov/nuccore/{rec.id}",
        "retrieved_utc": utc_now_str(),
    }


# ------------------------------------------------------------------------------
# 6. CANCER-PHAGE SANDBOX (EXACT LENGTH RECONCILIATION & STERIC GUARD)
# ------------------------------------------------------------------------------
M13_COAT_SCAFFOLDS = {
    "M13 pVIII (Major Coat — ~2,700 copies/virion)": {
        "short_code": "pVIII",
        "mature_seq": "AEGDDPAKAAFNSLQASATEYIGYAWAMVVVIVGATIGIKLFKKFTSKAS",  # 50 aa
        "signal_seq": "MKKSLVLKASVAVATLVPMLSFAA",  # 24 aa (72 bp) periplasmic leader
        "max_wt_insert_aa": 8,
        "notes": (
            "Mature pVIII is 50 aa (~2,700 copies/virion). Direct wild-type (type 8) fusion usually tolerates "
            "<=6–8 aa inserts; larger inserts risk virion assembly failure and require phagemid hybrid display (type 8+8) or pIII."
        ),
    },
    "M13 pIII (Minor Coat — ~3–5 copies/virion)": {
        "short_code": "pIII",
        "mature_seq": (
            "AETVESCLAKPHTENSFTNVWKDDKTLDRYANYEGCLWNATGVVVCTGDETQCYGTWVPIGLAIPENEGGGSEGGGSEGGGSEGGGTKPPEYGDTPIPGYTYINPLDGTYPPGTEQNPANPNPSLEESQPLNTFMFQNNRFRNRQGALTVYTGTVTQGTDPVKTYYQYTPVSSKAMYDAYWNGKFRDCAFHSGFNEDPFVCEYQGQSSDLPQPPVNAGGGSGGGSGGGSEGGGSEGGGSEGGGSEGGGSGGGSGSGDFDYEKMANANKGAMTENADENALQSDAKGKLDSVATDYGAAIDGFIGDVSGLANGNGATGDFAGSNSQMAQVGDGDNSPLMNNFRQYLPSLPQSVECRPFVFSAGKPYEFSIDCDKINLFRGVFAFLLYVATFMYVFSTFANILRNKES"
        ),
        "signal_seq": "MKKLLFAIPLVVPFYSHS",  # 18 aa (54 bp)
        "max_wt_insert_aa": 100,
        "notes": (
            "Minor coat protein (~3–5 copies at virion tip). Tolerates large peptides and antibody fragments cleanly "
            "without steric capsid crowding, though copy number per virion is lower than pVIII."
        ),
    },
}

TUMOR_PEPTIDE_PRESETS = {
    "RGD4C (αvβ3/αvβ5 Integrin — Cyclic)": {
        "seq": "ACDCRGDCFCG",
        "provenance": "Pasqualini et al. (1997), Nature Biotechnology — cyclic RGD motif targeting tumor angiogenic αvβ3/αvβ5 integrins.",
    },
    "iRGD (Tumor-Penetrating CRGDKGPDC)": {
        "seq": "CRGDKGPDC",
        "provenance": "Sugahara et al. (2009), Cancer Cell — integrin binding + neuropilin-1-mediated tumor tissue penetration.",
    },
    "NGR (CD13/Aminopeptidase N — Tumor Vasculature)": {
        "seq": "CNGRCVSGCAGRC",
        "provenance": "Arap et al. (1998), Science — targets CD13 overexpressed on angiogenic tumor blood vessels.",
    },
    "HER2-Binding Peptide (KCCYSL)": {
        "seq": "KCCYSL",
        "provenance": "Karasseva et al. (2002), J. Protein Chem. — phage-display-selected HER2/ErbB2-targeting hexapeptide.",
    },
}

LINKERS = {
    "(GGGGS)3 — 15 aa Flexible": "GGGGSGGGGSGGGGS",
    "(GGGGS)1 — 5 aa Short Flexible": "GGGGS",
    "GGGS — 4 aa Minimal": "GGGS",
    "EAAAK — 5 aa Rigid α-Helical": "EAAAK",
    "None (Direct Fusion)": "",
}

ECOLI_CODONS = {
    "A": "GCG", "C": "TGC", "D": "GAT", "E": "GAA", "F": "TTC",
    "G": "GGC", "H": "CAT", "I": "ATT", "K": "AAA", "L": "CTG",
    "M": "ATG", "N": "AAC", "P": "CCG", "Q": "CAG", "R": "CGT",
    "S": "AGC", "T": "ACC", "V": "GTG", "W": "TGG", "Y": "TAT",
}

RESTRICTION_SITES = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "NdeI": "CATATG",
    "XhoI": "CTCGAG",
    "NcoI": "CCATGG",
}


def engineer_cancer_phage_fusion(
    scaffold_name: str,
    peptide: str,
    linker: str,
    include_signal: bool = True,
    peptide_provenance: str = "User-specified sequence (verify literature provenance)",
) -> dict:
    sc = M13_COAT_SCAFFOLDS[scaffold_name]
    pep_clean = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", (peptide or "").upper())
    lnk_clean = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", (linker or "").upper())
    mature_coat = sc["mature_seq"]
    signal_seq = sc["signal_seq"] if include_signal else ""

    # Mature displayed protein (after periplasmic signal cleavage)
    mature_fusion = pep_clean + lnk_clean + mature_coat
    full_precursor = signal_seq + mature_fusion

    pa = ProteinAnalysis(mature_fusion)
    instab = round(pa.instability_index(), 2)
    stab_label = "Computationally Stable (<40)" if instab < 40 else "Computationally Unstable (>=40)"

    # Exact E. coli codon-optimized DNA accounting
    dna_signal = "".join(ECOLI_CODONS.get(aa, "NNN") for aa in signal_seq)
    dna_mature = "".join(ECOLI_CODONS.get(aa, "NNN") for aa in mature_fusion)
    stop_codon = "TAA"
    full_dna = dna_signal + dna_mature + stop_codon

    found_sites = [name for name, site in RESTRICTION_SITES.items() if site in full_dna]

    # Steric display feasibility assessment
    insert_aa = len(pep_clean) + len(lnk_clean)
    if sc["short_code"] == "pVIII":
        if insert_aa > sc["max_wt_insert_aa"]:
            disp_risk = "HIGH RISK (Wild-Type pVIII)"
            disp_msg = (
                f"Insert + linker is {insert_aa} aa (>{sc['max_wt_insert_aa']} aa limit for uniform wild-type pVIII). "
                "Direct type-8 cloning frequently fails virion assembly due to steric clash. "
                "Use Phagemid-Assisted Hybrid Display (type 8+8), engineered pVIII, or switch to pIII."
            )
        else:
            disp_risk = "MODERATE / COMPATIBLE (Check Folding)"
            disp_msg = (
                f"Insert + linker is {insert_aa} aa (<= {sc['max_wt_insert_aa']} aa). "
                "More compatible with WT pVIII, though assembly and display efficiency still require wet-lab verification."
            )
    else:
        disp_risk = "COMPATIBLE SCAFFOLD (Low-Copy pIII)"
        disp_msg = (
            f"Insert + linker is {insert_aa} aa on pIII (~3–5 copies/virion). "
            "pIII tolerates large inserts well; verify infectivity and folding experimentally."
        )

    length_breakdown = (
        f"Mature protein = {len(mature_fusion)} aa ({len(pep_clean)} peptide + {len(lnk_clean)} linker + "
        f"{len(mature_coat)} {sc['short_code']}) -> {len(dna_mature)} bp coding"
        + (f" + {len(signal_seq)} aa signal leader ({len(dna_signal)} bp)" if include_signal else " + 0 bp signal leader")
        + f" + 3 bp stop codon (TAA) = {len(full_dna)} bp total cloning DNA"
    )

    return {
        "scaffold_name": scaffold_name,
        "scaffold_code": sc["short_code"],
        "scaffold_notes": sc["notes"],
        "peptide": pep_clean,
        "peptide_provenance": peptide_provenance,
        "linker": lnk_clean if lnk_clean else "None",
        "include_signal": include_signal,
        "insert_aa_length": insert_aa,
        "aa_length": len(mature_fusion),
        "signal_aa_length": len(signal_seq),
        "precursor_aa_length": len(full_precursor),
        "mature_coding_bp": len(dna_mature),
        "signal_bp": len(dna_signal),
        "stop_codon_bp": 3,
        "dna_length_bp": len(full_dna),
        "length_breakdown": length_breakdown,
        "display_risk_level": disp_risk,
        "display_feasibility": disp_msg,
        "mw_kda": round(pa.molecular_weight() / 1000.0, 2),
        "pI": round(pa.isoelectric_point(), 2),
        "charge_pH_6_5": round(pa.charge_at_pH(6.5), 2),
        "charge_pH_7_4": round(pa.charge_at_pH(7.4), 2),
        "instability_index": instab,
        "stability_label": stab_label,
        "gravy": round(pa.gravy(), 3),
        "dna_gc_percent": calc_gc_percent(full_dna),
        "internal_restriction_sites": found_sites if found_sites else ["None detected (EcoRI, BamHI, HindIII, NdeI, XhoI, NcoI)"],
        "codon_opt_dna": full_dna,
        "colabfold_fasta": f">{sc['short_code']}_{pep_clean}_Mature_Protein_{len(mature_fusion)}aa\n{mature_fusion}\n",
        "dna_fasta": (
            f">{sc['short_code']}_{pep_clean}_EcoliOpt_DNA_{len(full_dna)}bp_"
            f"{'WithSignal' if include_signal else 'MatureOnly'}\n{full_dna}\n"
        ),
    }


# ------------------------------------------------------------------------------
# 7. PRIMER3 GC-OPTIMIZED PCR DESIGNER
# ------------------------------------------------------------------------------
def design_pcr_primers(
    seq_id: str,
    dna_seq: str,
    min_prod: int = 120,
    max_prod: int = 380,
    opt_tm: float = 62.0,
    num_return: int = 3,
):
    clean = re.sub(r"[^ACGTacgt]", "", dna_seq or "").upper()
    if len(clean) < min_prod:
        return pd.DataFrame(), f"DNA template is too short ({len(clean)} bp). Provide at least {min_prod} bp."

    seq_args = {"SEQUENCE_ID": seq_id, "SEQUENCE_TEMPLATE": clean}
    global_args = {
        "PRIMER_OPT_SIZE": 20,
        "PRIMER_MIN_SIZE": 18,
        "PRIMER_MAX_SIZE": 25,
        "PRIMER_OPT_TM": float(opt_tm),
        "PRIMER_MIN_TM": float(opt_tm) - 3.0,
        "PRIMER_MAX_TM": float(opt_tm) + 3.0,
        "PRIMER_MIN_GC": 40.0,
        "PRIMER_MAX_GC": 70.0,
        "PRIMER_PRODUCT_SIZE_RANGE": [[int(min_prod), int(max_prod)]],
        "PRIMER_NUM_RETURN": int(num_return),
    }

    design_fn = getattr(primer3.bindings, "design_primers", primer3.bindings.designPrimers)
    res = design_fn(seq_args, global_args)
    n_found = res.get("PRIMER_PAIR_NUM_RETURNED", 0)
    if n_found == 0:
        return pd.DataFrame(), "No valid primer pairs found under current Tm/amplicon constraints. Try widening Max Amplicon or lowering Optimal Tm."

    rows = []
    for i in range(n_found):
        rows.append({
            "Target": seq_id,
            "Pair": i + 1,
            "Forward_5to3": res[f"PRIMER_LEFT_{i}_SEQUENCE"],
            "Reverse_5to3": res[f"PRIMER_RIGHT_{i}_SEQUENCE"],
            "Fwd_Tm_C": round(res[f"PRIMER_LEFT_{i}_TM"], 1),
            "Rev_Tm_C": round(res[f"PRIMER_RIGHT_{i}_TM"], 1),
            "Fwd_GC_%": round(res[f"PRIMER_LEFT_{i}_GC_PERCENT"], 1),
            "Rev_GC_%": round(res[f"PRIMER_RIGHT_{i}_GC_PERCENT"], 1),
            "Amplicon_bp": res[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"],
            "Specificity_Status": "Single-template only — verify on NCBI Primer-BLAST",
        })
    return pd.DataFrame(rows), None
import urllib.parse
import requests
import pandas as pd
import primer3
from Bio import Entrez, SeqIO
from Bio.Align import PairwiseAligner
from Bio.SeqUtils.ProtParam import ProteinAnalysis

REQUEST_DELAY = 0.38

# ------------------------------------------------------------------------------
# CURATED BIOLOGICAL REFERENCE PANELS
# ------------------------------------------------------------------------------
WAKE_AND_LYSE_GENES = [
    {"locus": "pae:PA3186", "gene": "oprB",  "category": "Wake-Up Entry",       "substrate": "Glucose / Mannitol",  "role": "Outer Membrane Carbohydrate Porin"},
    {"locus": "pae:PA2341", "gene": "mtlK*", "category": "Wake-Up Transport",   "substrate": "Mannitol",            "role": "Mannitol ABC Transporter ATP-binding"},
    {"locus": "pae:PA2342", "gene": "mtlD",  "category": "Wake-Up Catabolism",  "substrate": "Mannitol",            "role": "Mannitol Dehydrogenase"},
    {"locus": "pae:PA1183", "gene": "dctA",  "category": "Wake-Up Transport",   "substrate": "Fumarate",            "role": "C4-Dicarboxylate Transporter"},
    {"locus": "pae:PA5015", "gene": "aceE",  "category": "Wake-Up Catabolism",  "substrate": "Pyruvate",            "role": "Pyruvate Dehydrogenase E1"},
    {"locus": "pae:PA5302", "gene": "dadX",  "category": "Wake-Up Catabolism",  "substrate": "L-Alanine",           "role": "Catabolic Alanine Racemase"},
    {"locus": "pae:PA5304", "gene": "dadA",  "category": "Wake-Up Catabolism",  "substrate": "L-Alanine",           "role": "D-Amino Acid Dehydrogenase -> Pyruvate"},
    {"locus": "pae:PA4463", "gene": "hpf",   "category": "Persister Dormancy",  "substrate": "Ribosome (100S)",     "role": "Ribosome Hibernation Promoting Factor"},
    {"locus": "pae:PA3049", "gene": "rmf",   "category": "Persister Dormancy",  "substrate": "Ribosome (100S)",     "role": "Ribosome Modulation Factor"},
    {"locus": "pae:PA4943", "gene": "hflX",  "category": "Persister Awakening", "substrate": "Ribosome Recovery",   "role": "Ribosome-Splitting / Recycling GTPase"},
]

# Mature N-terminal / display-ready reference domains of M13 bacteriophage coat proteins
M13_COAT_SCAFFOLDS = {
    "M13 pVIII (Major Coat — High-Copy ~2,700 copies/phage)": {
        "signal_leader": "MKKSLVLKASVAVATLVPMLSFAA",
        "mature_seq": "AEGDDPAKAAFNSLQASATEYIGYAWAMVVVIVGATIGIKLFKKFTSKAS",
        "notes": "Ideal for high-density tumor antigen or short peptide (<=8–12 aa) display on the phage body.",
    },
    "M13 pIII N1-N2 Tip Domain (Minor Coat — 3–5 copies/phage)": {
        "signal_leader": "MKKLLFAIPLVVPFYSHS",
        "mature_seq": "AETVESCLAKPHTENSFTNVWKDDKTLDRYANYEGCLWNATGVVVCTGDETQCYGTWVPIGLAIPENEGGGSEGGGSEGGGSEGGGTKPPEYGDTPIPGYTYINPLDGTYPPGTEQNPANPNPSLEESQPLNTFMFQNNRFRNRQGALTVYTGTVTQGTDPVKTYYQYTPVSSKAMYDAYWNGKFRDCAFHSGFNEDPFVCEYQGQSSDLPQPPVNAGGGSGGGSGGGSEGGGSEGGGSEGGGSEGGGSGGGSGSGDFDYEKMANANKGAMTENADENALQSDAKGKLDSVATDYGAAIDGFIGDVSGLANGNGATGDFAGSNSQMAQVGDGDNSPLMNNFRQYLPSLPQSVECRPFVFSAGKPYEFSIDCDKINLFRGVFAFLLYVATFMYVFSTFANILRNKES",
        "notes": "Tolerates larger tumor-homing ligands, scFvs, and cyclic RGD motifs at the N-terminus for receptor-mediated cancer entry.",
    },
}

TUMOR_PEPTIDE_PRESETS = {
    "RGD4C (αvβ3 / αvβ5 Integrin — Classic AAVP)": "ACDCRGDCFCG",
    "iRGD (Tumor-Penetrating Integrin + NRP-1)": "CRGDKGPDC",
    "NGR (CD13 Tumor Vasculature Homing)": "CNGRC",
    "KCCYSL (HER2 Breast/Ovarian Cancer Binder)": "KCCYSL",
    "GE11 (EGFR Solid Tumor Binder)": "YHWYGYTPQNVI",
    "LyP-1 (Tumor Lymphatics & Macrophages)": "CGNKRTRGC",
    "Custom Peptide Sequence": "",
}

LINKERS = {
    "(GGGGS)3 — Flexible Gly-Ser": "GGGGSGGGGSGGGGS",
    "GGGGS — Short Flexible": "GGGGS",
    "EAAAK — Rigid Alpha-Helical": "EAAAK",
    "GGGS — Minimal Spacer": "GGGS",
    "None (Direct Fusion)": "",
}

# Preferred high-expression E. coli K-12 codons
ECOLI_CODON_TABLE = {
    "A": "GCG", "C": "TGC", "D": "GAT", "E": "GAA", "F": "TTC",
    "G": "GGC", "H": "CAT", "I": "ATT", "K": "AAA", "L": "CTG",
    "M": "ATG", "N": "AAC", "P": "CCG", "Q": "CAG", "R": "CGT",
    "S": "AGC", "T": "ACC", "V": "GTG", "W": "TGG", "Y": "TAT",
    "*": "TAA",
}


# ------------------------------------------------------------------------------
# HELPER FUNCTIONS
# ------------------------------------------------------------------------------
def _safe_get(url, params=None, headers=None, timeout=25):
    time.sleep(REQUEST_DELAY)
    r = requests.get(url, params=params, headers=headers, timeout=timeout)
    r.raise_for_status()
    return r


def _as_list(obj):
    if obj is None:
        return []
    return obj if isinstance(obj, list) else [obj]


def _clean_dna(seq):
    return re.sub(r"[^ACGTNacgtn]", "", seq).upper()


def _clean_aa(seq):
    valid = set("ACDEFGHIKLMNPQRSTVWY")
    return "".join(ch for ch in seq.upper() if ch in valid)


def df_to_md(df):
    if df is None or df.empty:
        return "_No records returned._"
    try:
        return df.to_markdown(index=False)
    except Exception:
        return df.to_string(index=False)


# ------------------------------------------------------------------------------
# MODULE 1: NCBI DATASETS v2 + TAXONOMY + BACDIVE v2 (ORGANISM ATLAS)
# ------------------------------------------------------------------------------
def fetch_ncbi_genome_summary(organism_name, email="opus.research@example.com"):
    """Fetch genome size, GC%, accession, taxonomy, and assembly stats via NCBI Datasets v2."""
    Entrez.email = email or "opus.research@example.com"
    result = {
        "organism": organism_name,
        "tax_id": "N/A",
        "lineage": "N/A",
        "accession": "N/A",
        "genome_mb": None,
        "gc_percent": None,
        "assembly_level": "N/A",
        "gene_count": None,
        "recent_assemblies": pd.DataFrame(),
    }

    # 1) Resolve Taxonomy ID via Entrez
    try:
        time.sleep(REQUEST_DELAY)
        h = Entrez.esearch(db="taxonomy", term=organism_name, retmax=1)
        rec = Entrez.read(h)
        h.close()
        if rec.get("IdList"):
            tax_id = rec["IdList"][0]
            result["tax_id"] = tax_id
            time.sleep(REQUEST_DELAY)
            fh = Entrez.efetch(db="taxonomy", id=tax_id, retmode="xml")
            tax_rec = Entrez.read(fh)
            fh.close()
            if tax_rec:
                result["lineage"] = tax_rec[0].get("Lineage", "N/A")
                result["organism"] = tax_rec[0].get("ScientificName", organism_name)
    except Exception:
        pass

    # 2) Query NCBI Datasets v2 REST API
    query_key = result["tax_id"] if result["tax_id"] != "N/A" else urllib.parse.quote(organism_name)
    base_url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{query_key}/dataset_report"
    reports = []
    for params in ({"filters.reference_only": "true", "page_size": 5}, {"page_size": 5}):
        try:
            data = _safe_get(base_url, params=params).json()
            reports = data.get("reports", [])
            if reports:
                break
        except Exception:
            continue

    if reports:
        top = reports[0]
        stats = top.get("assembly_stats", {})
        info = top.get("assembly_info", {})
        ann = top.get("annotation_info", {}).get("stats", {}).get("gene_counts", {})
        seq_len = stats.get("total_sequence_length")
        result["accession"] = top.get("accession", "N/A")
        result["genome_mb"] = round(int(seq_len) / 1e6, 2) if seq_len else None
        result["gc_percent"] = round(float(stats["gc_percent"]), 1) if stats.get("gc_percent") is not None else None
        result["assembly_level"] = info.get("assembly_level", "N/A")
        result["gene_count"] = ann.get("total")

        rows = []
        for rep in reports[:5]:
            st = rep.get("assembly_stats", {})
            inf = rep.get("assembly_info", {})
            org = rep.get("organism", {})
            sl = st.get("total_sequence_length")
            rows.append({
                "Accession": rep.get("accession", ""),
                "Strain / Name": org.get("infraspecific_names", {}).get("strain") or org.get("organism_name", ""),
                "Level": inf.get("assembly_level", ""),
                "Size_Mbp": round(int(sl) / 1e6, 2) if sl else None,
                "GC_%": round(float(st["gc_percent"]), 1) if st.get("gc_percent") is not None else None,
                "Release_Date": inf.get("release_date", ""),
            })
        result["recent_assemblies"] = pd.DataFrame(rows)

    return result


def fetch_bacdive_profile(organism_name):
    """Fetch open BacDive API v2 bacterial/archaeal physiology, media, nutrition & safety."""
    profile = {
        "found": False,
        "bacdive_id": "N/A",
        "strain_designation": "N/A",
        "gram_stain": "N/A",
        "cell_shape": "N/A",
        "motility": "N/A",
        "oxygen_tolerance": "N/A",
        "spore_formation": "N/A",
        "biosafety_level": "N/A",
        "optimal_temp_c": "N/A",
        "optimal_ph": "N/A",
        "culture_media": [],
        "carbon_substrates": [],
        "isolation_sources": [],
    }

    tokens = [t for t in re.split(r"\s+", organism_name.strip()) if t]
    if not tokens:
        return profile

    genus = urllib.parse.quote(tokens[0])
    species = urllib.parse.quote(tokens[1]) if len(tokens) >= 2 else ""
    taxon_url = f"https://api.bacdive.dsmz.de/v2/taxon/{genus}/{species}" if species else f"https://api.bacdive.dsmz.de/v2/taxon/{genus}"

    try:
        r = _safe_get(taxon_url, headers={"Accept": "application/json"})
        data = r.json()
        ids = data.get("results", [])
        if not ids:
            return profile

        # Fetch up to 3 strains and pick the richest (preferring type strain)
        sample_ids = ";".join(str(x) for x in ids[:3])
        detail = _safe_get(f"https://api.bacdive.dsmz.de/v2/fetch/{sample_ids}", headers={"Accept": "application/json"}).json()
        results_dict = detail.get("results", {})
        if not results_dict:
            return profile

        records = list(results_dict.values())
        chosen = records[0]
        for rec in records:
            tax_sec = rec.get("Name and taxonomic classification", {})
            if str(tax_sec.get("type strain", "")).lower() in ("yes", "true"):
                chosen = rec
                break

        profile["found"] = True
        gen_sec = chosen.get("General", {})
        profile["bacdive_id"] = str(gen_sec.get("BacDive-ID", ids[0]))

        tax_sec = chosen.get("Name and taxonomic classification", {})
        profile["strain_designation"] = str(tax_sec.get("strain designation", "Type / Reference Strain"))

        # Morphology
        morph = chosen.get("Morphology", {})
        for cm in _as_list(morph.get("cell morphology")):
            if isinstance(cm, dict):
                if profile["gram_stain"] == "N/A" and cm.get("gram stain"):
                    profile["gram_stain"] = f"Gram-{cm['gram stain']}"
                if profile["cell_shape"] == "N/A" and cm.get("cell shape"):
                    profile["cell_shape"] = str(cm["cell shape"])
                if profile["motility"] == "N/A" and cm.get("motility") is not None:
                    profile["motility"] = "Motile" if str(cm["motility"]).lower() in ("yes", "true") else "Non-motile"

        # Culture & Growth Conditions
        cult = chosen.get("Culture and growth conditions", {})
        media_set = []
        for m in _as_list(cult.get("culture medium")):
            if isinstance(m, dict) and m.get("name"):
                name = str(m["name"]).strip()
                if name not in media_set:
                    media_set.append(name)
        profile["culture_media"] = media_set[:8]

        temps = []
        for t in _as_list(cult.get("culture temp")):
            if isinstance(t, dict) and t.get("temperature"):
                kind = t.get("type", "")
                val = str(t["temperature"])
                if kind == "optimum":
                    profile["optimal_temp_c"] = f"{val} °C"
                temps.append(f"{val} °C")
        if profile["optimal_temp_c"] == "N/A" and temps:
            profile["optimal_temp_c"] = temps[0]

        for p in _as_list(cult.get("culture pH")):
            if isinstance(p, dict) and p.get("pH"):
                if p.get("type") == "optimum" or profile["optimal_ph"] == "N/A":
                    profile["optimal_ph"] = str(p["pH"])

        # Physiology & Metabolism
        phys = chosen.get("Physiology and metabolism", {})
        for ox in _as_list(phys.get("oxygen tolerance")):
            if isinstance(ox, dict) and ox.get("oxygen tolerance"):
                profile["oxygen_tolerance"] = str(ox["oxygen tolerance"])
                break

        for sp in _as_list(phys.get("spore formation")):
            if isinstance(sp, dict) and sp.get("spore formation") is not None:
                profile["spore_formation"] = "Spore-forming" if str(sp["spore formation"]).lower() in ("yes", "true") else "Non-spore-forming"
                break

        substrates = []
        for met in _as_list(phys.get("metabolite utilization")):
            if isinstance(met, dict) and str(met.get("utilization activity", "")).strip() in ("+", "positive"):
                sub = met.get("metabolite")
                if sub and sub not in substrates:
                    substrates.append(str(sub))
        profile["carbon_substrates"] = substrates[:18]

        # Safety Information
        safety = chosen.get("Safety information", {})
        for rk in _as_list(safety.get("risk assessment")):
            if isinstance(rk, dict) and rk.get("biosafety level"):
                profile["biosafety_level"] = f"BSL-{rk['biosafety level']}"
                break

        # Isolation / Habitat
        iso = chosen.get("Isolation, sampling and environmental information", {})
        sources = []
        for s in _as_list(iso.get("isolation")):
            if isinstance(s, dict) and s.get("sample type/isolated from"):
                val = str(s["sample type/isolated from"])
                if val not in sources:
                    sources.append(val)
        profile["isolation_sources"] = sources[:6]

    except Exception:
        pass

    return profile


# ------------------------------------------------------------------------------
# MODULE 2: KEGG PATHWAYS & WAKE-AND-LYSE CONSERVATION MATRIX
# ------------------------------------------------------------------------------
def fetch_kegg_organism_pathways(organism_name, max_pathways=15):
    """Find matching KEGG genomes and list top metabolic pathways for any organism."""
    clean_q = urllib.parse.quote_plus(" ".join(organism_name.strip().split()[:2]))
    orgs = {}
    try:
        txt = _safe_get(f"https://rest.kegg.jp/find/genome/{clean_q}").text.strip()
        for line in txt.splitlines():
            parts = line.split("\t")
            if len(parts) >= 2:
                right = parts[1].strip()
                code = re.split(r"[,;\s]+", right)[0].strip()
                if re.fullmatch(r"[a-z]{3,4}", code):
                    orgs[code] = right.split(";", 1)[1].strip() if ";" in right else right
    except Exception:
        return {}, pd.DataFrame()

    if not orgs:
        return {}, pd.DataFrame()

    first_code = next(iter(orgs.keys()))
    rows = []
    try:
        ptxt = _safe_get(f"https://rest.kegg.jp/list/pathway/{first_code}").text.strip()
        for line in ptxt.splitlines()[:max_pathways]:
            if "\t" in line:
                pid, pname = line.split("\t", 1)
                rows.append({"Pathway_ID": pid.replace("path:", ""), "Pathway_Name": pname.split(" - ")[0]})
    except Exception:
        pass

    return orgs, pd.DataFrame(rows)


def run_wake_and_lyse_conservation():
    """Run live cross-strain KEGG conservation across all complete P. aeruginosa genomes."""
    orgs, _ = fetch_kegg_organism_pathways("Pseudomonas aeruginosa", max_pathways=1)
    total = len(orgs)
    if total == 0:
        return 0, pd.DataFrame()

    locus_query = "+".join(g["locus"] for g in WAKE_AND_LYSE_GENES)
    ko_map_text = _safe_get(f"https://rest.kegg.jp/link/ko/{locus_query}").text.strip()
    locus_to_ko = {}
    for line in ko_map_text.splitlines():
        if "\t" in line:
            gid, kid = line.split("\t")
            locus_to_ko[gid] = kid

    rows = []
    for g in WAKE_AND_LYSE_GENES:
        ko_id = locus_to_ko.get(g["locus"], "N/A")
        present = set()
        missing = []
        if ko_id != "N/A":
            ktxt = _safe_get(f"https://rest.kegg.jp/link/genes/{ko_id}").text.strip()
            for line in ktxt.splitlines():
                if "\t" in line:
                    _, og = line.split("\t")
                    code = og.split(":")[0]
                    if code in orgs:
                        present.add(code)
            missing = sorted(set(orgs.keys()) - present)
            pct = round((len(present) / total) * 100, 1)
        else:
            pct = 0.0

        status = "Conserved" if pct == 100.0 else (f"Missing in {', '.join(missing[:3])}" if missing else "Partial")
        rows.append({
            "Substrate": g["substrate"],
            "Gene": g["gene"],
            "PAO1_Locus": g["locus"].replace("pae:", ""),
            "Category": g["category"],
            "Pathway_Role": g["role"],
            "KEGG_KO": ko_id.replace("ko:", ""),
            "Strains": f"{len(present)}/{total}",
            "Conservation_%": pct,
            "Status": status,
        })

    return total, pd.DataFrame(rows)


# ------------------------------------------------------------------------------
# MODULE 3: PHAGE SAFETY, LIFECYCLE & COCKTAIL COMPATIBILITY SCANNER
# ------------------------------------------------------------------------------
def search_genbank_phages(host_keyword="Pseudomonas", retmax=10, email="opus.research@example.com"):
    Entrez.email = email or "opus.research@example.com"
    term = f'("{host_keyword} phage"[Title] OR "{host_keyword} virus"[Title]) AND "complete genome"[Title] AND 20000:320000[SLEN] NOT "prophage"[Title]'
    try:
        time.sleep(REQUEST_DELAY)
        h = Entrez.esearch(db="nuccore", term=term, retmax=retmax)
        rec = Entrez.read(h)
        h.close()
        ids = rec.get("IdList", [])
        if not ids:
            return pd.DataFrame()
        time.sleep(REQUEST_DELAY)
        sh = Entrez.esummary(db="nuccore", id=",".join(ids))
        sums = Entrez.read(sh)
        sh.close()
        rows = [{
            "Accession": s.get("Caption", ""),
            "Length_bp": int(s.get("Length", 0)),
            "CreateDate": s.get("CreateDate", ""),
            "Title": s.get("Title", ""),
        } for s in sums]
        return pd.DataFrame(rows)
    except Exception:
        return pd.DataFrame()


def scan_phage_genbank(accession, email="opus.research@example.com"):
    """Download a GenBank phage record, scan for lysogeny/AMR/toxin red flags, and map functional modules."""
    Entrez.email = email or "opus.research@example.com"
    time.sleep(REQUEST_DELAY)
    handle = Entrez.efetch(db="nuccore", id=accession.strip(), rettype="gb", retmode="text")
    raw_gb = handle.read()
    handle.close()
    record = SeqIO.read(io.StringIO(raw_gb), "genbank")

    seq_str = str(record.seq).upper()
    gc_pct = round(((seq_str.count("G") + seq_str.count("C")) / len(seq_str)) * 100, 1) if seq_str else 0.0

    flags = {"integrase_lysogeny": [], "toxin_virulence": [], "amr_genes": []}
    useful = {"lysis_endolysin": [], "tail_fiber_rbp": [], "depolymerase": []}
    modules = []

    lys_kw = ("integrase", "excisionase", "repressor", "transposase", "recombinase", "cro", "antirepressor", "parb", "lysogeny")
    tox_kw = ("toxin", "hemolysin", "virulence", "shiga", "enterotoxin", "cytotoxin")
    amr_kw = ("beta-lactamase", "resistance", "efflux", "bla", "vanA", "mecA", "tetA", "aminoglycoside")
    lytic_kw = ("endolysin", "holin", "spanin", "lysozyme", "muramidase", "lysis")
    tail_kw = ("tail fiber", "tail spike", "receptor", "tail tubular", "tail protein", "baseplate")
    depol_kw = ("depolymerase", "pectate lyase", "hyaluronidase", "sialidase", "glycosyl hydrolase")
    rep_kw = ("polymerase", "helicase", "primase", "terminase", "ligase", "nuclease")
    struct_kw = ("capsid", "head", "portal", "scaffold", "sheath", "neck", "structural")

    cds_count = 0
    for feat in record.features:
        if feat.type != "CDS":
            continue
        cds_count += 1
        prod = " ".join(feat.qualifiers.get("product", ["hypothetical protein"]))
        prod_low = prod.lower()
        start = int(feat.location.start)
        end = int(feat.location.end)

        category = "Hypothetical / Other"
        if any(k in prod_low for k in lys_kw):
            flags["integrase_lysogeny"].append(prod)
            category = "Safety Red Flag (Lysogeny)"
        elif any(k in prod_low for k in tox_kw):
            flags["toxin_virulence"].append(prod)
            category = "Safety Red Flag (Toxin)"
        elif any(k in prod_low for k in amr_kw):
            flags["amr_genes"].append(prod)
            category = "Safety Red Flag (AMR)"
        elif any(k in prod_low for k in depol_kw):
            useful["depolymerase"].append(prod)
            category = "Depolymerase"
        elif any(k in prod_low for k in lytic_kw):
            useful["lysis_endolysin"].append(prod)
            category = "Lysis Cassette"
        elif any(k in prod_low for k in tail_kw):
            useful["tail_fiber_rbp"].append(prod)
            category = "Tail Fiber / RBP"
        elif any(k in prod_low for k in struct_kw):
            category = "Structural / Capsid"
        elif any(k in prod_low for k in rep_kw):
            category = "DNA Replication / Packaging"

        modules.append({
            "Product": prod[:75],
            "Category": category,
            "Start_bp": start,
            "End_bp": end,
            "Length_bp": end - start,
        })

    # Determine safety verdict
    has_lys = len(flags["integrase_lysogeny"]) > 0
    has_tox = len(flags["toxin_virulence"]) > 0
    has_amr = len(flags["amr_genes"]) > 0
    if not has_lys and not has_tox and not has_amr:
        lifecycle = "Putative Obligate Lytic (Clean Therapeutic Candidate)"
    elif has_lys:
        lifecycle = "Caution — Lysogeny/Temperate Marker Detected"
    else:
        lifecycle = "Caution — Toxin or AMR Annotation Detected"

    return {
        "accession": record.id,
        "description": record.description,
        "length_bp": len(seq_str),
        "gc_percent": gc_pct,
        "cds_count": cds_count,
        "lifecycle": lifecycle,
        "flags": flags,
        "useful": useful,
        "modules_df": pd.DataFrame(modules),
        "fasta": f">{record.id} {record.description}\n{seq_str}\n",
    }


# ------------------------------------------------------------------------------
# MODULE 4: SEQUENCE ALIGNMENT & SIDE-BY-SIDE DIFFERENTIAL ENGINE
# ------------------------------------------------------------------------------
def fetch_fasta_by_accession(accession, email="opus.research@example.com", max_len=15000):
    """Fetch a DNA or protein FASTA sequence from NCBI GenBank (trimmed safely if huge for fast pairwise alignment)."""
    Entrez.email = email or "opus.research@example.com"
    acc = accession.strip()
    for db in ("nuccore", "protein"):
        try:
            time.sleep(REQUEST_DELAY)
            h = Entrez.efetch(db=db, id=acc, rettype="fasta", retmode="text")
            raw = h.read()
            h.close()
            rec = SeqIO.read(io.StringIO(raw), "fasta")
            seq_str = str(rec.seq).upper()
            truncated = len(seq_str) > max_len
            return {
                "id": rec.id,
                "description": rec.description,
                "seq": seq_str[:max_len],
                "full_length": len(seq_str),
                "truncated": truncated,
            }
        except Exception:
            continue
    return None


def compute_pairwise_identity_matrix(records):
    """Run Biopython global/semi-global pairwise alignment across 2–6 sequences."""
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 1.0
    aligner.mismatch_score = 0.0
    aligner.open_gap_score = -1.0
    aligner.extend_gap_score = -0.5

    names = [r["id"] for r in records]
    n = len(records)
    matrix = pd.DataFrame(index=names, columns=names, dtype=float)
    pair_details = []

    for i in range(n):
        matrix.iloc[i, i] = 100.0
        for j in range(i + 1, n):
            s1, s2 = records[i]["seq"], records[j]["seq"]
            # Cap length to 4,000 bp/aa for instant responsive browser execution
            s1_use, s2_use = s1[:4000], s2[:4000]
            aln = aligner.align(s1_use, s2_use)[0]
            aligned_len = max(len(s1_use), len(s2_use), 1)
            # Count exact matches from aligned coordinates
            matches = sum(
                1 for (a1, a2), (b1, b2) in zip(aln.aligned[0], aln.aligned[1])
                for c1, c2 in zip(s1_use[a1:a2], s2_use[b1:b2]) if c1 == c2
            )
            pct_id = round((matches / aligned_len) * 100, 2)
            matrix.iloc[i, j] = pct_id
            matrix.iloc[j, i] = pct_id
            pair_details.append({
                "Seq_A": names[i],
                "Seq_B": names[j],
                "Identity_%": pct_id,
                "Compared_Len": aligned_len,
                "Preview": str(aln)[:420],
            })

    return matrix, pd.DataFrame(pair_details)


# ------------------------------------------------------------------------------
# MODULE 5: CANCER-PHAGE PEPTIDE & VECTOR SANDBOX (M13 FUSION + CODON OPT)
# ------------------------------------------------------------------------------
def engineer_cancer_phage_fusion(scaffold_key, peptide_seq, linker_seq, include_signal=True):
    """Build chimeric M13 coat fusion, compute pH 6.5 vs 7.4 biophysics, and E. coli codon-optimize."""
    scaffold = M13_COAT_SCAFFOLDS[scaffold_key]
    pep = _clean_aa(peptide_seq)
    lnk = _clean_aa(linker_seq)
    mature = scaffold["mature_seq"]
    leader = scaffold["signal_leader"] if include_signal else ""

    # Display fusion: [Signal Leader] + [Tumor-Homing Peptide] + [Linker] + [Mature Coat Protein]
    mature_fusion = f"{pep}{lnk}{mature}"
    full_construct = f"{leader}{mature_fusion}"

    pa = ProteinAnalysis(mature_fusion)
    mw_kda = round(pa.molecular_weight() / 1000.0, 2)
    pi_val = round(pa.isoelectric_point(), 2)
    charge_tumor = round(pa.charge_at_pH(6.5), 2)
    charge_blood = round(pa.charge_at_pH(7.4), 2)
    gravy = round(pa.gravy(), 3)
    instab = round(pa.instability_index(), 2)
    stability_label = "Stable (<40)" if instab < 40 else "Moderate/Unstable (>=40)"

    # E. coli codon optimization of full construct
    opt_dna = "".join(ECOLI_CODON_TABLE.get(aa, "NNN") for aa in full_construct) + "TAA"
    dna_gc = round(((opt_dna.count("G") + opt_dna.count("C")) / len(opt_dna)) * 100, 1) if opt_dna else 0.0

    # Check common cloning restriction sites (EcoRI, BamHI, HindIII, NdeI, XhoI)
    sites = {"EcoRI (GAATTC)": "GAATTC", "BamHI (GGATCC)": "GGATCC", "HindIII (AAGCTT)": "AAGCTT", "NdeI (CATATG)": "CATATG", "XhoI (CTCGAG)": "CTCGAG"}
    found_sites = [name for name, motif in sites.items() if motif in opt_dna]

    return {
        "scaffold_name": scaffold_key,
        "scaffold_notes": scaffold["notes"],
        "peptide": pep,
        "linker": lnk,
        "mature_fusion_aa": mature_fusion,
        "full_construct_aa": full_construct,
        "aa_length": len(mature_fusion),
        "mw_kda": mw_kda,
        "pI": pi_val,
        "charge_pH_6_5": charge_tumor,
        "charge_pH_7_4": charge_blood,
        "gravy": gravy,
        "instability_index": instab,
        "stability_label": stability_label,
        "codon_opt_dna": opt_dna,
        "dna_length_bp": len(opt_dna),
        "dna_gc_percent": dna_gc,
        "internal_restriction_sites": found_sites if found_sites else ["None (Clean for EcoRI/BamHI/HindIII/NdeI/XhoI)"],
        "colabfold_fasta": f">OPUS_M13_Fusion_{pep or 'WT'}\n{mature_fusion}\n",
        "dna_fasta": f">OPUS_M13_Fusion_{pep or 'WT'}_EcoliOptDNA\n{opt_dna}\n",
    }


# ------------------------------------------------------------------------------
# MODULE 6: PRIMER3 PCR DESIGNER (LIVE KEGG/GENBANK FETCH OR CUSTOM DNA)
# ------------------------------------------------------------------------------
def fetch_kegg_ntseq(kegg_locus):
    txt = _safe_get(f"https://rest.kegg.jp/get/{kegg_locus.strip()}/ntseq").text.strip()
    seq = "".join(line.strip().upper() for line in txt.splitlines() if not line.startswith(">"))
    return _clean_dna(seq)


def design_pcr_primers(seq_id, dna_seq, min_prod=150, max_prod=400, opt_tm=62.0, num_return=3):
    """Run Primer3 tuned for GC-rich bacterial genomes like P. aeruginosa (~66% GC) or phage DNA."""
    clean_seq = _clean_dna(dna_seq)
    if len(clean_seq) < 120:
        return pd.DataFrame(), "Template DNA must be at least 120 bp."

    gc_pct = round(((clean_seq.count("G") + clean_seq.count("C")) / len(clean_seq)) * 100, 1)
    design_fn = getattr(primer3, "design_primers", None) or primer3.bindings.designPrimers

    seq_args = {"SEQUENCE_ID": seq_id, "SEQUENCE_TEMPLATE": clean_seq}
    global_args = {
        "PRIMER_OPT_SIZE": 20,
        "PRIMER_MIN_SIZE": 18,
        "PRIMER_MAX_SIZE": 25,
        "PRIMER_OPT_TM": float(opt_tm),
        "PRIMER_MIN_TM": float(opt_tm - 4.0),
        "PRIMER_MAX_TM": float(opt_tm + 5.0),
        "PRIMER_MIN_GC": 40.0,
        "PRIMER_MAX_GC": 74.0,
        "PRIMER_PRODUCT_SIZE_RANGE": [[int(min_prod), int(max_prod)]],
        "PRIMER_NUM_RETURN": int(num_return),
    }

    res = design_fn(seq_args, global_args)
    count = res.get("PRIMER_PAIR_NUM_RETURNED", 0)
    if count == 0:
        return pd.DataFrame(), f"No primer pairs found (Template: {len(clean_seq)} bp, GC: {gc_pct}%). Try widening amplicon range."

    rows = []
    for i in range(count):
        rows.append({
            "Pair": i + 1,
            "Target": seq_id,
            "Fwd_Primer_5to3": res[f"PRIMER_LEFT_{i}_SEQUENCE"],
            "Rev_Primer_5to3": res[f"PRIMER_RIGHT_{i}_SEQUENCE"],
            "Fwd_Tm_C": round(res[f"PRIMER_LEFT_{i}_TM"], 1),
            "Rev_Tm_C": round(res[f"PRIMER_RIGHT_{i}_TM"], 1),
            "Fwd_GC_%": round(res[f"PRIMER_LEFT_{i}_GC_PERCENT"], 1),
            "Rev_GC_%": round(res[f"PRIMER_RIGHT_{i}_GC_PERCENT"], 1),
            "Amplicon_bp": res[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"],
            "Template_GC_%": gc_pct,
        })
    return pd.DataFrame(rows), None
