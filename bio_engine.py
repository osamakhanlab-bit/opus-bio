import datetime
import io
import re
import time
import urllib.parse
import pandas as pd
import primer3
import requests
from Bio import Align, Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

APP_NAME = "Gnoto"
APP_SUBTITLE = "Genome-Confirmed Ortholog & Pathway Verification Workbench"
GNOTO_VERSION = "2.0.0"
FORMER_NAME = "OPUS 1.6.3"
REQUEST_DELAY = 0.35

HEADERS = {
    "User-Agent": f"Gnoto-BioWorkbench/{GNOTO_VERSION} (Academic Research Tool; formerly OPUS)",
    "Accept": "application/json",
}

COMMON_ABBREV_MAP = {
    "p. aeruginosa": "Pseudomonas aeruginosa",
    "p aeruginosa": "Pseudomonas aeruginosa",
    "a. baumannii": "Acinetobacter baumannii",
    "a baumannii": "Acinetobacter baumannii",
    "a. baumani": "Acinetobacter baumannii",
    "a baumani": "Acinetobacter baumannii",
    "acinetobacter baumani": "Acinetobacter baumannii",
    "e. coli": "Escherichia coli",
    "e coli": "Escherichia coli",
    "k. pneumoniae": "Klebsiella pneumoniae",
    "k pneumoniae": "Klebsiella pneumoniae",
    "s. aureus": "Staphylococcus aureus",
    "s aureus": "Staphylococcus aureus",
    "m. tuberculosis": "Mycobacterium tuberculosis",
    "m tuberculosis": "Mycobacterium tuberculosis",
    "b. subtilis": "Bacillus subtilis",
    "b subtilis": "Bacillus subtilis",
    "s. enterica": "Salmonella enterica",
    "s enterica": "Salmonella enterica",
    "e. faecium": "Enterococcus faecium",
    "e. faecalis": "Enterococcus faecalis",
    "v. cholerae": "Vibrio cholerae",
    "h. pylori": "Helicobacter pylori",
}


# ------------------------------------------------------------------------------
# UTILITY HELPERS
# ------------------------------------------------------------------------------
def utc_now_str() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")


def safe_get(url: str, params: dict = None, expect_json: bool = False, timeout: int = 30):
    last_exc = None
    for attempt in range(2):
        time.sleep(REQUEST_DELAY if attempt == 0 else 1.2)
        r = requests.get(url, params=params, headers=HEADERS, timeout=timeout)
        if r.status_code >= 500 and attempt == 0:
            last_exc = requests.HTTPError(f"{r.status_code} Server Error", response=r)
            continue
        r.raise_for_status()
        return r.json() if expect_json else r.text.strip()
    raise last_exc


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


def resolve_organism_name(raw_query: str, email: str = "gnoto.research@example.com") -> str:
    """
    Normalizes common shorthand/typos (e.g. 'A. Baumani' -> 'Acinetobacter baumannii')
    and resolves the canonical scientific name via NCBI Taxonomy when possible.
    """
    cleaned = re.sub(r"\s+", " ", (raw_query or "").strip())
    if not cleaned:
        return ""
    low = cleaned.lower()
    if low in COMMON_ABBREV_MAP:
        return COMMON_ABBREV_MAP[low]

    try:
        Entrez.email = email or "gnoto.research@example.com"
        for term in (f"{cleaned}[Scientific Name]", cleaned):
            time.sleep(REQUEST_DELAY)
            h = Entrez.esearch(db="taxonomy", term=term, retmax=1)
            rec = Entrez.read(h)
            h.close()
            if rec.get("IdList"):
                tax_id = rec["IdList"][0]
                time.sleep(REQUEST_DELAY)
                fh = Entrez.efetch(db="taxonomy", id=tax_id, retmode="xml")
                trec = Entrez.read(fh)
                fh.close()
                if trec and trec[0].get("ScientificName"):
                    return str(trec[0]["ScientificName"])
    except Exception:
        pass
    return cleaned


# ------------------------------------------------------------------------------
# 1. NCBI DATASETS v2 & TAXONOMY ENGINE (WITH GENOME STRAIN PROVENANCE)
# ------------------------------------------------------------------------------
def fetch_ncbi_genome_summary(organism: str, email: str = "gnoto.research@example.com") -> dict:
    Entrez.email = email or "gnoto.research@example.com"
    retrieved = utc_now_str()
    query_org = resolve_organism_name(organism, email=email)
    result = {
        "organism": query_org,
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

    if not query_org:
        result["error"] = "Please enter an organism name."
        return result

    try:
        # Step 1: Resolve NCBI Taxonomy ID & Lineage
        time.sleep(REQUEST_DELAY)
        handle = Entrez.esearch(db="taxonomy", term=f"{query_org}[Scientific Name]", retmax=1)
        rec = Entrez.read(handle)
        handle.close()
        if not rec.get("IdList"):
            time.sleep(REQUEST_DELAY)
            handle = Entrez.esearch(db="taxonomy", term=query_org, retmax=1)
            rec = Entrez.read(handle)
            handle.close()
        if not rec.get("IdList"):
            result["error"] = f"No NCBI Taxonomy record found for '{organism}'."
            return result

        tax_id = rec["IdList"][0]
        result["tax_id"] = tax_id

        time.sleep(REQUEST_DELAY)
        th = Entrez.efetch(db="taxonomy", id=tax_id, retmode="xml")
        trec = Entrez.read(th)
        th.close()
        if trec:
            result["organism"] = trec[0].get("ScientificName", query_org)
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
            asm_info = top.get("assembly_info", {}) or {}
            asm_stats = top.get("assembly_stats", {}) or {}
            org_info = top.get("organism", {}) or {}
            infra = org_info.get("infraspecific_names", {}) or {}
            gene_counts = (top.get("annotation_info", {}) or {}).get("stats", {}).get("gene_counts", {}) or {}

            strain = (
                infra.get("strain")
                or infra.get("isolate")
                or (asm_info.get("biosample", {}) or {})
                .get("description", {})
                .get("organism", {})
                .get("infraspecific_names", {})
                .get("strain")
                or "Not specified"
            )
            total_bp = asm_stats.get("total_sequence_length")
            result["accession"] = acc
            result["genome_strain"] = strain
            result["biosample"] = (asm_info.get("biosample", {}) or {}).get("accession", "N/A")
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
# 2. BACDIVE API v2 (OPEN ACCESS — STRAIN-TAGGED PHENOTYPES FOR ANY BACTERIUM)
# ------------------------------------------------------------------------------
def _as_list(obj):
    if obj is None:
        return []
    return obj if isinstance(obj, list) else [obj]


def fetch_bacdive_profile(organism: str) -> dict:
    retrieved = utc_now_str()
    clean_org = organism.strip()
    out = {
        "found": False,
        "bacdive_id": "N/A",
        "strain_designation": "N/A",
        "is_type_strain": "Unknown",
        "species_name": clean_org,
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
        "carbon_substrates_all": [],
        "isolation_sources": [],
        "record_url": "",
        "retrieved_utc": retrieved,
    }

    parts = [p for p in clean_org.split() if p]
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
        out["species_name"] = tax.get("species", clean_org)
        out["is_type_strain"] = tax.get("type strain", "Unknown")
        ext_links = chosen_rec.get("External links", {}) or {}
        cc_nums = ext_links.get("culture collection no.", "")
        strain_desig = tax.get("strain designation", "")
        label_parts = [p for p in [strain_desig, cc_nums] if p]
        out["strain_designation"] = " / ".join(label_parts) if label_parts else f"BacDive {chosen_id}"

        morph = chosen_rec.get("Morphology", {}) or {}
        for cm in _as_list(morph.get("cell morphology")):
            if isinstance(cm, dict):
                if cm.get("gram stain") and out["gram_stain"] == "Not listed":
                    out["gram_stain"] = f"Gram-{cm['gram stain']}"
                if cm.get("cell shape") and out["cell_shape"] == "Not listed":
                    out["cell_shape"] = str(cm["cell shape"])
                if cm.get("motility") and out["motility"] == "Not listed":
                    out["motility"] = "Motile" if str(cm["motility"]).lower() == "yes" else f"Motility: {cm['motility']}"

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
        out["carbon_substrates_all"] = sorted(substrates)   # full list: used by the genotype-phenotype check
        out["carbon_substrates"] = sorted(substrates)[:25]  # display only (alphabetical cap)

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
# 3. UNIVERSAL KEGG REST ENGINE & WAKE-AND-LYSE KO CONSERVATION (ANY ORGANISM)
# ------------------------------------------------------------------------------
def fetch_kegg_organism_pathways(organism: str):
    orgs = {}
    pways_df = pd.DataFrame()
    try:
        clean_org = organism.strip()
        query = urllib.parse.quote(clean_org)
        text = safe_get(f"https://rest.kegg.jp/find/genome/{query}")
        for line in text.splitlines():
            cols = line.split("\t")
            if len(cols) >= 2:
                meta = cols[1]
                code = meta.split(",")[0].split(";")[0].strip()
                if code and len(code) <= 6 and code.islower() and code.isalpha():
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
    # Universal KEGG Orthologs (KO) — works across ANY bacterial species in KEGG
    ("Sodium Fumarate", "dctA", "ko:K11103", "Metabolite Uptake", "C4-dicarboxylate (fumarate/malate) uptake transporter"),
    ("Sodium Pyruvate", "aceE", "ko:K00163", "Central Metabolism", "Pyruvate dehydrogenase E1 entry into TCA cycle (aceE-type, Gram-negative route; many Gram-positives use pdhA/pdhB instead, see Alt_Route)"),
    ("L-Alanine", "dadX", "ko:K01775", "Amino-Acid Catabolism", "Alanine racemase (L-Ala -> D-Ala). NOTE: K01775 covers both the biosynthetic (alr) and catabolic (dadX) racemase, so KO presence does not prove the catabolic route; check which paralog the example locus is."),
    ("L-Alanine", "dadA", "ko:K00285", "Amino-Acid Catabolism", "D-amino acid dehydrogenase (D-Ala -> pyruvate)"),
    ("D-Mannitol", "mtlK", "ko:K10111", "Metabolite Uptake", "Mannitol/maltose ABC transporter ATP-binding subunit (K10111 is a MalK-type KO: a hit may be the MALTOSE transporter, so it does not prove mannitol uptake; many species import mannitol by a PTS instead, see Alt_Route)"),
    ("D-Mannitol", "mtlD", "ko:K00045", "Sugar-Alcohol Catabolism", "Mannitol-2-dehydrogenase (mannitol -> fructose). Other species use mannitol-1-phosphate 5-dehydrogenase after PTS uptake (see Alt_Route)."),
    ("Ribosome Dormancy", "hpf", "ko:K05808", "Ribosome Preservation", "Hibernation promoting factor: preserves/stabilizes ribosomes during starvation (NOT a simple wake switch)"),
    ("Ribosome Dormancy", "rmf", "ko:K03812", "Ribosome Preservation", "Ribosome modulation factor: auxiliary dormancy factor"),
    ("Ribosome Rescue", "hflX", "ko:K03665", "Ribosome Reactivation", "GTPase HflX: associated with splitting/rescuing hibernating 100S/70S ribosomes"),
]


# Other KEGG routes to the same substrate. The primary KO above follows the Pseudomonas route, so
# "KO absent" must never be read as "cannot use the substrate" (e.g. S. aureus uses pdhA/pdhB, not
# aceE; E. coli and S. aureus take up mannitol by a PTS and use mannitol-1-phosphate 5-dehydrogenase).
# Each entry: (KO, label, words that KEGG's definition of that KO must contain).
# These IDs are re-checked against KEGG by gnoto_verify.run_online (a wrong ID is reported there).
ALT_ROUTES = {
    "aceE": [("K00161", "pdhA (PDH E1 alpha)", ["pyruvate dehydrogenase"]),
             ("K00162", "pdhB (PDH E1 beta)", ["pyruvate dehydrogenase"])],
    "mtlK": [("K02800", "mtlA PTS mannitol EIIC", ["mannitol"])],
    "mtlD": [("K00009", "mtlD mannitol-1-phosphate 5-dehydrogenase", ["mannitol"])],
}


def alt_route_presence(gene: str, org_code_set: set, getter=None) -> dict:
    """For one gene, how many of the genomes carry ALL KOs of at least one alternative route entry.

    Returns {"label": str, "n": int, "total": int, "present": set, "kos": [..]}; n == 0 when the
    gene has no alternative route or KEGG is unreachable (never raises).
    """
    getter = getter or safe_get
    res = {"label": "", "n": 0, "total": len(org_code_set), "present": set(), "kos": []}
    routes = ALT_ROUTES.get(gene, [])
    if not routes:
        return res
    per_ko = []
    for ko, label, _words in routes:
        orgs = set()
        try:
            for ln in getter(f"https://rest.kegg.jp/link/genes/ko:{ko}").splitlines():
                parts = ln.split("\t")
                if len(parts) >= 2 and ":" in parts[1]:
                    code = parts[1].split(":")[0].strip()
                    if code in org_code_set:
                        orgs.add(code)
        except Exception:
            pass
        per_ko.append((ko, label, orgs))
    # genes with two subunits (pdhA + pdhB): the route counts only where every subunit is present
    present = set(org_code_set)
    for _ko, _label, orgs in per_ko:
        present &= orgs
    res.update({"label": " + ".join(f"{k} {l}" for k, l, _ in per_ko), "n": len(present),
                "present": present, "kos": [k for k, _, _ in per_ko]})
    return res


def kegg_locus_symbols(loci: list, getter=None) -> dict:
    """locus -> (symbol, definition) from KEGG's /list endpoint (up to 10 loci per call)."""
    getter = getter or safe_get
    out = {}
    loci = [l for l in loci if l]
    for i in range(0, len(loci), 10):
        chunk = loci[i:i + 10]
        try:
            txt = getter("https://rest.kegg.jp/list/" + "+".join(chunk))
        except Exception:
            continue
        for ln in txt.splitlines():
            parts = ln.split("\t")
            if len(parts) < 2:
                continue
            locus, rest = parts[0].strip(), parts[1].strip()
            sym, _, defn = rest.partition(";")
            out[locus] = (sym.strip(), (defn or rest).strip())
    return out


def pick_representative_locus(loci: list, gene: str, getter=None):
    """Choose which of an organism's loci for one KO actually is `gene`.

    One KO can cover several paralogs in the same genome (K01775 covers the biosynthetic
    racemase alr AND the catabolic dadX). KEGG returns them in an arbitrary order, so taking
    loci[0] can silently pick the wrong gene. Prefer a locus whose KEGG gene symbol or
    definition names the gene; fall back to the first locus and say so.

    Returns (locus, basis) where basis is 'symbol', 'definition', 'only_locus' or 'arbitrary'.
    """
    if not loci:
        return "Not found", "none"
    if len(loci) == 1:
        return loci[0], "only_locus"
    info = kegg_locus_symbols(loci, getter=getter)
    g = (gene or "").lower()
    for locus in loci:
        sym = (info.get(locus, ("", ""))[0] or "").lower()
        if g and g in [t.strip() for t in sym.split(",")]:
            return locus, "symbol"
    for locus in loci:
        if g and g in (info.get(locus, ("", ""))[1] or "").lower():
            return locus, "definition"
    return loci[0], "arbitrary"


def run_wake_and_lyse_conservation(organism: str = "Pseudomonas aeruginosa"):
    """
    Computes live KEGG Ortholog (KO) presence across complete genomes in KEGG
    for ANY queried organism. Also captures representative organism-specific KEGG loci
    for downstream Primer3 and cross-strain alignment.
    """
    clean_org = organism.strip()
    if not clean_org:
        return 0, pd.DataFrame(), {}

    query = urllib.parse.quote(clean_org)
    try:
        gtxt = safe_get(f"https://rest.kegg.jp/find/genome/{query}")
    except Exception:
        return 0, pd.DataFrame(), {}

    org_codes = []
    seen = set()
    for line in gtxt.splitlines():
        cols = line.split("\t")
        if len(cols) >= 2 and clean_org.lower() in cols[1].lower():
            code = cols[1].split(",")[0].split(";")[0].strip()
            if code and code.isalpha() and code.islower() and code not in seen:
                seen.add(code)
                org_codes.append(code)

    # Fallback: if exact species string had 0 matches, accept all KEGG hits returned for the query
    if not org_codes:
        for line in gtxt.splitlines():
            cols = line.split("\t")
            if len(cols) >= 2:
                code = cols[1].split(",")[0].split(";")[0].strip()
                if code and code.isalpha() and code.islower() and code not in seen:
                    seen.add(code)
                    org_codes.append(code)

    org_code_set = set(org_codes)
    total = len(org_code_set)
    if total == 0:
        return 0, pd.DataFrame(), {}

    rows = []
    gene_loci_map = {}  # gene -> list of organism-specific KEGG loci (e.g. ['abau:...', 'abn:...'])

    for substrate, gene, ko_id, cat, role in WAKE_TARGETS:
        present_orgs = set()
        matched_loci = []
        loci_by_org = {}          # org_code -> every locus KEGG links to this KO (paralogs included)
        try:
            links = safe_get(f"https://rest.kegg.jp/link/genes/{ko_id}")
            for ln in links.splitlines():
                parts = ln.split("\t")
                if len(parts) >= 2 and ":" in parts[1]:
                    locus = parts[1].strip()
                    org_code = locus.split(":")[0]
                    if org_code in org_code_set:
                        loci_by_org.setdefault(org_code, []).append(locus)
                        if org_code not in present_orgs:
                            present_orgs.add(org_code)
                            matched_loci.append(locus)
        except Exception:
            pass

        gene_loci_map[gene] = matched_loci
        n_hit = len(present_orgs)
        pct = round(100.0 * n_hit / total, 1)
        missing = sorted(org_code_set - present_orgs)
        first_locus = matched_loci[0] if matched_loci else "Not found"
        rep_org = first_locus.split(":")[0] if ":" in first_locus else ""
        rep_org_loci = loci_by_org.get(rep_org, [])
        # One KO can map to several genes in ONE genome (K01775 -> biosynthetic alr AND catabolic
        # dadX), so resolve which locus really is this gene instead of trusting KEGG's order.
        rep_locus, rep_basis = pick_representative_locus(rep_org_loci, gene) if rep_org_loci else (first_locus, "none")
        # Never truncate silently: show up to 5 codes, state the true total, and keep the FULL list in Missing_Strains.
        if len(missing) > 5:
            shown = f"{', '.join(missing[:5])} (+{len(missing) - 5} more; see Missing_Strains)"
        else:
            shown = ", ".join(missing)
        alt = alt_route_presence(gene, org_code_set)
        if n_hit == total:
            status, route_call = "Core in KEGG set (verify in clinical isolates)", "primary_present"
        elif n_hit == 0 and alt["n"] > 0:
            status = (f"Primary-route KO not found, but an alternative route is present in {alt['n']}/{total} "
                      f"genomes ({alt['label']}): substrate use still plausible")
            route_call = "alt_route_only"
        elif n_hit == 0:
            status = "KO not found in KEGG set (this route only; NOT proof the substrate cannot be used)"
            route_call = "no_route_found"
        else:
            status = f"Variable (missing in {len(missing)}/{total}: {shown})"
            route_call = "primary_variable"
        rows.append({
            "Organism": clean_org,
            "Substrate_or_Axis": substrate,
            "Gene": gene,
            "Example_Locus": rep_locus,
            "KO_ID": ko_id.replace("ko:", ""),
            "Category": cat,
            "Biological_Role": role,
            "Strains": f"{n_hit}/{total}",
            "Conservation_%": pct,
            "Status": status,
            "N_Loci_Example_Org": len(rep_org_loci),
            "All_Loci_Example_Org": ", ".join(rep_org_loci),
            "Locus_Choice_Basis": rep_basis,
            "Route_Call": route_call,
            "Alt_Route": alt["label"],
            "Alt_Route_Strains": f"{alt['n']}/{total}" if alt["label"] else "",
            "N_Missing": len(missing),
            "Missing_Strains": ", ".join(missing),
            "Evidence_Type": "KEGG KO presence (not phenotypic proof)",
            "Evidence_Strength": ("weak: MalK-type KO (K10111) also marks the MALTOSE transporter; use mtlD / PTS route for mannitol"
                                  if gene == "mtlK" else "standard"),
        })

    return total, pd.DataFrame(rows), gene_loci_map


def fetch_kegg_ntseq(kegg_locus: str) -> str:
    txt = safe_get(f"https://rest.kegg.jp/get/{kegg_locus.strip()}/ntseq")
    lines = [l.strip() for l in txt.splitlines() if l.strip() and not l.startswith(">")]
    return "".join(lines).upper()


def _kmers(seq: str, k: int = 8) -> set:
    return {seq[i:i + k] for i in range(max(len(seq) - k + 1, 0))}


def kmer_distance(a: str, b: str, k: int = 8) -> float:
    """1 - Jaccard similarity of k-mer sets: 0 = identical, 1 = nothing shared. Cheap, alignment-free."""
    ka, kb = _kmers(a, k), _kmers(b, k)
    if not ka or not kb:
        return 1.0
    return 1.0 - len(ka & kb) / len(ka | kb)


def select_diverse_records(records: list, n: int) -> list:
    """Greedy farthest-first choice of `n` records: keep the first as anchor, then repeatedly add the
    record whose nearest already-chosen neighbour is farthest. Identical sequences are never picked
    while a different one is available. Deterministic."""
    if n >= len(records) or n <= 0:
        return list(records)
    chosen = [0]
    while len(chosen) < n:
        best, best_d = None, -1.0
        for i in range(len(records)):
            if i in chosen:
                continue
            d = min(kmer_distance(records[i]["seq"], records[j]["seq"]) for j in chosen)
            if d > best_d:
                best, best_d = i, d
        chosen.append(best)
    return [records[i] for i in chosen]


def spread_sample(items: list, n: int) -> list:
    """n items spread evenly across a list (KEGG lists genomes by organism code, so the first few
    are often near-clonal lab strains)."""
    if n >= len(items):
        return list(items)
    step = (len(items) - 1) / (n - 1) if n > 1 else 0
    idx = sorted({round(i * step) for i in range(n)})
    return [items[i] for i in idx]


def fetch_kegg_ortholog_records(loci_list: list, max_count: int = 3, max_len: int = 4000,
                                diverse: bool = False, pool: int = 10) -> list:
    """Fetch nucleotide sequences for up to `max_count` KEGG loci for cross-strain alignment.

    diverse=True: sample `pool` loci spread across the whole list, fetch them, then keep the
    `max_count` most different from each other. Without it the first `max_count` loci are used,
    which for E. coli / S. aureus are near-identical strains (so every pair reads 100% identical).
    """
    if diverse and len(loci_list) > max_count:
        recs = fetch_kegg_ortholog_records(spread_sample(loci_list, max(pool, max_count)), max_count=10**6,
                                           max_len=max_len, diverse=False)
        out = select_diverse_records(recs, max_count)
        for r in out:
            r["selection"] = f"diverse: {max_count} of {len(recs)} sampled loci"
        return out
    records = []
    for locus in loci_list[:max_count]:
        try:
            seq = fetch_kegg_ntseq(locus)
            if seq:
                truncated = len(seq) > max_len
                comp_seq = seq[:max_len] if truncated else seq
                records.append({
                    "id": locus,
                    "description": f"KEGG ortholog {locus}",
                    "seq": comp_seq,
                    "full_length": len(seq),
                    "compared_length": len(comp_seq),
                    "truncated": truncated,
                    "db": "kegg",
                })
        except Exception:
            continue
    return records


# ------------------------------------------------------------------------------
# 4. PAIRWISE ALIGNMENT & MATRIX DIFF (WITH COVERAGE, GAPS & TRUNCATION GUARD)
# ------------------------------------------------------------------------------
def fetch_fasta_by_accession(acc: str, email: str = "gnoto.research@example.com", max_len: int = 4000):
    Entrez.email = email or "gnoto.research@example.com"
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


def classify_identity(id_a: str, id_b: str, ident: float, truncated: bool) -> str:
    """Honest wording for 100% identity. Identical sequence in DIFFERENT strains is normal for a
    conserved gene; it is only a duplicate when both entries are the same record."""
    if ident < 100.0:
        return "Distinct"
    if truncated:
        return "Identical compared prefix (TRUNCATED) - compare full length"
    if str(id_a).strip().lower() == str(id_b).strip().lower():
        return "DUPLICATE: same record entered twice"
    return ("Identical across different records (expected for a conserved gene; not a duplicate). "
            "Check flanking regions / whole genomes for strain-level variation")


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

            dup_flag = classify_identity(ra["id"], rb["id"], ident, trunc_a or trunc_b)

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
# 5. EVIDENCE-AWARE PHAGE SAFETY & MODULE SCANNER (ANY HOST)
# ------------------------------------------------------------------------------
# Rule table for the preliminary GenBank-text screen.
# Each rule: (regex, confidence, case_sensitive). Matching is on WORD BOUNDARIES, never raw
# substrings, so "antitoxin" no longer trips "toxin" and "paralog" no longer trips "parA".
#   specific = names a protein class that is a recognised marker of that risk
#   generic  = common word that often appears in harmless annotations (needs CARD/VFDB/BLAST)
# Generic hits are still reported (nothing is hidden) but are counted separately.
SAFETY_RULES = {
    "integrase_lysogeny": [
        (r"\bintegrases?\b", "specific", False),
        (r"\bexcisionases?\b", "specific", False),
        (r"\bci[- ]?(like )?repressor\b", "specific", False),
        (r"\bcro[- ]?(like )?repressor\b", "specific", False),
        (r"\bantirepressor\b", "specific", False),
        (r"\bprophage\b", "specific", False),
        (r"\blysogen(y|ic)\b", "specific", False),
        (r"\bpar[AB]\b", "generic", True),
        (r"\brepressor\b", "generic", False),
        (r"\btransposases?\b", "generic", False),
        (r"\brecombinases?\b", "generic", False),
    ],
    "toxin_virulence": [
        (r"(?<!anti)(?<!anti-)\b(exo|entero|cyto)?toxin\b", "specific", False),
        (r"\bhemolysin\b", "specific", False),
        (r"\bshiga\b", "specific", False),
        (r"\bsuperantigen\b", "specific", False),
        (r"\bleukocidin\b", "specific", False),
        (r"\bvirulence\b", "generic", False),
        (r"\badhesin\b", "generic", False),
    ],
    "amr_genes": [
        (r"\b(beta|\u03b2)-?lactamase\b", "specific", False),
        (r"\bcarbapenemase\b", "specific", False),
        (r"\bmec[AB]\b", "specific", True),
        (r"\bvan[ABHRSWXYZ]\b", "specific", True),
        (r"\baminoglycoside (acetyl|phospho|nucleotidyl)transferase\b", "specific", False),
        (r"\bchloramphenicol acetyltransferase\b", "specific", False),
        (r"\bdihydrofolate reductase\b", "generic", False),
        (r"\blactamase\b", "generic", False),
        (r"\befflux\b", "generic", False),
        (r"\bresistance\b", "generic", False),
        (r"\b(aminoglycoside|tetracycline|chloramphenicol|macrolide)\b", "generic", False),
    ],
}
_COMPILED_RULES = {
    fkey: [(re.compile(pat, 0 if cs else re.IGNORECASE), conf) for pat, conf, cs in rules]
    for fkey, rules in SAFETY_RULES.items()
}
# Kept for backward compatibility / display: the plain keyword names per class.
SAFETY_KEYWORDS = {
    fkey: [pat for pat, _, _ in rules] for fkey, rules in SAFETY_RULES.items()
}


def match_safety_rules(product: str) -> dict:
    """Return {flag_class: (matched_text_list, confidence)} for one GenBank product string.
    Confidence is 'specific' if ANY rule that fired is specific, else 'generic'."""
    out = {}
    # "toxin-antitoxin system" names a TA module (common in phages, not a virulence toxin).
    product = re.sub(r"toxin[\s/-]*antitoxin", "TA", product or "", flags=re.IGNORECASE)
    for fkey, rules in _COMPILED_RULES.items():
        hits, conf = [], "generic"
        for rx, c in rules:
            m = rx.search(product)
            if m:
                hits.append(m.group(0))
                if c == "specific":
                    conf = "specific"
        if hits:
            out[fkey] = (sorted(set(hits), key=str.lower), conf)
    return out


USEFUL_KEYWORDS = {
    "lysis_endolysin": ["endolysin", "lysozyme", "holin", "spanin", "muramidase", "lysis", "peptidoglycan hydrolase",
                        "amidase", "n-acetylmuramoyl", "lytic transglycosylase", "lysin"],
    "tail_fiber_rbp": ["tail fiber", "tail fibre", "tail spike", "tailspike", "receptor binding", "receptor-binding",
                       "baseplate", "tail protein", "tail tubular", "internal virion", "host specificity", "adhesin"],
    "depolymerase": ["depolymerase", "pectate lyase", "hyaluronidase", "sialidase", "glycosyl hydrolase"],
}


# Annotation-quality classifier. "Hypothetical" must also catch the many ways GenBank says "no function
# known" - otherwise the blind-spot percentage is badly under-counted.
_HYPO_STRICT = re.compile(r"hypothetical|uncharacteri[sz]ed|unknown function|unknown protein|"
                          r"\bDUF\s?\d+|domain of unknown function", re.IGNORECASE)
_HYPO_GENERIC = re.compile(r"^(putative|predicted|conserved|phage|viral|virion)?\s*(protein|orf)?\s*$|"
                           r"^(putative|predicted|conserved)\s+(phage\s+)?protein$|"
                           r"^(gp|orf|g)\s?-?\d+[a-z]?$|^orf\d*$|^phage protein$|"
                           r"^(putative|predicted)\s+(phage|viral)\s+protein$", re.IGNORECASE)


def classify_annotation(product: str) -> str:
    """Return 'unannotated' (no product qualifier), 'hypothetical' (explicit unknown function),
    'generic_unnamed' (gp12 / ORF5 / 'putative protein': named only by number) or 'named'."""
    if product is None or not str(product).strip():
        return "unannotated"
    p = str(product).strip()
    if _HYPO_STRICT.search(p):
        return "hypothetical"
    if _HYPO_GENERIC.match(p):
        return "generic_unnamed"
    return "named"


def search_genbank_phages(host_kw: str, retmax: int = 10, email: str = "gnoto.research@example.com") -> pd.DataFrame:
    Entrez.email = email or "gnoto.research@example.com"
    clean_kw = host_kw.strip()
    if not clean_kw:
        return pd.DataFrame()

    # Try full query first (e.g., "Acinetobacter baumannii"), then genus fallback ("Acinetobacter")
    candidates = [clean_kw]
    genus = clean_kw.split()[0]
    if genus.lower() != clean_kw.lower():
        candidates.append(genus)

    ids = []
    for kw in candidates:
        q = (
            f'("{kw} phage"[Title] OR "{kw} virus"[Title] OR "{kw} bacteriophage"[Title]) '
            f'AND "complete genome"[Title] AND 20000:350000[SLEN] NOT "prophage"[Title]'
        )
        try:
            time.sleep(REQUEST_DELAY)
            sh = Entrez.esearch(db="nucleotide", term=q, retmax=retmax, sort="date")
            srec = Entrez.read(sh)
            sh.close()
            ids = srec.get("IdList", [])
            if ids:
                break
        except Exception:
            continue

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


def union_length(intervals) -> int:
    """Total bases covered by (start, end) half-open intervals, overlaps counted once."""
    total, cur_s, cur_e = 0, None, None
    for s, e in sorted((int(a), int(b)) for a, b in intervals if int(b) > int(a)):
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                total += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        total += cur_e - cur_s
    return total


def scan_phage_genbank(accession: str, email: str = "gnoto.research@example.com") -> dict:
    Entrez.email = email or "gnoto.research@example.com"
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
    ann_counts = {}
    hypothetical_count = 0
    n_specific = 0
    n_generic = 0
    cds_intervals = []

    for feat in rec.features:
        if feat.type != "CDS":
            continue
        cds_count += 1
        raw_prod = feat.qualifiers.get("product", [None])[0]
        ann_class = classify_annotation(raw_prod)
        ann_counts[ann_class] = ann_counts.get(ann_class, 0) + 1
        prod = raw_prod if raw_prod else "hypothetical protein (no product qualifier)"
        prod_low = prod.lower()
        protein_id = feat.qualifiers.get("protein_id", ["N/A"])[0]
        locus_tag = feat.qualifiers.get("locus_tag", ["N/A"])[0]
        start_bp = int(feat.location.start) + 1
        end_bp = int(feat.location.end)
        # 1.6.3: the SPAN (end - start) of a joined / origin-wrapping CDS covers the whole genome, which gave a
        # coding density of 191.7% for a K. pneumoniae phage. Length is the sum of the real parts instead, and the
        # genome-wide coding total is the UNION of intervals so overlapping genes are not double-counted.
        parts = list(getattr(feat.location, "parts", [feat.location]))
        length_bp = max(sum(int(p.end) - int(p.start) for p in parts), 1)
        cds_intervals.extend((int(p.start), int(p.end)) for p in parts)
        coord_str = f"{start_bp}..{end_bp}" if len(parts) == 1 else ",".join(f"{int(p.start)+1}..{int(p.end)}" for p in parts)

        if ann_class != "named":
            hypothetical_count += 1

        category = "Hypothetical / Other"
        matched_safety = False

        rule_hits = match_safety_rules(prod)
        for fkey in ("integrase_lysogeny", "toxin_virulence", "amr_genes"):
            if fkey not in rule_hits:
                continue
            hits, conf = rule_hits[fkey]
            matched_safety = True
            flags[fkey].append(f"{prod} ({protein_id}, {coord_str})")
            if conf == "specific":
                n_specific += 1
            else:
                n_generic += 1
            cat_label = {
                "integrase_lysogeny": "Safety Flag — Lysogeny Keyword",
                "toxin_virulence": "Safety Flag — Toxin/Virulence Keyword",
                "amr_genes": "Safety Flag — AMR Keyword",
            }[fkey]
            category = cat_label
            flagged_rows.append({
                "Category": cat_label,
                "Confidence": conf,
                "Matched_Keyword": ", ".join(hits),
                "Protein_ID": protein_id,
                "Locus_Tag": locus_tag,
                "Coordinates_bp": coord_str,
                "Length_bp": length_bp,
                "GenBank_Product": prod,
                "Evidence_Level": "GenBank text match (unverified)",
                "Review_Status": (
                    "Manual BLAST / CARD / VFDB / Pharokka check required"
                    if conf == "specific"
                    else "Generic word match; likely benign unless CARD/VFDB/BLAST confirms"
                ),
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

    if n_specific > 0:
        classification = (
            f"Uncertain — {n_specific} specific and {n_generic} generic GenBank annotation flag(s); "
            "manual review required (verify homology, E-value, and domain function with Pharokka / CARD / VFDB)."
        )
    elif n_generic > 0:
        classification = (
            f"Preliminary — {n_generic} generic keyword hit(s) only (words like repressor/resistance/efflux that "
            f"often appear in harmless annotations); no specific lysogeny/toxin/AMR markers. "
            f"{hypo_pct}% of CDS are hypothetical. Does NOT prove a lytic lifecycle; confirm with CARD/VFDB and a lifestyle predictor."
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
        "coding_bp": union_length(cds_intervals),
        "cds_count": cds_count,
        "hypothetical_count": hypothetical_count,
        "hypothetical_pct": hypo_pct,
        "annotation_breakdown": {k: ann_counts.get(k, 0) for k in ("named", "hypothetical", "generic_unnamed", "unannotated")},
        "classification": classification,
        "flags": flags,
        "n_specific_flags": n_specific,
        "n_generic_flags": n_generic,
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
        "mature_seq": "AEGDDPAKAAFNSLQASATEYIGYAWAMVVVIVGATIGIKLFKKFTSKAS",
        "signal_seq": "MKKSLVLKASVAVATLVPMLSFA",  # 23 aa leader; peptidase cleaves SFA|AEGDD (was 24 aa: extra Ala duplicated mature Ala1)
        "max_wt_insert_aa": 8,
        "notes": (
            "Mature pVIII is 50 aa (~2,700 copies/virion). Direct wild-type (type 8) fusion usually tolerates "
            "<=6-8 aa inserts; larger inserts risk virion assembly failure and require phagemid hybrid display (type 8+8) or pIII."
        ),
    },
    "M13 pIII (Minor Coat — ~3–5 copies/virion)": {
        "short_code": "pIII",
        "mature_seq": (
            "AETVESCLAKPHTENSFTNVWKDDKTLDRYANYEGCLWNATGVVVCTGDETQCYGTWVPIGLAIPENEGGGSEGGGSEGGGSEGGGTKPPEYGDTPIPGYTYINPLDGTYPPGTEQNPANPNPSLEESQPLNTFMFQNNRFRNRQGALTVYTGTVTQGTDPVKTYYQYTPVSSKAMYDAYWNGKFRDCAFHSGFNEDPFVCEYQGQSSDLPQPPVNAGGGSGGGSGGGSEGGGSEGGGSEGGGSEGGGSGGGSGSGDFDYEKMANANKGAMTENADENALQSDAKGKLDSVATDYGAAIDGFIGDVSGLANGNGATGDFAGSNSQMAQVGDGDNSPLMNNFRQYLPSLPQSVECRPFVFSAGKPYEFSIDCDKINLFRGVFAFLLYVATFMYVFSTFANILRNKES"
        ),
        "signal_seq": "MKKLLFAIPLVVPFYSHS",
        "max_wt_insert_aa": 100,
        "notes": (
            "Minor coat protein (~3-5 copies at virion tip). Tolerates large peptides and antibody fragments cleanly "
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

    mature_fusion = pep_clean + lnk_clean + mature_coat
    full_precursor = signal_seq + mature_fusion

    pa = ProteinAnalysis(mature_fusion)
    instab = round(pa.instability_index(), 2)
    stab_label = "Computationally Stable (<40)" if instab < 40 else "Computationally Unstable (>=40)"

    dna_signal = "".join(ECOLI_CODONS.get(aa, "NNN") for aa in signal_seq)
    dna_mature = "".join(ECOLI_CODONS.get(aa, "NNN") for aa in mature_fusion)
    stop_codon = "TAA"
    full_dna = dna_signal + dna_mature + stop_codon

    found_sites = [name for name, site in RESTRICTION_SITES.items() if site in full_dna]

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
            f"Insert + linker is {insert_aa} aa on pIII (~3-5 copies/virion). "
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
# 7. PRIMER3 GC-OPTIMIZED PCR DESIGNER (VERSION-SAFE)
# ------------------------------------------------------------------------------
# Primer quality thresholds. Shared by design (filter) and gnoto_verify (independent re-check) so the tool
# never designs primers that its own verifier then flags.
PRIMER_MAX_END_GC = 3        # max G/C in last 5 nt (3' clamp)
PRIMER_HAIRPIN_DG = -3.0     # kcal/mol; more negative = flagged
PRIMER_DIMER_DG = -6.0       # kcal/mol; self- and hetero-dimer
PRIMER_MAX_TM_DIFF = 2.0     # deg C between fwd and rev


def primer_pair_issues(fwd: str, rev: str, tm_f: float, tm_r: float) -> list:
    """Return a list of quality problems for one primer pair (empty list = clean)."""
    issues = []
    for nm, s in (("Fwd", fwd), ("Rev", rev)):
        if sum(c in "GC" for c in s[-5:].upper()) > PRIMER_MAX_END_GC:
            issues.append(f"{nm}: GC clamp >{PRIMER_MAX_END_GC} G/C in last 5 nt")
        if primer3.calc_hairpin(s).dg / 1000.0 < PRIMER_HAIRPIN_DG or primer3.calc_homodimer(s).dg / 1000.0 < PRIMER_DIMER_DG:
            issues.append(f"{nm}: hairpin/self-dimer")
    if primer3.calc_heterodimer(fwd, rev).dg / 1000.0 < PRIMER_DIMER_DG:
        issues.append("primer-dimer")
    if abs(float(tm_f) - float(tm_r)) > PRIMER_MAX_TM_DIFF:
        issues.append("Tm difference")
    return issues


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
    design_fn = (
        getattr(primer3, "design_primers", None)
        or getattr(primer3.bindings, "design_primers", None)
        or primer3.bindings.designPrimers
    )
    tpl_gc = calc_gc_percent(clean)
    attempts = [(float(opt_tm), 40.0, 25, False)]
    # AT-rich organisms (e.g. S. aureus ~33% GC) often yield 0 pairs at min_gc=40%, opt_tm=62 C.
    if tpl_gc < 42.0:
        attempts.append((min(float(opt_tm), 58.0), 25.0, 28, True))

    last_n_found = 0
    for tm_try, min_gc_try, max_sz_try, is_fallback in attempts:
        global_args = {
            "PRIMER_OPT_SIZE": 20 if not is_fallback else 22,
            "PRIMER_MIN_SIZE": 18,
            "PRIMER_MAX_SIZE": max_sz_try,
            "PRIMER_OPT_TM": tm_try,
            "PRIMER_MIN_TM": tm_try - 3.0,
            "PRIMER_MAX_TM": tm_try + 3.0,
            "PRIMER_MIN_GC": min_gc_try,
            "PRIMER_MAX_GC": 70.0,
            "PRIMER_PRODUCT_SIZE_RANGE": [[int(min_prod), int(max_prod)]],
            "PRIMER_NUM_RETURN": max(int(num_return) * 8, 20),  # over-generate, then drop pairs that fail the quality screen
            "PRIMER_MAX_END_GC": PRIMER_MAX_END_GC,
        }
        res = design_fn(seq_args, global_args)
        n_found = res.get("PRIMER_PAIR_NUM_RETURNED", 0)
        last_n_found = n_found
        rows, rejected = [], 0
        for i in range(n_found):
            f_seq, r_seq = res[f"PRIMER_LEFT_{i}_SEQUENCE"], res[f"PRIMER_RIGHT_{i}_SEQUENCE"]
            tm_f, tm_r = round(res[f"PRIMER_LEFT_{i}_TM"], 1), round(res[f"PRIMER_RIGHT_{i}_TM"], 1)
            if primer_pair_issues(f_seq, r_seq, tm_f, tm_r):
                rejected += 1
                continue
            spec = "Single-template only — verify on NCBI Primer-BLAST"
            if is_fallback:
                spec += " (AT-rich low-GC fallback)"
            rows.append({
                "Target": seq_id,
                "Pair": len(rows) + 1,
                "Forward_5to3": f_seq,
                "Reverse_5to3": r_seq,
                "Fwd_Tm_C": tm_f,
                "Rev_Tm_C": tm_r,
                "Fwd_GC_%": round(res[f"PRIMER_LEFT_{i}_GC_PERCENT"], 1),
                "Rev_GC_%": round(res[f"PRIMER_RIGHT_{i}_GC_PERCENT"], 1),
                "Amplicon_bp": res[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"],
                "Specificity_Status": spec,
            })
            if len(rows) >= int(num_return):
                break
        if rows:
            out_df = pd.DataFrame(rows)
            out_df.attrs["rejected_by_screen"] = rejected
            out_df.attrs["low_gc_fallback"] = is_fallback
            return out_df, None

    if last_n_found == 0:
        return pd.DataFrame(), "No valid primer pairs found under current Tm/amplicon constraints. Try widening Max Amplicon or lowering Optimal Tm."
    return pd.DataFrame(), (f"Primer3 returned {last_n_found} candidate pair(s) but all failed the clamp/hairpin/dimer screen. "
                            "Widen the amplicon range or change the optimal Tm.")
