import io
import re
import time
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
