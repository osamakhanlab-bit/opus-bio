"""tBLASTn confirmation of "variable" (or absent) KOs.

KEGG KO absence can be an annotation gap, not a gene loss (see the INFO row "Variable KOs need orthogonal
confirmation"). This module searches the RAW genome DNA of every KEGG genome that lacks a KO, with a protein
taken from a genome that has it, so a gene that no annotation pipeline called can still be found. It matters
most for very short ORFs such as rmf (~55-70 aa).

OPUS 1.6.2 adds single-HSP coverage (`qcovhsp`) alongside total subject coverage (`qcovs`) so high-identity
hits split across reading frames or truncated by frameshift/indel mutations (e.g., M. tuberculosis mtg/mti)
are flagged as SPLIT_ORF instead of being counted as intact rescues.

Flow:  KEGG genome code -> RefSeq/GenBank assembly accession (KEGG genome entry) -> genome FASTA (NCBI Datasets
REST) -> local `tblastn` (BLAST+ must be installed) -> HIT / SPLIT_ORF / DIVERGENT / WEAK_HIT / NO_HIT.
A genome that HAS the KO is searched too, as a positive control: if the control does not hit, the settings are
unreliable and nothing is counted as rescued.

Every network and BLAST step can be replaced (getter / fetch_genome / blast), so the tests run offline.
"""
import io
import os
import re
import shutil
import subprocess
import tempfile
import zipfile
from typing import Callable, Optional

import pandas as pd

import bio_engine as be

HIT_MIN_COV = 80.0       # % of the query covered across subject HSPs (`qcovs`)
SPLIT_MIN_HSP_COV = 85.0 # % of the query covered by the SINGLE best HSP (`qcovhsp`); <85% with high qcovs & pident = SPLIT_ORF
HIT_MIN_ID = 70.0        # % identity for HIT. Same-species orthologs are normally >90% identical; 35-70% is usually a paralog.
DIVERGENT_MIN_ID = 35.0  # 35-70% identity with good coverage: DIVERGENT (reported, never counted as rescued)
BLAST_OUTFMT = "6 sseqid sstart send pident qcovs qcovhsp evalue bitscore"
DATASETS_URL = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download"

# OPUS 1.6.3: KOs that KEGG finds in NO genome of an organism (e.g. rmf in A. baumannii, hpf in M. tuberculosis) were
# never tested, so "absent" meant "KEGG has no annotation", not "no gene". With scope='all_missing' they are now searched
# with a protein from a well-annotated donor genome (loci below are taken from the OPUS 1.6.2 KO tables). A cross-species
# HIT/DIVERGENT call is a lead to check by hand; a NO_HIT is the first evidence that the gene really is absent.
DEFAULT_DONOR_LOCI = {
    "dctA": "eco:b3528", "aceE": "eco:b0114", "dadX": "eco:b1190", "dadA": "eco:b1189",
    "hpf": "eco:b3203", "rmf": "eco:b0953", "hflX": "eco:b4173",
    "mtlK": "pae:PA2341", "mtlD": "pae:PA2342",
}
ABSENT_MAX_GENOMES = 3   # a KO at 0% is missing from every genome, so a few genomes are enough to test it
DEFAULT_MAX_GENOMES = 60  # 1.6.2 stopped at 10 and left 5 of 15 E. coli rmf-"missing" genomes unsearched

CONFIRM_COLUMNS = [
    "Gene", "KO_ID", "Kegg_Org", "Assembly", "Role", "Call",
    "Identity_%", "Query_Cov_%", "Best_HSP_Cov_%", "Evalue", "Best_Hit", "Note",
]


def blast_available() -> bool:
    return shutil.which("tblastn") is not None


# ------------------------------------------------------------------------------------------------
# Pure helpers
# ------------------------------------------------------------------------------------------------
def parse_blast(text: str) -> list:
    """Parse `-outfmt 6` lines produced with BLAST_OUTFMT (supports both 8-col with qcovhsp and legacy 7-col)."""
    hits = []
    for line in (text or "").strip().splitlines():
        c = line.split("\t")
        if len(c) < 7:
            continue
        try:
            if len(c) >= 8:
                hits.append({
                    "sseqid": c[0], "sstart": int(c[1]), "send": int(c[2]),
                    "pident": float(c[3]), "qcov": float(c[4]), "qcovhsp": float(c[5]),
                    "evalue": float(c[6]), "bitscore": float(c[7]),
                })
            else:
                qcov = float(c[4])
                hits.append({
                    "sseqid": c[0], "sstart": int(c[1]), "send": int(c[2]),
                    "pident": float(c[3]), "qcov": qcov, "qcovhsp": qcov,
                    "evalue": float(c[5]), "bitscore": float(c[6]),
                })
        except ValueError:
            continue
    return hits


def classify_hits(hits: list, min_cov: float = HIT_MIN_COV, min_id: float = HIT_MIN_ID,
                  divergent_id: float = DIVERGENT_MIN_ID, min_hsp_cov: float = SPLIT_MIN_HSP_COV) -> tuple:
    """-> (call, best_hit_dict_or_None).
    HIT        qcov >= min_cov, pident >= min_id, and single-HSP coverage qcovhsp >= min_hsp_cov (intact ortholog -> rescued)
    SPLIT_ORF  qcov >= min_cov, pident >= min_id, but qcovhsp < min_hsp_cov (frameshift / indel / pseudogene; NOT rescued)
    DIVERGENT  qcov >= min_cov and divergent_id <= pident < min_id (probably a paralog; NOT rescued)
    WEAK_HIT   anything else with a hit (partial / very divergent; look by hand)
    NO_HIT     nothing returned"""
    if not hits:
        return "NO_HIT", None
    best = max(hits, key=lambda h: h["bitscore"])
    hsp_cov = float(best.get("qcovhsp", best["qcov"]))
    if best["qcov"] >= min_cov and best["pident"] >= min_id:
        if hsp_cov >= min_hsp_cov:
            return "HIT", best
        return "SPLIT_ORF", best
    if best["qcov"] >= min_cov and best["pident"] >= divergent_id:
        return "DIVERGENT", best
    return "WEAK_HIT", best


def parse_fasta_text(text: str) -> tuple:
    """-> (header, sequence) of the first record of a FASTA string."""
    header, seq = "", []
    for line in (text or "").strip().splitlines():
        if line.startswith(">"):
            if header:
                break
            header = line[1:].strip()
        else:
            seq.append(line.strip())
    return header, "".join(seq)


def pick_assembly_accession(kegg_genome_entry: str) -> Optional[str]:
    """Assembly accession from a KEGG genome entry (DATA_SOURCE line)."""
    m = re.search(r"GC[AF]_\d{9}\.\d+", kegg_genome_entry or "")
    return m.group(0) if m else None


# ------------------------------------------------------------------------------------------------
# Network steps (replaceable)
# ------------------------------------------------------------------------------------------------
def assembly_for_kegg_org(code: str, getter: Optional[Callable] = None) -> Optional[str]:
    getter = getter or be.safe_get
    for key in (f"gn:{code}", f"genome:{code}"):
        try:
            acc = pick_assembly_accession(getter(f"https://rest.kegg.jp/get/{key}"))
        except Exception:
            acc = None
        if acc:
            return acc
    return None


def fetch_query_protein(locus: str, getter: Optional[Callable] = None) -> tuple:
    getter = getter or be.safe_get
    header, seq = parse_fasta_text(getter(f"https://rest.kegg.jp/get/{locus}/aaseq"))
    if not seq:
        raise ValueError(f"KEGG returned no protein sequence for {locus}")
    return header or locus, seq


def fetch_assembly_fasta(acc: str, dest_dir: str) -> str:
    """Download one assembly's genome FASTA (NCBI Datasets REST v2) into dest_dir, return the path."""
    import requests
    path = os.path.join(dest_dir, f"{acc}.fna")
    if os.path.exists(path):
        return path
    r = requests.get(DATASETS_URL.format(acc=acc), params={"include_annotation_type": "GENOME_FASTA"},
                     headers={**be.HEADERS, "Accept": "application/zip"}, timeout=180)
    r.raise_for_status()
    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
        names = [n for n in z.namelist() if n.endswith((".fna", ".fa", ".fasta"))]
        if not names:
            raise ValueError(f"no genome FASTA in the NCBI package for {acc}")
        with open(path, "wb") as out:
            for n in names:
                out.write(z.read(n))
    return path


def run_tblastn(query_faa: str, subject_fna: str, runner: Callable = subprocess.run) -> list:
    """Short-query-friendly tBLASTn: word size 2, no low-complexity masking, no composition adjustment,
    e-value 10 (a short protein has little statistical power, so we filter on coverage and identity)."""
    cmd = ["tblastn", "-query", query_faa, "-subject", subject_fna, "-evalue", "10", "-word_size", "2",
           "-seg", "no", "-comp_based_stats", "0", "-max_target_seqs", "5", "-outfmt", BLAST_OUTFMT]
    p = runner(cmd, capture_output=True, text=True, timeout=600)
    if getattr(p, "returncode", 0) != 0:
        raise RuntimeError((getattr(p, "stderr", "") or "tblastn failed").strip()[:300])
    return parse_blast(p.stdout)


# ------------------------------------------------------------------------------------------------
# Main entry
# ------------------------------------------------------------------------------------------------
def select_targets(wake_df: pd.DataFrame, scope: str = "variable") -> pd.DataFrame:
    """KO rows worth confirming. scope 'variable' = present in some genomes but not all;
    'all_missing' = also KOs absent from every genome (e.g. rmf in A. baumannii)."""
    if wake_df is None or wake_df.empty or "Missing_Strains" not in wake_df.columns:
        return pd.DataFrame()
    pct = wake_df["Conservation_%"].astype(float)
    n_missing = wake_df["N_Missing"].fillna(0).astype(int) if "N_Missing" in wake_df.columns else 0
    if scope == "all_missing":
        mask = (pct < 100.0) & (n_missing > 0)
    else:
        mask = pct.between(0.1, 99.9)
    return wake_df[mask]


def confirm_variable_kos(wake_df: pd.DataFrame, *, scope: str = "variable", max_genomes: int = DEFAULT_MAX_GENOMES,
                         genes: Optional[list] = None, getter: Optional[Callable] = None,
                         fetch_genome: Optional[Callable] = None, blast: Optional[Callable] = None,
                         progress: Optional[Callable] = None,
                         query_protein_override: Optional[dict] = None) -> pd.DataFrame:
    """Run the tBLASTn check. Returns one row per (gene, genome) in CONFIRM_COLUMNS. Never raises for a single
    genome: failures become Call=ERROR / NO_ASSEMBLY with the reason in Note.

    max_genomes caps the number of 'missing' genomes searched PER GENE (each is a ~2-6 Mb download); the control
    genome is always searched. Rows beyond the cap are not searched, and the cap is reported in Note.
    query_protein_override: optional {gene: (header, seq, control_org_or_None)} for cross-species tBLASTn
    on 0%-conservation KOs (used by opus_agent.py)."""
    getter = getter or be.safe_get
    blast = blast or run_tblastn
    tmp = tempfile.mkdtemp(prefix="opus_tblastn_")
    fetch_genome = fetch_genome or (lambda acc: fetch_assembly_fasta(acc, tmp))
    overrides = query_protein_override or {}
    rows = []
    targets = select_targets(wake_df, scope)
    if genes:
        targets = targets[targets["Gene"].isin(genes)]
    try:
        for _, r in targets.iterrows():
            gene, ko, locus = r["Gene"], r["KO_ID"], str(r.get("Example_Locus", ""))
            missing = [x.strip() for x in str(r.get("Missing_Strains", "")).split(",") if x.strip()]
            cross_note = ""
            if ":" in locus:
                try:
                    header, seq = fetch_query_protein(locus, getter)
                except Exception as e:
                    rows.append(_row(gene, ko, locus.split(":")[0], "", "query", "ERROR", note=f"query protein: {e}"))
                    continue
                control_org = locus.split(":")[0]
            elif gene in overrides:
                ov = overrides[gene]
                header, seq = ov[0], ov[1]
                control_org = ov[2] if len(ov) > 2 else None
                cross_note = f"cross-species query ({header})"
            elif scope == "all_missing" and gene in DEFAULT_DONOR_LOCI and float(r.get("Conservation_%", 0) or 0) == 0.0:
                donor = DEFAULT_DONOR_LOCI[gene]
                try:
                    header, seq = fetch_query_protein(donor, getter)
                except Exception as e:
                    rows.append(_row(gene, ko, donor.split(":")[0], "", "query", "ERROR", note=f"donor protein {donor}: {e}"))
                    continue
                control_org = donor.split(":")[0]
                cross_note = f"cross-species query from {donor}: identity below 70% is expected, treat HIT/DIVERGENT as a lead to check by hand"
            else:
                continue
            is_absent = float(r.get("Conservation_%", 0) or 0) == 0.0
            gene_cap = min(max_genomes, ABSENT_MAX_GENOMES) if is_absent else max_genomes

            qfa = os.path.join(tmp, f"query_{gene}.faa")
            with open(qfa, "w") as fh:
                fh.write(f">{header}\n{seq}\n")
            paralog_note = ""
            if int(r.get("N_Loci_Example_Org", 1) or 1) > 1:
                paralog_note = (f"{r.get('N_Loci_Example_Org')} loci share this KO in the query genome: a hit may be "
                                "a different paralog (e.g. alr vs dadX), so treat HIT as 'some homolog present'.")
            jobs = ([(control_org, "control")] if control_org else []) + [(m, "missing") for m in missing[:gene_cap]]
            skipped = max(0, len(missing) - gene_cap)
            for i, (org, role) in enumerate(jobs):
                if progress:
                    progress(f"{gene}: {org} ({role})", i, len(jobs))
                acc = assembly_for_kegg_org(org, getter)
                if not acc:
                    rows.append(_row(gene, ko, org, "", role, "NO_ASSEMBLY", note="no assembly accession in KEGG entry"))
                    continue
                try:
                    fna = fetch_genome(acc)
                    call, best = classify_hits(blast(qfa, fna))
                except Exception as e:
                    rows.append(_row(gene, ko, org, acc, role, "ERROR", note=str(e)[:200]))
                    continue
                note_parts = []
                if role == "missing" and paralog_note:
                    note_parts.append(paralog_note)
                if cross_note:
                    note_parts.append(cross_note)
                if call == "SPLIT_ORF" and role == "missing":
                    note_parts.append("best single HSP covers <85% of query despite >=80% total coverage: probable frameshift, indel, or pseudogene")
                rows.append(_row(gene, ko, org, acc, role, call, best, "; ".join(note_parts)))
            if skipped:
                rows.append(_row(gene, ko, "", "", "missing", "NOT_SEARCHED",
                                 note=f"{skipped} further missing genome(s) not searched (cap={gene_cap})"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return pd.DataFrame(rows, columns=CONFIRM_COLUMNS)


def _row(gene, ko, org, acc, role, call, best=None, note=""):
    hsp_cov = best.get("qcovhsp", best["qcov"]) if best else None
    return {
        "Gene": gene, "KO_ID": ko, "Kegg_Org": org, "Assembly": acc, "Role": role, "Call": call,
        "Identity_%": round(best["pident"], 1) if best else None,
        "Query_Cov_%": round(best["qcov"], 1) if best else None,
        "Best_HSP_Cov_%": round(float(hsp_cov), 1) if hsp_cov is not None else None,
        "Evalue": f"{best['evalue']:.1e}" if best else "",
        "Best_Hit": f"{best['sseqid']}:{best['sstart']}-{best['send']}" if best else "",
        "Note": note,
    }


def summarize_gene(confirm_df: pd.DataFrame, gene: str) -> dict:
    """Counts for one gene. rescued only counts intact HITs when the positive control itself gave a HIT."""
    d = confirm_df[confirm_df["Gene"] == gene] if confirm_df is not None and not confirm_df.empty else pd.DataFrame()
    if d.empty:
        return {}
    ctl = d[d["Role"] == "control"]
    ctl_ok = bool(len(ctl)) and (ctl["Call"] == "HIT").all()
    miss = d[(d["Role"] == "missing") & (~d["Call"].isin(["NOT_SEARCHED"]))]
    searched = miss[~miss["Call"].isin(["ERROR", "NO_ASSEMBLY"])]
    return {
        "control_ok": ctl_ok,
        "searched": len(searched),
        "unsearched_errors": len(miss) - len(searched),
        "hit": int((searched["Call"] == "HIT").sum()),
        "split_orf": int((searched["Call"] == "SPLIT_ORF").sum()),
        "divergent": int((searched["Call"] == "DIVERGENT").sum()),
        "weak": int((searched["Call"] == "WEAK_HIT").sum()),
        "none": int((searched["Call"] == "NO_HIT").sum()),
    }


def apply_confirmation(wake_df: pd.DataFrame, confirm_df: pd.DataFrame) -> pd.DataFrame:
    """Return a copy of the KO table with tBLASTn columns. Status text and counts are NOT rewritten (the KEGG
    numbers stay as KEGG reported them); only intact HITs are counted as rescued for closed-loop priors."""
    out = wake_df.copy()
    out["tBLASTn_Checked"] = ""
    out["tBLASTn_Rescued"] = 0
    out["tBLASTn_Split_ORF"] = 0
    out["tBLASTn_Divergent"] = 0
    out["tBLASTn_Control"] = ""
    for i, r in out.iterrows():
        s = summarize_gene(confirm_df, r["Gene"])
        if not s:
            continue
        out.at[i, "tBLASTn_Checked"] = f"{s['searched']}/{int(r.get('N_Missing', 0) or 0)}"
        out.at[i, "tBLASTn_Control"] = "ok" if s["control_ok"] else "FAILED"
        # Only trust intact HIT rescues when the positive control worked.
        out.at[i, "tBLASTn_Rescued"] = s["hit"] if s["control_ok"] else 0
        out.at[i, "tBLASTn_Split_ORF"] = s["split_orf"] if s["control_ok"] else 0
        out.at[i, "tBLASTn_Divergent"] = s["divergent"]
        if "Evidence_Type" in out.columns and "tBLASTn" not in str(r.get("Evidence_Type", "")):
            out.at[i, "Evidence_Type"] = str(r.get("Evidence_Type", "")) + "; tBLASTn-checked on missing genomes"
    return out
