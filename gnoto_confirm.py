"""Gnoto v2.1.1 tBLASTn confirmation & filter layer.

KEGG KO absence can be an annotation gap, not a gene loss (see the INFO row "Variable KOs need orthogonal
confirmation"). This module searches the RAW genome DNA of every KEGG genome that lacks a KO, with a protein
taken from a genome that has it, so a gene that no annotation pipeline called can still be found. It matters
most for very short ORFs such as rmf (~55-70 aa).

What changed in Gnoto v2.1.1 (discovered live by Phase 2 synthetic perturbation controls):
  - CONTIG_BREAK precedence over SPLIT_ORF when `edge_dist <= CONTIG_EDGE_BP` (75 bp):
    Because `tblastn -evalue 10 -word_size 2 -seg no` sums unrelated background or paralog hits across
    a long contig into `qcovs`, a genuine contig-edge truncation (`Edge_Dist_bp = 19-20 bp`, `qcovhsp = 60%`)
    can still show `qcovs = 100%`, which previously caused `SPLIT_ORF` to hijack `CONTIG_BREAK`.
    Checking `near_edge` BEFORE `qcov >= min_cov` raises `CONTIG_BREAK` sensitivity from 0% to 100%
    while leaving internal frameshifts (megabases from contig ends) untouched as `SPLIT_ORF`.

What changed in Gnoto v2.0.0 (fixing the legacy tBLASTn classifier bug):
  1. Single-HSP DIVERGENT gate: removes `qcovs >= 80%` (which summed unrelated hits per chromosome and caused
     808/825 false DIVERGENT -> WEAK_HIT discordances in drafts plus the A. baumannii mtlK abaa/abab vs abad
     split). DIVERGENT now requires 35% <= pident < 70%, single-HSP `qcovhsp >= 35%`, and `evalue <= 1e-3`.
  2. E-value ceiling (<= 1e-3) on INTACT_SHORT_ORF (<100 aa) and DIVERGENT calls, while keeping
     `tblastn -evalue 10` on the search itself so tiny proteins keep full statistical headroom.
  3. 11-column BLAST_OUTFMT adds `qlen` and `slen`, enabling:
       - INTACT_SHORT_ORF (<100 aa, E <= 1e-3) vs INTACT_STANDARD_ORF (>=100 aa)
       - CONTIG_BREAK (high-ID >=70%, qcovhsp <85%, within <=75 bp of either contig edge; strand-agnostic)
  4. Full filter audit columns (`Bucket`, `Cov_Gap_pp`, `Edge_Dist_bp`, `Legacy_Call`, `Reclassified_vs_Legacy`,
     `Filter_Status`, `Filter_Reason`) embedded in `dossier.md` and exported as `tblastn_filter_report.csv`.

Every network and BLAST step can be replaced (getter / fetch_genome / blast), so tests run offline.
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

CONFIRM_VERSION = "2.1.1"

HIT_MIN_COV = 80.0            # % of query covered across subject HSPs (`qcovs`) for SPLIT_ORF
SPLIT_MIN_HSP_COV = 85.0      # % of query covered by the SINGLE best HSP (`qcovhsp`); <85% = split / truncated
HIT_MIN_ID = 70.0             # % identity for intact / split / contig-break orthologs
DIVERGENT_MIN_ID = 35.0       # 35-70% identity: divergent homolog / paralog (never counted as rescued)
DIVERGENT_MIN_HSP_COV = 35.0  # Gnoto 2.0.0 fix: single-HSP floor replacing legacy qcovs >= 80%
MAX_EVALUE_SHORT_OR_DIV = 1e-3  # inclusive ceiling for INTACT_SHORT_ORF and DIVERGENT calls
SHORT_ORF_MAX_AA = 100        # <100 aa = short ORF; >=100 aa = standard ORF
CONTIG_EDGE_BP = 75           # <=75 bp from either contig end -> CONTIG_BREAK (strand-agnostic)

BLAST_OUTFMT = "6 qseqid sseqid qlen slen sstart send pident qcovs qcovhsp evalue bitscore"
DATASETS_URL = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download"

DEFAULT_DONOR_LOCI = {
    "dctA": "eco:b3528", "aceE": "eco:b0114", "dadX": "eco:b1190", "dadA": "eco:b1189",
    "hpf": "eco:b3203", "rmf": "eco:b0953", "hflX": "eco:b4173",
    "mtlK": "pae:PA2341", "mtlD": "pae:PA2342",
}
ABSENT_MAX_GENOMES = 3
DEFAULT_MAX_GENOMES = 60

ALL_BUCKETS = [
    "INTACT_SHORT_ORF",
    "INTACT_STANDARD_ORF",
    "CONTIG_BREAK",
    "SPLIT_ORF",
    "DIVERGENT",
    "WEAK_HIT",
    "NO_HIT",
]

CONFIRM_COLUMNS = [
    "Gene", "KO_ID", "Kegg_Org", "Assembly", "Role", "Call", "Bucket",
    "Identity_%", "Query_Cov_%", "Best_HSP_Cov_%", "Cov_Gap_pp",
    "Query_Len_aa", "Subject_Len_bp", "Edge_Dist_bp", "Evalue",
    "Legacy_Call", "Reclassified_vs_Legacy", "Filter_Status", "Filter_Reason",
    "Best_Hit", "Note",
]

FILTER_REPORT_COLUMNS = [
    "Gene", "KO_ID", "Kegg_Org", "Assembly", "Role",
    "Legacy_Call", "Call", "Bucket", "Reclassified_vs_Legacy",
    "Identity_%", "Query_Cov_%", "Best_HSP_Cov_%", "Cov_Gap_pp",
    "Query_Len_aa", "Subject_Len_bp", "Edge_Dist_bp", "Evalue",
    "Passed_Rescue", "Filter_Status", "Filter_Reason", "Best_Hit", "Note",
]


def blast_available() -> bool:
    return shutil.which("tblastn") is not None


# ------------------------------------------------------------------------------------------------
# Pure helpers
# ------------------------------------------------------------------------------------------------
def contig_edge_distance(sstart: int, send: int, slen: Optional[int]) -> Optional[int]:
    """Strand-agnostic distance (bp) from the nearest end of a contig; None if `slen` is unknown."""
    if slen is None:
        return None
    try:
        sl = int(slen)
        if sl <= 0:
            return None
        lo = min(int(sstart), int(send))
        hi = max(int(sstart), int(send))
        return max(0, min(lo - 1, sl - hi))
    except (TypeError, ValueError):
        return None


def parse_blast(text: str) -> list:
    """Parse `-outfmt 6` lines produced with BLAST_OUTFMT.

    Supports:
      - 11-column (Gnoto 2.0.0+): qseqid sseqid qlen slen sstart send pident qcovs qcovhsp evalue bitscore
      - 8-column (legacy): sseqid sstart send pident qcovs qcovhsp evalue bitscore
      - 7-column (legacy): sseqid sstart send pident qcovs evalue bitscore
    """
    hits = []
    for line in (text or "").strip().splitlines():
        c = line.split("\t")
        if len(c) < 7:
            continue
        try:
            if len(c) >= 11:
                hits.append({
                    "qseqid": c[0], "sseqid": c[1],
                    "qlen": int(c[2]), "slen": int(c[3]),
                    "sstart": int(c[4]), "send": int(c[5]),
                    "pident": float(c[6]), "qcov": float(c[7]), "qcovhsp": float(c[8]),
                    "evalue": float(c[9]), "bitscore": float(c[10]),
                })
            elif len(c) >= 8:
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


def legacy_163_call(best: Optional[dict], min_cov: float = HIT_MIN_COV, min_id: float = HIT_MIN_ID,
                    divergent_id: float = DIVERGENT_MIN_ID, min_hsp_cov: float = SPLIT_MIN_HSP_COV) -> str:
    """What the legacy classifier would have called on the same best HSP (for audit comparison)."""
    if not best:
        return "NO_HIT"
    qcov = float(best["qcov"])
    hsp_cov = float(best.get("qcovhsp", qcov))
    pident = float(best["pident"])
    if qcov >= min_cov and pident >= min_id:
        return "HIT" if hsp_cov >= min_hsp_cov else "SPLIT_ORF"
    if qcov >= min_cov and pident >= divergent_id:
        return "DIVERGENT"
    return "WEAK_HIT"


def classify_hit_detail(
    hits: list,
    *,
    query_len: Optional[int] = None,
    min_cov: float = HIT_MIN_COV,
    min_id: float = HIT_MIN_ID,
    divergent_id: float = DIVERGENT_MIN_ID,
    min_hsp_cov: float = SPLIT_MIN_HSP_COV,
    div_min_hsp_cov: float = DIVERGENT_MIN_HSP_COV,
    max_evalue: float = MAX_EVALUE_SHORT_OR_DIV,
    short_orf_max_aa: int = SHORT_ORF_MAX_AA,
    contig_edge_bp: int = CONTIG_EDGE_BP,
) -> dict:
    """Classify tBLASTn HSPs into the 7 Gnoto outcomes with full filter provenance.

    Returns dict with keys: call, bucket, best, cov_gap_pp, edge_dist_bp, query_len_aa,
    subject_len_bp, opus_163_call, reclassified_vs_163, filter_status, filter_reason, passed_rescue.
    """
    if not hits:
        return {
            "call": "NO_HIT", "bucket": "NO_HIT", "best": None,
            "cov_gap_pp": None, "edge_dist_bp": None,
            "query_len_aa": int(query_len) if query_len is not None else None,
            "subject_len_bp": None, "opus_163_call": "NO_HIT", "reclassified_vs_163": False,
            "filter_status": "NO_HIT", "filter_reason": "no tBLASTn alignment returned",
            "passed_rescue": False,
        }

    best = max(hits, key=lambda h: float(h["bitscore"]))
    qcov = float(best["qcov"])
    hsp_cov = float(best.get("qcovhsp", qcov))
    cov_gap = round(qcov - hsp_cov, 1)
    pident = float(best["pident"])
    evalue = float(best["evalue"])
    qlen_raw = best.get("qlen", query_len)
    qlen = int(qlen_raw) if qlen_raw is not None else None
    slen_raw = best.get("slen")
    slen = int(slen_raw) if slen_raw is not None else None
    edge_dist = contig_edge_distance(best["sstart"], best["send"], slen)
    near_edge = edge_dist is not None and edge_dist <= contig_edge_bp
    old_call = legacy_163_call(best, min_cov=min_cov, min_id=min_id,
                               divergent_id=divergent_id, min_hsp_cov=min_hsp_cov)

    if pident >= min_id and hsp_cov >= min_hsp_cov:
        if qlen is not None and qlen < short_orf_max_aa:
            if evalue <= max_evalue:
                call, bucket, status = "HIT", "INTACT_SHORT_ORF", "RESCUED"
                reason = f"intact short ORF (<{short_orf_max_aa} aa, ID {pident:.1f}%>=70, qcovhsp {hsp_cov:.1f}%>=85, E={evalue:.1e}<={max_evalue:.0e})"
                passed = True
            else:
                call, bucket, status = "WEAK_HIT", "WEAK_HIT", "FILTERED_NOISE"
                reason = f"short ORF (<{short_orf_max_aa} aa) failed E-value ceiling: E={evalue:.1e} > {max_evalue:.0e}"
                passed = False
        else:
            call, bucket, status = "HIT", "INTACT_STANDARD_ORF", "RESCUED"
            reason = f"intact standard ORF (ID {pident:.1f}%>=70, qcovhsp {hsp_cov:.1f}%>=85)"
            passed = True
    elif pident >= min_id and hsp_cov < min_hsp_cov:
        # v2.1.1 fix: check CONTIG_BREAK BEFORE qcovs-based SPLIT_ORF so unrelated background/paralog
        # hits on long contigs cannot inflate qcovs>=80% and hijack genuine contig-edge truncations.
        if near_edge:
            call, bucket, status = "CONTIG_BREAK", "CONTIG_BREAK", "CONTIG_BREAK"
            reason = f"high-ID ({pident:.1f}%>=70) truncated {edge_dist} bp from contig edge (<={contig_edge_bp} bp, best HSP {hsp_cov:.1f}%<85)"
            passed = False
        elif qcov >= min_cov:
            call, bucket, status = "SPLIT_ORF", "SPLIT_ORF", "SPLIT_EXCLUDED"
            reason = f"high-ID ({pident:.1f}%>=70) split/frameshift (qcovs {qcov:.1f}%>=80, best HSP {hsp_cov:.1f}%<85)"
            passed = False
        else:
            call, bucket, status = "WEAK_HIT", "WEAK_HIT", "FILTERED_NOISE"
            reason = f"high-ID partial fragment (qcovs {qcov:.1f}%<80, qcovhsp {hsp_cov:.1f}%<85, not near contig end)"
            passed = False
    elif pident >= divergent_id:
        reasons = []
        if hsp_cov < div_min_hsp_cov:
            reasons.append(f"qcovhsp {hsp_cov:.1f}% < {div_min_hsp_cov:.0f}%")
        if evalue > max_evalue:
            reasons.append(f"E={evalue:.1e} > {max_evalue:.0e}")
        if not reasons:
            call, bucket, status = "DIVERGENT", "DIVERGENT", "PARALOG_EXCLUDED"
            reason = f"single-HSP divergent homolog (ID {pident:.1f}%, qcovhsp {hsp_cov:.1f}%>={div_min_hsp_cov:.0f}%, E={evalue:.1e}<={max_evalue:.0e})"
            if old_call == "WEAK_HIT":
                reason += f"; harmonized vs legacy classifier (no qcovs>={min_cov:.0f}% gate)"
            passed = False
        else:
            call, bucket, status = "WEAK_HIT", "WEAK_HIT", "FILTERED_NOISE"
            if cov_gap >= 15.0:
                reasons.append(f"qcovs inflated +{cov_gap:.1f} pp over best HSP")
            reason = "; ".join(reasons)
            passed = False
    else:
        call, bucket, status = "WEAK_HIT", "WEAK_HIT", "FILTERED_NOISE"
        reason = f"low identity ({pident:.1f}% < {divergent_id:.0f}%)"
        passed = False

    return {
        "call": call,
        "bucket": bucket,
        "best": best,
        "cov_gap_pp": cov_gap,
        "edge_dist_bp": edge_dist,
        "query_len_aa": qlen,
        "subject_len_bp": slen,
        "opus_163_call": old_call,
        "reclassified_vs_163": (call != old_call),
        "filter_status": status,
        "filter_reason": reason,
        "passed_rescue": passed,
    }


def classify_hits(
    hits: list,
    min_cov: float = HIT_MIN_COV,
    min_id: float = HIT_MIN_ID,
    divergent_id: float = DIVERGENT_MIN_ID,
    min_hsp_cov: float = SPLIT_MIN_HSP_COV,
    query_len: Optional[int] = None,
) -> tuple:
    """Backward-compatible wrapper returning `(call, best_hit_dict_or_None)`."""
    d = classify_hit_detail(
        hits, query_len=query_len, min_cov=min_cov, min_id=min_id,
        divergent_id=divergent_id, min_hsp_cov=min_hsp_cov,
    )
    return d["call"], d["best"]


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
    e-value 10 on the search (filtered post-hoc in `classify_hit_detail`)."""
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
    genome: failures become Call=ERROR / NO_ASSEMBLY with the reason in Note."""
    getter = getter or be.safe_get
    blast = blast or run_tblastn
    tmp = tempfile.mkdtemp(prefix="gnoto_tblastn_")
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
            qlen_aa = len(seq.replace("*", "").strip())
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
                    rows.append(_row(gene, ko, org, "", role, "NO_ASSEMBLY", qlen_aa=qlen_aa,
                                     note="no assembly accession in KEGG entry"))
                    continue
                try:
                    fna = fetch_genome(acc)
                    detail = classify_hit_detail(blast(qfa, fna), query_len=qlen_aa)
                except Exception as e:
                    rows.append(_row(gene, ko, org, acc, role, "ERROR", qlen_aa=qlen_aa, note=str(e)[:200]))
                    continue
                note_parts = []
                if role == "missing" and paralog_note:
                    note_parts.append(paralog_note)
                if cross_note:
                    note_parts.append(cross_note)
                if detail["bucket"] == "SPLIT_ORF" and role == "missing":
                    note_parts.append("best single HSP covers <85% of query despite >=80% total coverage: probable frameshift, indel, or pseudogene")
                if detail["bucket"] == "CONTIG_BREAK" and role == "missing":
                    note_parts.append(f"high-identity hit ends {detail['edge_dist_bp']} bp from contig edge (<={CONTIG_EDGE_BP} bp): probable assembly break, not gene loss")
                rows.append(_row(gene, ko, org, acc, role, detail["call"], detail["best"],
                                 "; ".join(note_parts), detail=detail, qlen_aa=qlen_aa))
            if skipped:
                rows.append(_row(gene, ko, "", "", "missing", "NOT_SEARCHED", qlen_aa=qlen_aa,
                                 note=f"{skipped} further missing genome(s) not searched (cap={gene_cap})"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return pd.DataFrame(rows, columns=CONFIRM_COLUMNS)


def _row(gene, ko, org, acc, role, call, best=None, note="", detail=None, qlen_aa=None):
    hsp_cov = best.get("qcovhsp", best["qcov"]) if best else None
    bucket = detail["bucket"] if detail else call
    cov_gap = detail["cov_gap_pp"] if detail else None
    edge_dist = detail["edge_dist_bp"] if detail else None
    ql = detail["query_len_aa"] if detail else qlen_aa
    sl = detail["subject_len_bp"] if detail else None
    old_call = detail["opus_163_call"] if detail else call
    reclass = bool(detail["reclassified_vs_163"]) if detail else False
    f_status = detail["filter_status"] if detail else call
    f_reason = detail["filter_reason"] if detail else (note or call)
    return {
        "Gene": gene, "KO_ID": ko, "Kegg_Org": org, "Assembly": acc, "Role": role,
        "Call": call, "Bucket": bucket,
        "Identity_%": round(float(best["pident"]), 1) if best else None,
        "Query_Cov_%": round(float(best["qcov"]), 1) if best else None,
        "Best_HSP_Cov_%": round(float(hsp_cov), 1) if hsp_cov is not None else None,
        "Cov_Gap_pp": cov_gap,
        "Query_Len_aa": ql,
        "Subject_Len_bp": sl,
        "Edge_Dist_bp": edge_dist,
        "Evalue": f"{float(best['evalue']):.1e}" if best else "",
        "Legacy_Call": old_call,
        "Reclassified_vs_Legacy": reclass,
        "Filter_Status": f_status,
        "Filter_Reason": f_reason,
        "Best_Hit": f"{best['sseqid']}:{best['sstart']}-{best['send']}" if best else "",
        "Note": note,
    }


def summarize_gene(confirm_df: pd.DataFrame, gene: str) -> dict:
    """Counts for one gene. `hit` only counts INTACT_* rescues when the positive control itself gave a HIT."""
    d = confirm_df[confirm_df["Gene"] == gene] if confirm_df is not None and not confirm_df.empty else pd.DataFrame()
    if d.empty:
        return {}
    ctl = d[d["Role"] == "control"]
    ctl_ok = bool(len(ctl)) and (ctl["Call"] == "HIT").all()
    miss = d[(d["Role"] == "missing") & (~d["Call"].isin(["NOT_SEARCHED"]))]
    searched = miss[~miss["Call"].isin(["ERROR", "NO_ASSEMBLY"])]
    buckets = searched["Bucket"] if "Bucket" in searched.columns else searched["Call"]
    n_reclass = int(searched["Reclassified_vs_Legacy"].fillna(False).astype(bool).sum()) if "Reclassified_vs_Legacy" in searched.columns else 0
    bucket_counts = {b: int((buckets == b).sum()) for b in ALL_BUCKETS}
    n_intact_short = bucket_counts["INTACT_SHORT_ORF"]
    n_intact_std = bucket_counts["INTACT_STANDARD_ORF"]
    n_hit = int((searched["Call"] == "HIT").sum())
    nonzero = [f"{b}:{c}" for b, c in bucket_counts.items() if c > 0]
    return {
        "control_ok": ctl_ok,
        "searched": len(searched),
        "unsearched_errors": len(miss) - len(searched),
        "hit": n_hit,
        "intact_short_orf": n_intact_short,
        "intact_standard_orf": n_intact_std,
        "contig_break": bucket_counts["CONTIG_BREAK"],
        "split_orf": int((searched["Call"] == "SPLIT_ORF").sum()),
        "divergent": int((searched["Call"] == "DIVERGENT").sum()),
        "weak": int((searched["Call"] == "WEAK_HIT").sum()),
        "none": int((searched["Call"] == "NO_HIT").sum()),
        "reclassified_vs_163": n_reclass,
        "bucket_counts": bucket_counts,
        "bucket_summary": ", ".join(nonzero) if nonzero else "none",
    }


def apply_confirmation(wake_df: pd.DataFrame, confirm_df: pd.DataFrame) -> pd.DataFrame:
    """Return a copy of the KO table with Gnoto tBLASTn columns.

    KEGG counts are NOT rewritten; only INTACT_* HITs count as rescued for closed-loop priors.
    """
    out = wake_df.copy()
    out["tBLASTn_Checked"] = ""
    out["tBLASTn_Rescued"] = 0
    out["tBLASTn_Split_ORF"] = 0
    out["tBLASTn_Contig_Break"] = 0
    out["tBLASTn_Divergent"] = 0
    out["tBLASTn_Bucket"] = ""
    out["tBLASTn_Control"] = ""
    for i, r in out.iterrows():
        s = summarize_gene(confirm_df, r["Gene"])
        if not s:
            continue
        out.at[i, "tBLASTn_Checked"] = f"{s['searched']}/{int(r.get('N_Missing', 0) or 0)}"
        out.at[i, "tBLASTn_Control"] = "ok" if s["control_ok"] else "FAILED"
        out.at[i, "tBLASTn_Rescued"] = s["hit"] if s["control_ok"] else 0
        out.at[i, "tBLASTn_Split_ORF"] = s["split_orf"] if s["control_ok"] else 0
        out.at[i, "tBLASTn_Contig_Break"] = s["contig_break"] if s["control_ok"] else 0
        out.at[i, "tBLASTn_Divergent"] = s["divergent"]
        out.at[i, "tBLASTn_Bucket"] = s["bucket_summary"]
        if "Evidence_Type" in out.columns and "tBLASTn" not in str(r.get("Evidence_Type", "")):
            out.at[i, "Evidence_Type"] = str(r.get("Evidence_Type", "")) + "; tBLASTn-checked on missing genomes (Gnoto filter)"
    return out


def build_filter_report_df(confirm_df: pd.DataFrame) -> pd.DataFrame:
    """Dedicated machine-readable filter audit table (exported as `tblastn_filter_report.csv`)."""
    if confirm_df is None or confirm_df.empty:
        return pd.DataFrame(columns=FILTER_REPORT_COLUMNS)
    df = confirm_df.copy()
    if "Bucket" not in df.columns:
        df["Bucket"] = df["Call"]
    if "Legacy_Call" not in df.columns:
        df["Legacy_Call"] = df["Call"]
    if "Reclassified_vs_Legacy" not in df.columns:
        df["Reclassified_vs_Legacy"] = False
    if "Cov_Gap_pp" not in df.columns:
        if "Query_Cov_%" in df.columns and "Best_HSP_Cov_%" in df.columns:
            df["Cov_Gap_pp"] = (pd.to_numeric(df["Query_Cov_%"], errors="coerce") -
                                pd.to_numeric(df["Best_HSP_Cov_%"], errors="coerce")).round(1)
        else:
            df["Cov_Gap_pp"] = None
    for col in ("Query_Len_aa", "Subject_Len_bp", "Edge_Dist_bp"):
        if col not in df.columns:
            df[col] = None
    if "Filter_Status" not in df.columns:
        status_map = {"HIT": "RESCUED", "SPLIT_ORF": "SPLIT_EXCLUDED", "CONTIG_BREAK": "CONTIG_BREAK",
                      "DIVERGENT": "PARALOG_EXCLUDED", "WEAK_HIT": "FILTERED_NOISE", "NO_HIT": "NO_HIT"}
        df["Filter_Status"] = df["Call"].map(lambda c: status_map.get(c, c))
    if "Filter_Reason" not in df.columns:
        df["Filter_Reason"] = df.get("Note", "")
    ctl_ok_map = {}
    for g in df["Gene"].dropna().unique():
        s = summarize_gene(df, g)
        ctl_ok_map[g] = bool(s.get("control_ok", False))
    df["Passed_Rescue"] = df.apply(
        lambda r: (r["Role"] == "missing") and (r["Call"] == "HIT") and ctl_ok_map.get(r["Gene"], False),
        axis=1,
    )
    return df[[c for c in FILTER_REPORT_COLUMNS if c in df.columns]].copy()


def build_filter_summary_table(confirm_df: pd.DataFrame) -> pd.DataFrame:
    """Compact per-gene tBLASTn filter outcome table for embedding inside `dossier.md`."""
    if confirm_df is None or confirm_df.empty:
        return pd.DataFrame()
    rows = []
    for gene in dict.fromkeys(confirm_df["Gene"].dropna().tolist()):
        s = summarize_gene(confirm_df, gene)
        if not s:
            continue
        rows.append({
            "Gene": gene,
            "Control": "ok" if s["control_ok"] else "FAILED",
            "Searched": s["searched"],
            "Intact_Short": s["intact_short_orf"],
            "Intact_Std": s["intact_standard_orf"],
            "Contig_Break": s["contig_break"],
            "Split_ORF": s["split_orf"],
            "Divergent": s["divergent"],
            "Weak_Hit": s["weak"],
            "No_Hit": s["none"],
            "Chg_vs_163": s["reclassified_vs_163"],
        })
    return pd.DataFrame(rows)


def filter_summary_markdown(confirm_df: pd.DataFrame) -> str:
    """Markdown block embedded into `dossier.md` Section 2b documenting active filter rules & outcomes."""
    if confirm_df is None or confirm_df.empty:
        return "_tBLASTn confirmation has not been run for this organism._\n"
    miss = confirm_df[(confirm_df["Role"] == "missing") & (~confirm_df["Call"].isin(["NOT_SEARCHED", "ERROR", "NO_ASSEMBLY"]))]
    ctl = confirm_df[confirm_df["Role"] == "control"]
    ctl_pass = int((ctl["Call"] == "HIT").sum())
    bcol = "Bucket" if "Bucket" in miss.columns else "Call"
    bcounts = {b: int((miss[bcol] == b).sum()) for b in ALL_BUCKETS}
    n_reclass = int(miss["Reclassified_vs_Legacy"].fillna(False).astype(bool).sum()) if "Reclassified_vs_Legacy" in miss.columns else 0
    lines = [
        f"### tBLASTn Filter Configuration & Results (Gnoto v{CONFIRM_VERSION})",
        f"- **Active Filter Engine:** `gnoto_confirm.py` v{CONFIRM_VERSION} | Search: `tblastn -evalue 10 -word_size 2 -seg no -comp_based_stats 0`",
        f"- **Rules:** Intact `>= {HIT_MIN_ID:.0f}%` ID & `>= {SPLIT_MIN_HSP_COV:.0f}%` best-HSP cov (short `<{SHORT_ORF_MAX_AA} aa` also requires `E <= {MAX_EVALUE_SHORT_OR_DIV:.0e}`); "
        f"`CONTIG_BREAK` `>= {HIT_MIN_ID:.0f}%` ID, `< {SPLIT_MIN_HSP_COV:.0f}%` best-HSP cov, `<= {CONTIG_EDGE_BP} bp` from contig end (evaluated before `SPLIT_ORF`); "
        f"`SPLIT_ORF` `>= {HIT_MIN_ID:.0f}%` ID, `>= {HIT_MIN_COV:.0f}%` `qcovs`, `< {SPLIT_MIN_HSP_COV:.0f}%` best-HSP cov (interior); "
        f"`DIVERGENT` `{DIVERGENT_MIN_ID:.0f}-{HIT_MIN_ID:.0f}%` ID, **single-HSP `qcovhsp >= {DIVERGENT_MIN_HSP_COV:.0f}%`**, `E <= {MAX_EVALUE_SHORT_OR_DIV:.0e}` (legacy `qcovs >= 80%` removed).",
        f"- **Positive Controls Passed:** `{ctl_pass}/{len(ctl)}` | **Missing Genomes Searched:** `{len(miss)}` | **Reclassified vs. legacy:** `{n_reclass}`",
        "- **Missing-Genome Outcome Counts:** " + " | ".join(f"`{b}`: **{c}**" for b, c in bcounts.items()),
        "- **Audit Location:** The full per-row filter audit is reproduced inline below, so `tblastn_filter_report.csv` "
        "in the download ZIP is a machine-readable copy only — nothing in it is missing from this dossier.",
        "",
    ]
    stbl = build_filter_summary_table(confirm_df)
    if not stbl.empty:
        lines += ["#### Per-Gene Filter Summary", be.df_to_md(stbl), ""]
    if n_reclass > 0:
        chg = miss[miss["Reclassified_vs_Legacy"].fillna(False).astype(bool)][
            [c for c in ["Gene", "Kegg_Org", "Assembly", "Legacy_Call", "Bucket", "Identity_%", "Query_Cov_%", "Best_HSP_Cov_%", "Cov_Gap_pp", "Evalue", "Filter_Reason"] if c in miss.columns]
        ]
        lines += ["#### Rows Reclassified vs. the Legacy Classifier", be.df_to_md(chg), ""]
    rep = build_filter_report_df(confirm_df)
    if not rep.empty:
        lines += [
            "#### Per-Genome tBLASTn Calls & Full Filter Audit (every row; identical to `tblastn_filter_report.csv`)",
            "> `Passed_Rescue=True` requires all three: `Role=missing`, `Call=HIT`, and a passing positive control for that gene. "
            "`Cov_Gap_pp` is `qcovs` minus best-HSP coverage: a large gap with high identity is the fragmentation signature "
            "(`SPLIT_ORF`/`CONTIG_BREAK`), not a true absence.",
            be.df_to_md(rep),
            "",
        ]
    return "\n".join(lines)
