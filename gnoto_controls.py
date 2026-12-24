"""Gnoto Phase 2 — Synthetic Perturbation Controls & Threshold Validation Engine.

Builds known-truth damaged genomes from intact CDS loci and evaluates them directly
through Gnoto's live `gnoto_confirm.run_tblastn` and `gnoto_confirm.classify_hit_detail`
classifier. Replaces the circular self-genome positive control with empirical sensitivity
and specificity across all 6 protocol perturbation classes:

  1. intact            -> INTACT_SHORT_ORF (<100 aa) or INTACT_STANDARD_ORF (>=100 aa)
  2. clean_deletion    -> NO_HIT
  3. truncation_30pct  -> SPLIT_ORF (protocol target; exposes single-piece qcovs<80% behavior)
  4. truncation_60pct  -> SPLIT_ORF (protocol target; exposes single-piece qcovs<80% behavior)
  5. contig_edge_break -> CONTIG_BREAK (splits replicon inside CDS within <=75 bp of edge)
  6. frameshift        -> SPLIT_ORF (1 bp deletion or insertion at 40% through CDS)
  7. divergent         -> DIVERGENT (known paralog DNA or controlled ~52% AA-identity mutant)

Zero Streamlit dependency: runs both interactively inside Gnoto Tab 06 and headlessly
from CLI / Colab for the full 300-case thesis benchmark (5 genes x 10 genomes x 6 conditions).
"""
from __future__ import annotations

import argparse
import os
import random
import shutil
import tempfile
from pathlib import Path
from typing import Callable, Optional

import pandas as pd

import gnoto_confirm as gc

CONTROLS_VERSION = "2.1.1"

DEFAULT_CONDITIONS = [
    "intact",
    "clean_deletion",
    "truncation_60pct",
    "contig_edge_break",
    "frameshift",
    "divergent",
]

ALL_SUPPORTED_CONDITIONS = [
    "intact",
    "clean_deletion",
    "truncation_30pct",
    "truncation_60pct",
    "contig_edge_break",
    "frameshift",
    "divergent",
]

# Standard genetic code (DNA -> AA) for frame-safe divergent homolog synthesis
_CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Conservative / non-stop replacement codon map to synthesize ~50-55% AA identity homologs
# that remain alignable by tblastn (E <= 1e-3, qcovhsp >= 35%) without internal stops.
_CONSERVATIVE_SWAP = {
    "A": "G", "G": "A", "V": "I", "I": "V", "L": "M", "M": "L",
    "F": "Y", "Y": "F", "W": "F", "S": "T", "T": "S", "N": "Q",
    "Q": "N", "D": "E", "E": "D", "K": "R", "R": "K", "H": "K",
    "P": "A", "C": "S",
}
_AA_TO_CODON = {
    "A": "GCG", "C": "TGC", "D": "GAT", "E": "GAA", "F": "TTC",
    "G": "GGC", "H": "CAT", "I": "ATC", "K": "AAA", "L": "CTG",
    "M": "ATG", "N": "AAC", "P": "CCG", "Q": "CAG", "R": "CGT",
    "S": "AGC", "T": "ACC", "V": "GTG", "W": "TGG", "Y": "TAC",
}
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


# ---------------------------------------------------------------------------
# FASTA & sequence helpers
# ---------------------------------------------------------------------------
def revcomp(seq: str) -> str:
    return (seq or "").translate(_COMP)[::-1]


def read_fasta(path: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header = None
    chunks: list[str] = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks).upper()))
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line)
        if header is not None:
            records.append((header, "".join(chunks).upper()))
    return records


def parse_fasta_records(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header = None
    chunks: list[str] = []
    for line in (text or "").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks).upper()))
            header = line[1:].strip()
            chunks = []
        else:
            chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks).upper()))
    return records


def write_fasta(records: list[tuple[str, str]], path: str, width: int = 80) -> None:
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        for header, seq in records:
            fh.write(f">{header}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i : i + width] + "\n")


def find_contig_index(records: list[tuple[str, str]], contig_id: str) -> int:
    cid = str(contig_id).strip()
    for idx, (hdr, _) in enumerate(records):
        tok = hdr.split()[0]
        if tok == cid or hdr == cid:
            return idx
    raise KeyError(f"Contig '{contig_id}' not found in genome FASTA.")


def synthesize_divergent_cds(
    cds_dna: str,
    strand: str = "+",
    target_aa_identity: float = 0.52,
    rng: Optional[random.Random] = None,
) -> str:
    """Create a frame-preserving divergent homolog DNA (~target_aa_identity) with conservative
    substitutions so tblastn finds a single full-length HSP at ~50-55% identity (testing the
    70% ortholog / 35% divergent floor cleanly when no biological paralog FASTA is supplied)."""
    rng = rng or random.Random(42)
    coding = cds_dna.upper() if strand == "+" else revcomp(cds_dna.upper())
    n_codons = len(coding) // 3
    if n_codons < 6:
        return cds_dna
    tail = coding[n_codons * 3 :]
    codons = [coding[3 * i : 3 * i + 3] for i in range(n_codons)]

    # Preserve start codon (0) and terminal stop codon (last), mutate interior codons uniformly
    mutable = [i for i in range(1, n_codons - 1) if _CODON_TABLE.get(codons[i], "*") != "*"]
    n_mutate = max(1, int(round(len(mutable) * (1.0 - max(0.38, min(0.66, target_aa_identity))))))
    chosen = set(rng.sample(mutable, min(n_mutate, len(mutable))))

    out_codons = list(codons)
    for idx in chosen:
        aa = _CODON_TABLE.get(codons[idx], "A")
        new_aa = _CONSERVATIVE_SWAP.get(aa, "A")
        out_codons[idx] = _AA_TO_CODON.get(new_aa, "GCG")

    mut_coding = "".join(out_codons) + tail
    return mut_coding if strand == "+" else revcomp(mut_coding)


# ---------------------------------------------------------------------------
# Auto-locate CDS coordinates in raw DNA via Gnoto's live tblastn
# ---------------------------------------------------------------------------
def locate_cds_by_tblastn(
    query_faa: str,
    genome_fna: str,
    blast_fn: Optional[Callable] = None,
) -> dict:
    """Find the best intact ortholog locus in raw genome DNA (no GFF required)."""
    blast_fn = blast_fn or gc.run_tblastn
    hits = blast_fn(query_faa, genome_fna)
    if not hits:
        raise ValueError("No tBLASTn hit found in target genome; cannot auto-locate intact CDS.")
    best = max(hits, key=lambda h: float(h["bitscore"]))
    sstart = int(best["sstart"])
    send = int(best["send"])
    strand = "+" if sstart <= send else "-"
    return {
        "contig_id": str(best["sseqid"]),
        "start_1b": min(sstart, send),
        "end_1b": max(sstart, send),
        "strand": strand,
        "pident": float(best["pident"]),
        "qcovhsp": float(best.get("qcovhsp", best["qcov"])),
        "slen": best.get("slen"),
    }


# ---------------------------------------------------------------------------
# Perturbation generator (strand-aware, 1-based inclusive coordinates)
# ---------------------------------------------------------------------------
def expected_bucket(condition: str, qlen_aa: int) -> str:
    if condition == "intact":
        return "INTACT_SHORT_ORF" if int(qlen_aa) < gc.SHORT_ORF_MAX_AA else "INTACT_STANDARD_ORF"
    if condition == "clean_deletion":
        return "NO_HIT"
    if condition in ("truncation", "truncation_30pct", "truncation_60pct"):
        return "SPLIT_ORF"
    if condition == "contig_edge_break":
        return "CONTIG_BREAK"
    if condition == "frameshift":
        return "SPLIT_ORF"
    if condition == "divergent":
        return "DIVERGENT"
    raise ValueError(f"Unsupported perturbation condition: {condition}")


def apply_perturbation(
    records: list[tuple[str, str]],
    contig_id: str,
    start_1b: int,
    end_1b: int,
    strand: str,
    condition: str,
    *,
    trunc_frac: Optional[float] = None,
    frameshift_mode: str = "del",
    edge_break_frac: float = 0.60,
    edge_pad_bp: int = 20,
    paralog_dna: str = "",
    divergent_target_id: float = 0.52,
    rng: Optional[random.Random] = None,
) -> tuple[list[tuple[str, str]], str]:
    """Return `(perturbed_fasta_records, edit_note)` for one synthetic control case."""
    rng = rng or random.Random(42)
    out = list(records)
    cidx = find_contig_index(out, contig_id)
    hdr, seq = out[cidx]

    s0 = int(start_1b) - 1
    e0 = int(end_1b)
    if not (0 <= s0 < e0 <= len(seq)):
        raise ValueError(
            f"Coordinates {start_1b}..{end_1b} out of bounds for {contig_id} (len={len(seq)})"
        )

    left = seq[:s0]
    cds = seq[s0:e0]
    right = seq[e0:]
    cds_len = len(cds)

    if condition == "intact":
        return out, f"unmodified CDS ({cds_len} bp, strand={strand})"

    if condition == "clean_deletion":
        out[cidx] = (hdr, left + right)
        return out, f"excised full CDS ({cds_len} bp at {contig_id}:{start_1b}-{end_1b})"

    if condition in ("truncation", "truncation_30pct", "truncation_60pct"):
        if trunc_frac is None:
            trunc_frac = 0.30 if condition == "truncation_30pct" else 0.60
        keep_bp = max(6, int(round(cds_len * trunc_frac)))
        kept = cds[:keep_bp] if strand == "+" else cds[cds_len - keep_bp :]
        out[cidx] = (hdr, left + kept + right)
        return out, f"5' truncation kept {trunc_frac*100:.0f}% ({keep_bp}/{cds_len} bp, strand={strand})"

    if condition == "frameshift":
        offset = max(6, min(cds_len - 6, int(round(cds_len * 0.40))))
        cut = offset if strand == "+" else (cds_len - offset)
        if frameshift_mode == "ins":
            base = "A" if cds[cut] != "A" else "C"
            mut = cds[:cut] + base + cds[cut:]
            note = f"inserted 1 bp ({base}) at 40% of CDS (local={cut}, strand={strand})"
        else:
            mut = cds[:cut] + cds[cut + 1 :]
            note = f"deleted 1 bp at 40% of CDS (local={cut}, strand={strand})"
        out[cidx] = (hdr, left + mut + right)
        return out, note

    if condition == "contig_edge_break":
        split_offset = max(6, min(cds_len - 6, int(round(cds_len * edge_break_frac))))
        cut_abs = s0 + (split_offset if strand == "+" else (cds_len - split_offset))
        pad_n = max(0, int(edge_pad_bp))
        pad_a = "".join(rng.choice("ACGT") for _ in range(pad_n)) if pad_n else ""
        pad_b = "".join(rng.choice("ACGT") for _ in range(pad_n)) if pad_n else ""
        contig_a = seq[:cut_abs] + pad_a
        contig_b = pad_b + seq[cut_abs:]
        tok = hdr.split()[0]
        rest = hdr[len(tok) :]
        out[cidx : cidx + 1] = [
            (f"{tok}_edgeA{rest}", contig_a),
            (f"{tok}_edgeB{rest}", contig_b),
        ]
        return (
            out,
            f"split replicon at {edge_break_frac*100:.0f}% of CDS (pos={cut_abs}, pad={pad_n} bp <= {gc.CONTIG_EDGE_BP} bp)",
        )

    if condition == "divergent":
        if paralog_dna and paralog_dna.strip():
            clean_p = "".join(paralog_dna.split()).upper()
            out[cidx] = (hdr, left + clean_p + right)
            return out, f"replaced ortholog ({cds_len} bp) with known paralog DNA ({len(clean_p)} bp)"
        syn_div = synthesize_divergent_cds(cds, strand=strand, target_aa_identity=divergent_target_id, rng=rng)
        out[cidx] = (hdr, left + syn_div + right)
        return out, f"synthetic divergent homolog (~{divergent_target_id*100:.0f}% target AA ID, frame-preserved)"

    raise ValueError(f"Unknown condition: {condition}")


# ---------------------------------------------------------------------------
# Scoring, confusion matrix, per-bucket sensitivity/specificity & Rule of Three
# ---------------------------------------------------------------------------
def evaluate_single_target(
    *,
    organism: str,
    genome_id: str,
    gene: str,
    query_header: str,
    query_protein_seq: str,
    genome_records: list[tuple[str, str]],
    conditions: Optional[list[str]] = None,
    contig_id: Optional[str] = None,
    start_1b: Optional[int] = None,
    end_1b: Optional[int] = None,
    strand: Optional[str] = None,
    paralog_dna: str = "",
    frameshift_mode: str = "del",
    edge_break_frac: float = 0.60,
    edge_pad_bp: int = 20,
    divergent_target_id: float = 0.52,
    seed: int = 42,
    min_id: float = gc.HIT_MIN_ID,
    min_hsp_cov: float = gc.SPLIT_MIN_HSP_COV,
    min_cov: float = gc.HIT_MIN_COV,
    contig_edge_bp: int = gc.CONTIG_EDGE_BP,
    div_min_hsp_cov: float = gc.DIVERGENT_MIN_HSP_COV,
    max_evalue: float = gc.MAX_EVALUE_SHORT_OR_DIV,
    blast_fn: Optional[Callable] = None,
    progress: Optional[Callable] = None,
) -> list[dict]:
    """Run selected perturbations for one (genome, gene) target through Gnoto's live classifier."""
    blast_fn = blast_fn or gc.run_tblastn
    conds = list(conditions or DEFAULT_CONDITIONS)
    qlen_aa = len((query_protein_seq or "").replace("*", "").strip())
    rng = random.Random(seed)
    rows: list[dict] = []

    with tempfile.TemporaryDirectory(prefix="gnoto_ctrl_") as tmp:
        qfaa = os.path.join(tmp, f"{gene}.faa")
        with open(qfaa, "w", encoding="utf-8") as fh:
            fh.write(f">{query_header or gene}\n{query_protein_seq.strip()}\n")

        orig_fna = os.path.join(tmp, f"{genome_id}_orig.fna")
        write_fasta(genome_records, orig_fna)

        if not (contig_id and start_1b and end_1b and strand):
            loc = locate_cds_by_tblastn(qfaa, orig_fna, blast_fn=blast_fn)
            contig_id = loc["contig_id"]
            start_1b = loc["start_1b"]
            end_1b = loc["end_1b"]
            strand = loc["strand"]

        for idx, cond in enumerate(conds):
            if progress:
                progress(f"{genome_id} | {gene} | {cond}", idx, len(conds))
            pert_recs, note = apply_perturbation(
                genome_records,
                contig_id=contig_id,
                start_1b=int(start_1b),
                end_1b=int(end_1b),
                strand=str(strand),
                condition=cond,
                frameshift_mode=frameshift_mode,
                edge_break_frac=edge_break_frac,
                edge_pad_bp=edge_pad_bp,
                paralog_dna=paralog_dna,
                divergent_target_id=divergent_target_id,
                rng=rng,
            )
            pert_fna = os.path.join(tmp, f"{genome_id}_{gene}_{cond}.fna")
            write_fasta(pert_recs, pert_fna)

            hits = blast_fn(qfaa, pert_fna)
            detail = gc.classify_hit_detail(
                hits,
                query_len=qlen_aa,
                min_cov=min_cov,
                min_id=min_id,
                min_hsp_cov=min_hsp_cov,
                div_min_hsp_cov=div_min_hsp_cov,
                max_evalue=max_evalue,
                contig_edge_bp=contig_edge_bp,
            )
            exp = expected_bucket(cond, qlen_aa)
            act = detail["bucket"]
            exp_rescue = cond == "intact"
            act_rescue = bool(detail["passed_rescue"])
            best = detail.get("best")

            rows.append({
                "Case_ID": f"{genome_id}__{gene}__{cond}",
                "Organism": organism,
                "Genome_ID": genome_id,
                "Gene": gene,
                "Query_Len_aa": qlen_aa,
                "Condition": cond,
                "Expected_Bucket": exp,
                "Actual_Bucket": act,
                "Actual_Call": detail["call"],
                "Expected_Rescue": exp_rescue,
                "Passed_Rescue": act_rescue,
                "Exact_Match": (exp == act),
                "Rescue_Decision_Correct": (exp_rescue == act_rescue),
                "Identity_%": round(float(best["pident"]), 1) if best else 0.0,
                "Query_Cov_%": round(float(best["qcov"]), 1) if best else 0.0,
                "Best_HSP_Cov_%": round(float(best.get("qcovhsp", best["qcov"])), 1) if best else 0.0,
                "Edge_Dist_bp": detail.get("edge_dist_bp"),
                "Evalue": f"{float(best['evalue']):.1e}" if best else "",
                "Filter_Status": detail["filter_status"],
                "Filter_Reason": detail["filter_reason"],
                "Edit_Note": note,
            })
    return rows


def run_live_session_controls(
    wake_df: pd.DataFrame,
    organism: str,
    genes: list[str],
    conditions: Optional[list[str]] = None,
    *,
    frameshift_mode: str = "del",
    edge_break_frac: float = 0.60,
    edge_pad_bp: int = 20,
    divergent_target_id: float = 0.52,
    min_id: float = gc.HIT_MIN_ID,
    min_hsp_cov: float = gc.SPLIT_MIN_HSP_COV,
    contig_edge_bp: int = gc.CONTIG_EDGE_BP,
    getter: Optional[Callable] = None,
    fetch_genome: Optional[Callable] = None,
    blast_fn: Optional[Callable] = None,
    progress: Optional[Callable] = None,
) -> pd.DataFrame:
    """One-click interactive Phase 2 test directly from Gnoto's active session KO table.

    Fetches each selected gene's KEGG query protein + its carrier assembly FASTA, auto-locates
    the intact CDS, applies all selected perturbations, and classifies them with Gnoto's live
    thresholds. Keeps runtime fast (typically 1-3 genes x 6 conditions = 6-18 tblastn calls).
    """
    if wake_df is None or wake_df.empty or not genes:
        return pd.DataFrame()
    conds = list(conditions or DEFAULT_CONDITIONS)
    sub = wake_df[wake_df["Gene"].isin(genes)].copy()
    all_rows: list[dict] = []
    genome_cache: dict[str, list[tuple[str, str]]] = {}

    with tempfile.TemporaryDirectory(prefix="gnoto_live_ctrl_") as tmp:
        fetcher = fetch_genome or (lambda acc: gc.fetch_assembly_fasta(acc, tmp))
        total_steps = max(1, len(sub) * len(conds))
        done_steps = 0

        for _, r in sub.iterrows():
            gene = str(r["Gene"])
            locus = str(r.get("Example_Locus", "") or "")
            if ":" not in locus:
                continue
            kegg_org = locus.split(":")[0]
            header, seq = gc.fetch_query_protein(locus, getter=getter)
            acc = gc.assembly_for_kegg_org(kegg_org, getter=getter)
            if not acc:
                raise ValueError(f"No assembly accession found in KEGG for {kegg_org} ({gene}).")
            if acc not in genome_cache:
                fna_path = fetcher(acc)
                genome_cache[acc] = read_fasta(fna_path)

            def _sub_prog(msg, i, n):
                if progress:
                    progress(msg, done_steps + i, total_steps)

            rows = evaluate_single_target(
                organism=organism,
                genome_id=f"{kegg_org} ({acc})",
                gene=gene,
                query_header=header,
                query_protein_seq=seq,
                genome_records=genome_cache[acc],
                conditions=conds,
                frameshift_mode=frameshift_mode,
                edge_break_frac=edge_break_frac,
                edge_pad_bp=edge_pad_bp,
                divergent_target_id=divergent_target_id,
                min_id=min_id,
                min_hsp_cov=min_hsp_cov,
                contig_edge_bp=contig_edge_bp,
                blast_fn=blast_fn,
                progress=_sub_prog,
            )
            all_rows.extend(rows)
            done_steps += len(conds)

    return pd.DataFrame(all_rows)


def compute_control_scorecard(pred_df: pd.DataFrame) -> dict:
    """Compute confusion matrix, per-bucket sensitivity/specificity, and Rule-of-Three bounds."""
    if pred_df is None or pred_df.empty:
        return {
            "n_cases": 0,
            "exact_accuracy_pct": 0.0,
            "rescue_sensitivity_pct": 0.0,
            "rescue_specificity_pct": 0.0,
            "false_rescues": 0,
            "n_negative_controls": 0,
            "rule_of_three_upper_95_pct": None,
            "confusion_matrix": pd.DataFrame(),
            "bucket_metrics": pd.DataFrame(),
            "failures": pd.DataFrame(),
        }

    df = pred_df.copy()
    if "Expected_Bucket" not in df.columns and "expected_call" in df.columns:
        df["Expected_Bucket"] = df["expected_call"]
    if "Actual_Bucket" not in df.columns and "actual_call" in df.columns:
        df["Actual_Bucket"] = df["actual_call"]
    if "Exact_Match" not in df.columns:
        df["Exact_Match"] = df["Expected_Bucket"] == df["Actual_Bucket"]
    if "Expected_Rescue" not in df.columns:
        df["Expected_Rescue"] = df["Expected_Bucket"].isin(["INTACT_SHORT_ORF", "INTACT_STANDARD_ORF"])
    if "Passed_Rescue" not in df.columns:
        df["Passed_Rescue"] = df["Actual_Bucket"].isin(["INTACT_SHORT_ORF", "INTACT_STANDARD_ORF"])
    if "Rescue_Decision_Correct" not in df.columns:
        df["Rescue_Decision_Correct"] = df["Expected_Rescue"] == df["Passed_Rescue"]

    cm = pd.crosstab(
        df["Expected_Bucket"],
        df["Actual_Bucket"],
        rownames=["Expected"],
        colnames=["Actual"],
    )

    buckets = sorted(set(df["Expected_Bucket"].dropna()) | set(df["Actual_Bucket"].dropna()))
    mrows = []
    for b in buckets:
        tp = int(((df["Expected_Bucket"] == b) & (df["Actual_Bucket"] == b)).sum())
        fn = int(((df["Expected_Bucket"] == b) & (df["Actual_Bucket"] != b)).sum())
        fp = int(((df["Expected_Bucket"] != b) & (df["Actual_Bucket"] == b)).sum())
        tn = int(((df["Expected_Bucket"] != b) & (df["Actual_Bucket"] != b)).sum())
        sens = round(100.0 * tp / (tp + fn), 1) if (tp + fn) > 0 else None
        spec = round(100.0 * tn / (tn + fp), 1) if (tn + fp) > 0 else None
        prec = round(100.0 * tp / (tp + fp), 1) if (tp + fp) > 0 else None
        mrows.append({
            "Bucket": b, "TP": tp, "FN": fn, "FP": fp, "TN": tn,
            "Sensitivity_%": sens, "Specificity_%": spec, "Precision_%": prec,
        })

    pos = df[df["Expected_Rescue"].astype(bool)]
    neg = df[~df["Expected_Rescue"].astype(bool)]
    tp_r = int(pos["Passed_Rescue"].astype(bool).sum())
    fp_r = int(neg["Passed_Rescue"].astype(bool).sum())
    tn_r = int((~neg["Passed_Rescue"].astype(bool)).sum())
    r_sens = round(100.0 * tp_r / len(pos), 1) if len(pos) else 0.0
    r_spec = round(100.0 * tn_r / len(neg), 1) if len(neg) else 0.0
    rule3 = round(100.0 * (3.0 / len(neg)), 2) if (len(neg) > 0 and fp_r == 0) else None

    return {
        "n_cases": int(len(df)),
        "exact_accuracy_pct": round(100.0 * float(df["Exact_Match"].mean()), 1),
        "rescue_sensitivity_pct": r_sens,
        "rescue_specificity_pct": r_spec,
        "n_positive_controls": int(len(pos)),
        "n_negative_controls": int(len(neg)),
        "false_rescues": fp_r,
        "rule_of_three_upper_95_pct": rule3,
        "confusion_matrix": cm,
        "bucket_metrics": pd.DataFrame(mrows),
        "failures": df[~df["Exact_Match"]].copy(),
    }


def scorecard_markdown(pred_df: pd.DataFrame) -> str:
    """Thesis-ready Markdown report for Phase 2 controls (ready for dossier / viva)."""
    sc = compute_control_scorecard(pred_df)
    if sc["n_cases"] == 0:
        return "_No synthetic control cases evaluated yet._\n"
    lines = [
        f"## Phase 2 Synthetic Perturbation Controls (Gnoto v{CONTROLS_VERSION})",
        f"- **Total Synthetic Cases:** `{sc['n_cases']}` (`{sc['n_positive_controls']}` intact positives, `{sc['n_negative_controls']}` damaged/absent/divergent negatives)",
        f"- **Binary Rescue Sensitivity (Intact Found):** `{sc['rescue_sensitivity_pct']}%`",
        f"- **Binary Rescue Specificity (Damaged/Absent Not Rescued):** `{sc['rescue_specificity_pct']}%` (`{sc['false_rescues']}` false rescues)",
        f"- **Exact 7-Bucket Classification Accuracy:** `{sc['exact_accuracy_pct']}%`",
    ]
    if sc["rule_of_three_upper_95_pct"] is not None:
        lines.append(
            f"- **False-Rescue Upper 95% Bound (Rule of Three, 3/n):** `< {sc['rule_of_three_upper_95_pct']}%` "
            f"(never write 0% for zero events in n={sc['n_negative_controls']} negative trials)."
        )
    lines += ["", "### Confusion Matrix (Expected Rows x Actual Columns)"]
    try:
        lines.append(sc["confusion_matrix"].reset_index().to_markdown(index=False))
    except Exception:
        lines.append(sc["confusion_matrix"].to_string())
    lines += ["", "### Per-Bucket Sensitivity & Specificity"]
    try:
        lines.append(sc["bucket_metrics"].to_markdown(index=False))
    except Exception:
        lines.append(sc["bucket_metrics"].to_string(index=False))
    if not sc["failures"].empty:
        lines += ["", f"### Discrepant Cases ({len(sc['failures'])})"]
        cols = [c for c in ["Case_ID", "Condition", "Expected_Bucket", "Actual_Bucket", "Identity_%", "Query_Cov_%", "Best_HSP_Cov_%", "Edge_Dist_bp", "Filter_Reason"] if c in sc["failures"].columns]
        try:
            lines.append(sc["failures"][cols].to_markdown(index=False))
        except Exception:
            lines.append(sc["failures"][cols].to_string(index=False))
    lines += [
        "",
        "### Interpretation Notes (Clean Deletions & Precedence)",
        "- Under `tblastn -evalue 10` on multi-Mbp genomes, deleting a single-copy gene typically yields filtered random noise (`WEAK_HIT`, `Passed_Rescue=False`) rather than literal zero alignments (`NO_HIT`).",
        "- Deleting a gene in a genome that carries a native paralog (e.g., *P. aeruginosa* PAO1 `dctA` 50%-ID paralog) legitimately unmasks that paralog as `DIVERGENT` (`Passed_Rescue=False`).",
    ]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Headless CLI for full 300-case unattended thesis benchmark (5 genes x 10 genomes x 6)
# ---------------------------------------------------------------------------
def _cli_run_manifest(args: argparse.Namespace) -> None:
    if not gc.blast_available():
        raise SystemExit("ERROR: NCBI BLAST+ ('tblastn') is required on PATH.")
    targets = pd.read_csv(args.targets)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    conds = [c.strip() for c in args.conditions.split(",") if c.strip()]
    rows: list[dict] = []
    for idx, r in targets.iterrows():
        q_recs = read_fasta(str(r["query_protein_fasta"]))
        g_recs = read_fasta(str(r["genome_fasta"]))
        p_path = str(r.get("paralog_dna_fasta", "") or "").strip()
        p_dna = read_fasta(p_path)[0][1] if p_path and p_path.lower() != "nan" else ""
        res = evaluate_single_target(
            organism=str(r.get("organism", "Unknown")),
            genome_id=str(r["genome_id"]),
            gene=str(r["gene"]),
            query_header=q_recs[0][0],
            query_protein_seq=q_recs[0][1],
            genome_records=g_recs,
            conditions=conds,
            contig_id=str(r["contig_id"]) if pd.notna(r.get("contig_id")) else None,
            start_1b=int(r["start_1b"]) if pd.notna(r.get("start_1b")) else None,
            end_1b=int(r["end_1b"]) if pd.notna(r.get("end_1b")) else None,
            strand=str(r["strand"]) if pd.notna(r.get("strand")) else None,
            paralog_dna=p_dna,
            frameshift_mode=args.frameshift_mode,
            edge_pad_bp=args.edge_pad_bp,
            seed=args.seed + int(idx),
        )
        rows.extend(res)
        print(f"Completed target {idx + 1}/{len(targets)}: {r['genome_id']} / {r['gene']}")

    pred_df = pd.DataFrame(rows)
    sc = compute_control_scorecard(pred_df)
    pred_df.to_csv(outdir / "phase2_predictions.csv", index=False)
    sc["confusion_matrix"].to_csv(outdir / "phase2_confusion_matrix.csv")
    sc["bucket_metrics"].to_csv(outdir / "phase2_bucket_metrics.csv", index=False)
    sc["failures"].to_csv(outdir / "phase2_failures.csv", index=False)
    (outdir / "phase2_report.md").write_text(scorecard_markdown(pred_df), encoding="utf-8")
    print(f"Done! {sc['n_cases']} cases -> Exact accuracy {sc['exact_accuracy_pct']}% | Rescue Sens {sc['rescue_sensitivity_pct']}% | Rescue Spec {sc['rescue_specificity_pct']}%")


def main() -> None:
    p = argparse.ArgumentParser(description="Gnoto Phase 2 Synthetic Perturbation Benchmark CLI")
    sub = p.add_subparsers(dest="cmd", required=True)
    rm = sub.add_parser("run-manifest", help="Run batch synthetic controls from a targets CSV")
    rm.add_argument("--targets", required=True, help="CSV with genome_id, genome_fasta, gene, query_protein_fasta (+ optional coords)")
    rm.add_argument("--outdir", default="phase2_results", help="Output directory")
    rm.add_argument("--conditions", default=",".join(DEFAULT_CONDITIONS), help="Comma-separated conditions")
    rm.add_argument("--frameshift-mode", choices=["del", "ins"], default="del")
    rm.add_argument("--edge-pad-bp", type=int, default=20)
    rm.add_argument("--seed", type=int, default=42)
    rm.set_defaults(func=_cli_run_manifest)
    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
