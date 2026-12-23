"""Gnoto v2.0.0 automatic verification layer (formerly OPUS 1.6.3).

Every module's output is re-checked by an independent route (recomputation, cross-field consistency,
plausibility ranges, or a second database) and given a verdict:

    PASS  independent check agrees
    WARN  plausible but needs a human look (or an assumption was made)
    FAIL  internally inconsistent / provably wrong - do not use
    INFO  context the reader should know
    SKIP  could not be checked (missing input or no network)

Offline checks (run_offline) need no network and run on every dossier.
Online checks (run_online) cross-validate KEGG loci against KEGG's own record and UniProt.

A PASS means "no contradiction found", never "biologically proven".
"""
from __future__ import annotations

import re
from typing import Callable, Optional

import pandas as pd
import primer3
from Bio.Seq import Seq
from Bio.SeqUtils.ProtParam import ProteinAnalysis

import bio_engine as be

PASS, WARN, FAIL, INFO, SKIP = "PASS", "WARN", "FAIL", "INFO", "SKIP"
_ORDER = {FAIL: 0, WARN: 1, SKIP: 2, INFO: 3, PASS: 4}

# Native M13 precursor facts (UniProt P69539 gVIII / P03661 gIII): leader peptide lengths.
KNOWN_LEADER_AA = {"pVIII": 23, "pIII": 18}
KNOWN_MATURE_AA = {"pVIII": 50}
NATIVE_PVIII_PRECURSOR = "MKKSLVLKASVAVATLVPMLSFAAEGDDPAKAAFNSLQASATEYIGYAWAMVVVIVGATIGIKLFKKFTSKAS"

# Expected product keywords and generous protein-length windows (aa) per KO gene, used by the online
# cross-check and the offline length sanity check. Windows are deliberately wide: they catch a wrong
# locus (e.g. a neighbouring gene), not natural strain variation.
EXPECTED = {
    # gene: (expected product words, (min_aa, max_aa), words that mean the WRONG paralog was picked)
    "dctA": (["dicarboxylate", "dctA", "carrier"], (380, 520), []),
    "aceE": (["pyruvate dehydrogenase", "aceE"], (800, 1000), []),
    # K01775 covers BOTH alanine racemases: biosynthetic alr and catabolic dadX. A locus whose
    # product says "biosynthetic" is alr, not the catabolic gene this axis claims.
    "dadX": (["alanine racemase", "dadX"], (300, 420), ["biosynthetic", "alr"]),
    "dadA": (["d-amino acid dehydrogenase", "dadA"], (380, 500), []),
    "mtlK": (["abc", "atp-binding", "mannitol", "maltose", "sugar", "mtlK"], (280, 450), []),
    "mtlD": (["mannitol", "dehydrogenase", "mtlD"], (350, 560), []),
    "hpf": (["hibernation", "ribosome-associated", "hpf", "yfia", "raia", "yhbh", "sigma(54) modulation", "sigma-54 modulation", "rpox"], (80, 260), []),
    "rmf": (["ribosome modulation", "rmf"], (40, 100), []),
    "hflX": (["hflx", "gtpase", "gtp-binding"], (330, 520), []),
}

# KEGG often answers "(RefSeq) hypothetical protein" / "GTP-binding protein": uninformative, not wrong.
_UNINFORMATIVE = re.compile(r"hypothetical|uncharacteri[sz]ed|^\(refseq\)\s*(protein)?$", re.IGNORECASE)


def _expected(gene):
    kws, win, bad = EXPECTED.get(gene, ([], (0, 10**9), []))
    return kws, win, bad


def check_product_name(gene: str, name: str):
    """Return (status, detail) for a product name from KEGG or UniProt.
    FAIL  - name contains a word that means a different paralog was picked
    WARN  - name mentions none of the expected words
    INFO  - name is uninformative (hypothetical / bare 'protein')
    PASS  - name is consistent"""
    kws, _, bad = _expected(gene)
    low = (name or "").lower()
    hit_bad = [w for w in bad if w.lower() in low]
    if hit_bad:
        return FAIL, (f"product name says {hit_bad!r}: this locus is a different paralog from the one this "
                      f"axis claims for {gene}. Pick the correct locus or correct the axis description.")
    if not low.strip():
        return SKIP, "no product name returned"
    if _UNINFORMATIVE.search(low.replace("(refseq)", "").strip() or "x") and not any(w.lower() in low for w in kws):
        return INFO, f"KEGG/UniProt name is uninformative ({name!r}); cannot confirm identity from the name alone."
    if kws and not any(w.lower() in low for w in kws):
        return WARN, f"name {name!r} mentions none of {kws}"
    if gene == "mtlK" and ("maltose" in low or "malk" in low) and "mannitol" not in low:
        return WARN, (f"name {name!r} is the MALTOSE transporter ATP-binding subunit (K10111 is MalK-type), "
                      "not a mannitol one: this hit does not support mannitol uptake.")
    return PASS, "product name consistent"


def _row(module, check, status, detail):
    return {"Module": module, "Check": check, "Status": status, "Detail": detail}


# ------------------------------------------------------------------------------------------------
# Offline checks
# ------------------------------------------------------------------------------------------------
def verify_atlas(ncbi: Optional[dict], bd: Optional[dict]) -> list:
    out = []
    if ncbi and bd and bd.get("found"):
        ok, note = be.check_strain_match(ncbi.get("genome_strain", ""), bd.get("strain_designation", ""))
        out.append(_row("Atlas", "Genome strain == phenotype strain", PASS if ok else WARN, note))
        if bd.get("is_type_strain") == "yes" and not ok:
            out.append(_row("Atlas", "BacDive designation list", INFO,
                            "BacDive entry is the type strain but its designation list contains other strain names "
                            "(e.g. PA7). Open the BacDive page and confirm which designation your phenotype data belong to."))
    elif ncbi or bd:
        out.append(_row("Atlas", "Genome strain == phenotype strain", SKIP, "Only one of NCBI/BacDive returned a record."))
    if bd and bd.get("found"):
        blanks = [k for k in ("spore_formation", "biosafety_level", "optimal_ph", "motility", "oxygen_tolerance")
                  if str(bd.get(k, "")).strip().lower() in {"", "not listed", "n/a", "none"}]
        if blanks:
            out.append(_row("Atlas", "BacDive fields populated", WARN,
                            f"Empty fields: {', '.join(blanks)}. Do not cite these; look up biosafety level (RG/BSL) "
                            "from ABSA / DSMZ risk-group tables."))
        else:
            out.append(_row("Atlas", "BacDive fields populated", PASS, "All key fields populated."))
    if ncbi:
        acc = str(ncbi.get("accession", ""))
        out.append(_row("Atlas", "Assembly accession format", PASS if re.fullmatch(r"GC[AF]_\d{9}\.\d+", acc) else FAIL,
                        f"accession={acc}"))
    return out


def verify_wake_table(df: pd.DataFrame, total: int) -> list:
    out = []
    if df is None or df.empty:
        return out
    bad, noload, trunc = [], [], []
    for _, r in df.iterrows():
        m = re.fullmatch(r"(\d+)/(\d+)", str(r.get("Strains", "")))
        if not m:
            bad.append(f"{r.get('Gene')}: unparsable Strains")
            continue
        hit, tot = int(m.group(1)), int(m.group(2))
        if tot != total:
            bad.append(f"{r['Gene']}: denominator {tot} != genome count {total}")
        if abs(round(100.0 * hit / max(tot, 1), 1) - float(r.get("Conservation_%", -1))) > 0.1:
            bad.append(f"{r['Gene']}: Conservation_% does not match {hit}/{tot}")
        if "Missing_Strains" in df.columns:
            listed = [x for x in str(r["Missing_Strains"]).split(",") if x.strip()]
            if len(listed) != tot - hit:
                bad.append(f"{r['Gene']}: {tot - hit} strains missing but {len(listed)} listed")
        else:
            if str(r.get("Status", "")).startswith("Variable") and (tot - hit) > 5:
                trunc.append(r["Gene"])
        loc = str(r.get("Example_Locus", ""))
        if loc == "Not found" and hit > 0:
            bad.append(f"{r['Gene']}: hits but no example locus")
        if loc != "Not found" and ":" not in loc:
            noload.append(r["Gene"])
    out.append(_row("KEGG KO", "Counts, % and missing-strain list agree", FAIL if bad else PASS,
                    "; ".join(bad) if bad else f"{len(df)} KO rows internally consistent."))
    if trunc:
        out.append(_row("KEGG KO", "Missing-strain list complete", WARN,
                        f"Table made by an older Gnoto/OPUS: >5 strains missing for {', '.join(trunc)} but only 5 were listed. "
                        "Re-run with Gnoto >=2.0.0."))
    if noload:
        out.append(_row("KEGG KO", "Locus format", FAIL, f"Malformed example locus for: {', '.join(noload)}"))
    if "Locus_Choice_Basis" in df.columns:
        arb = df[df["Locus_Choice_Basis"] == "arbitrary"]
        if not arb.empty:
            out.append(_row("KEGG KO", "Example locus resolved to the right paralog", WARN,
                            "Could not tell which locus is the named gene for " + ", ".join(arb["Gene"])
                            + "; KEGG's first locus was used. Confirm the locus by hand."))
        else:
            out.append(_row("KEGG KO", "Example locus resolved to the right paralog", PASS,
                            "Each example locus matches its gene by KEGG symbol/definition or is the only locus for that KO."))
    if "N_Loci_Example_Org" in df.columns:
        par = df[df["N_Loci_Example_Org"].fillna(1).astype(int) > 1]
        if not par.empty:
            def _desc(r):
                return (f"{r['Gene']}: {int(r['N_Loci_Example_Org'])} loci in {str(r['Example_Locus']).split(':')[0]} "
                        f"({r.get('All_Loci_Example_Org', '')}) -> used {r['Example_Locus']}")
            basis = par["Locus_Choice_Basis"] if "Locus_Choice_Basis" in par.columns else pd.Series([""] * len(par), index=par.index)
            resolved = par[basis.isin(["symbol", "definition"])]
            unresolved = par[~basis.isin(["symbol", "definition"])]
            if not resolved.empty:
                out.append(_row("KEGG KO", "Paralogs present; example locus chosen by KEGG gene symbol", INFO,
                                "; ".join(_desc(r) for _, r in resolved.iterrows())
                                + ". The other loci are real paralogs of the same KO; the one used is the one KEGG names after the gene."))
            if not unresolved.empty:
                out.append(_row("KEGG KO", "One KO, several genes in the same genome", WARN,
                                "; ".join(_desc(r) for _, r in unresolved.iterrows())
                                + ". Example_Locus is only the first one KEGG returned; confirm it is the paralog this axis means."))
    if "Route_Call" in df.columns:
        alt = df[df["Route_Call"] == "alt_route_only"]
        none = df[df["Route_Call"] == "no_route_found"]
        if not alt.empty:
            out.append(_row("KEGG KO", "Primary KO absent but alternative route present", INFO,
                            "; ".join(f"{r['Gene']} ({r.get('Alt_Route_Strains', '')}: {r.get('Alt_Route', '')})" for _, r in alt.iterrows())
                            + ". The primary KO follows the Pseudomonas route; this organism appears to use another one."))
        if not none.empty:
            out.append(_row("KEGG KO", "No KEGG route found", INFO,
                            "No KO route found for " + ", ".join(none["Gene"])
                            + ". That means this Gnoto KO set does not cover the substrate for this organism, not that the organism cannot use it."))
    var = df[df["Conservation_%"].astype(float).between(0.1, 99.9)]
    if "tBLASTn_Checked" in var.columns:
        var = var[var["tBLASTn_Checked"].fillna("").astype(str) == ""]
    if not var.empty:
        out.append(_row("KEGG KO", "Variable KOs need orthogonal confirmation", INFO,
                        "Absence of a KO in KEGG can be an annotation gap, not a true gene loss. Confirm "
                        + ", ".join(var["Gene"]) + " by BLASTP / tBLASTn against the missing genomes before calling it variable."
                        + (" rmf is a very short ORF (~55-70 aa) and short ORFs are the ones annotation pipelines miss most often: "
                           "treat its 'variable' status as unconfirmed until tBLASTn has been run." if "rmf" in set(var["Gene"]) else "")))
    return out


def verify_confirmation(df: pd.DataFrame) -> list:
    """Rows describing the optional tBLASTn confirmation (columns added by gnoto_confirm.apply_confirmation)."""
    out = []
    if df is None or df.empty or "tBLASTn_Checked" not in df.columns:
        return out
    chk = df[df["tBLASTn_Checked"].fillna("").astype(str) != ""]
    for _, r in chk.iterrows():
        gene, done = r["Gene"], str(r["tBLASTn_Checked"])
        if str(r.get("tBLASTn_Control", "")) != "ok":
            out.append(_row("tBLASTn", f"{gene}: positive control", WARN,
                            f"The genome that HAS {gene} did not give a clean tBLASTn hit, so the settings cannot be trusted "
                            "here and no genome was counted as rescued. Check BLAST+ and the query protein by hand."))
            continue
        resc = int(r.get("tBLASTn_Rescued", 0) or 0)
        spl = int(r.get("tBLASTn_Split_ORF", 0) or 0)
        brk = int(r.get("tBLASTn_Contig_Break", 0) or 0)
        div = int(r.get("tBLASTn_Divergent", 0) or 0)
        bkt = str(r.get("tBLASTn_Bucket", "") or "").strip()
        n_searched = int(done.split("/")[0]) if "/" in done else 0
        spl_txt = (f" {spl} genome(s) gave a high-identity SPLIT_ORF hit (best single HSP <85% query coverage): "
                   "probable frameshift, sequencing indel, or pseudogene — NOT counted as an intact rescue." if spl else "")
        brk_txt = (f" {brk} genome(s) gave a CONTIG_BREAK hit (<=75 bp from a contig end): "
                   "probable assembly break rather than gene loss — NOT counted as an intact rescue." if brk else "")
        div_txt = (f" {div} further genome(s) gave a single-HSP divergent homolog (35-70% ID, qcovhsp>=35%, E<=1e-3): "
                   "probably a different paralog, NOT counted as rescued." if div else "")
        bkt_txt = f" Buckets: [{bkt}]." if bkt else ""
        if resc > 0:
            out.append(_row("tBLASTn", f"{gene}: hidden copies in 'missing' genomes", INFO,
                            f"{resc}/{n_searched} searched 'missing' genomes carry an intact single-frame near-identical hit: the KEGG "
                            "absence is probably an annotation gap, not a loss. The KEGG counts are unchanged; the closed-loop "
                            "prior counts these intact hits as supported. Confirm the reading frame and neighbourhood by hand."
                            + spl_txt + brk_txt + div_txt + bkt_txt))
        else:
            flag = spl > 0 or brk > 0
            label_suf = " (split-ORF/contig-break flagged)" if (spl and brk) else (" (split-ORF flagged)" if spl else (" (contig-break flagged)" if brk else ""))
            out.append(_row("tBLASTn", f"{gene}: no hidden copies found" + label_suf, WARN if flag else INFO,
                            f"No intact single-frame hit in {n_searched} searched 'missing' genomes"
                            + (": see split-ORF / contig-break flag(s)." if flag else ": consistent with a true loss. Still not proof (draft assemblies can have gaps).")
                            + spl_txt + brk_txt + div_txt + bkt_txt))
    return out


def verify_alignment(pairs: pd.DataFrame, matrix: Optional[pd.DataFrame] = None) -> list:
    out = []
    if pairs is None or pairs.empty:
        return out
    dup = pairs[pairs["Duplicate_Check"].astype(str).str.startswith("DUPLICATE")]
    out.append(_row("Alignment", "Same record entered twice", FAIL if len(dup) else PASS,
                    f"{len(dup)} duplicate pair(s)" if len(dup) else "No pair compares a record with itself."))
    tr = pairs[pairs["Truncated"].astype(str).str.upper().str.startswith("YES")]
    out.append(_row("Alignment", "Truncation", WARN if len(tr) else PASS,
                    f"{len(tr)} pair(s) compared on a prefix only" if len(tr) else "All sequences compared at full length."))
    low = pairs[(pairs["Query_Cov_Full_%"].astype(float) < 95) | (pairs["Subject_Cov_Full_%"].astype(float) < 95)]
    out.append(_row("Alignment", "Coverage >= 95% of full length", WARN if len(low) else PASS,
                    f"{len(low)} pair(s) below 95% coverage" if len(low) else "All pairs cover >=95% of both sequences."))
    ident = pairs[pairs["Identity_%"].astype(float) == 100.0]
    if len(ident):
        out.append(_row("Alignment", "100% identity interpretation", INFO,
                        f"{len(ident)} pair(s) identical across DIFFERENT records - expected for a conserved gene, "
                        "not evidence of duplication. Three identical sequences cannot show strain variation; "
                        "add more divergent isolates."))
    if matrix is not None and not matrix.empty:
        m = matrix.astype(float).values
        out.append(_row("Alignment", "Matrix symmetric, diagonal 100", PASS if (abs(m - m.T) < 1e-9).all() and (m.diagonal() == 100).all() else FAIL, "matrix shape %s" % (m.shape,)))
    return out


def verify_phage(ps: Optional[dict]) -> list:
    out = []
    if not ps:
        return out
    n = ps["cds_count"]
    mdf = ps.get("modules_df")
    if mdf is not None and len(mdf) != n:
        out.append(_row("Phage", "CDS count == module rows", FAIL, f"{n} vs {len(mdf)}"))
    else:
        out.append(_row("Phage", "CDS count == module rows", PASS, f"{n} CDS"))
    # recompute GC from the stored FASTA
    seq = "".join(l for l in ps.get("fasta", "").splitlines() if not l.startswith(">"))
    if seq:
        gc = be.calc_gc_percent(seq)
        out.append(_row("Phage", "GC recomputed from FASTA", PASS if abs(gc - ps["gc_percent"]) < 0.05 and len(seq) == ps["length_bp"] else FAIL,
                        f"reported {ps['gc_percent']}% / recomputed {gc}%; length {len(seq)} vs {ps['length_bp']}"))
    if mdf is not None and not mdf.empty:
        coding_bp = ps.get("coding_bp")
        if coding_bp is None:  # older scan objects: summed lengths, may double count overlaps
            coding_bp = float(mdf["Length_bp"].sum())
        dens = float(coding_bp) / max(ps["length_bp"], 1)
        if dens > 1.0:
            out.append(_row("Phage", "Coding density", FAIL,
                            f"{dens*100:.1f}% of genome is CDS: impossible (>100%). CDS coordinates are being double-counted "
                            "(joined / origin-wrapping features or overlapping records); do not trust per-gene lengths."))
        else:
            out.append(_row("Phage", "Coding density", PASS if 0.80 <= dens <= 0.98 else WARN,
                            f"{dens*100:.1f}% of genome is CDS, overlaps counted once (phages typically 85-97%)."))
        kb = n / (ps["length_bp"] / 1000.0)
        out.append(_row("Phage", "Genes per kb", PASS if 0.9 <= kb <= 2.0 else WARN, f"{kb:.2f} CDS/kb (phages typically ~1.2-1.8)."))
    br = ps.get("annotation_breakdown")
    if br:
        out.append(_row("Phage", "Annotation classes sum to CDS", PASS if sum(br.values()) == n else FAIL, str(br)))
    hp = ps["hypothetical_pct"]
    if hp < 10:
        out.append(_row("Phage", "Hypothetical fraction plausibility", WARN,
                        f"Only {hp}% hypothetical/unnamed is unusually low for a phage genome (often 40-70%). "
                        f"Breakdown: {br}. The GenBank record may be heavily curated or name genes by number; do NOT read this as "
                        "'well characterised'. Re-annotate with Pharokka/PHROGs."))
    else:
        out.append(_row("Phage", "Hypothetical fraction plausibility", PASS, f"{hp}% hypothetical/unnamed."))
    u = ps["useful"]
    if not u["lysis_endolysin"] or not u["tail_fiber_rbp"]:
        out.append(_row("Phage", "Lysis and tail/RBP genes found by keyword", WARN,
                        f"lysis={len(u['lysis_endolysin'])}, tail/RBP={len(u['tail_fiber_rbp'])}. A functional phage must encode both: "
                        "a zero/low count means naming differences, not absence. Confirm with PHROGs/Pharokka."))
    else:
        out.append(_row("Phage", "Lysis and tail/RBP genes found by keyword", PASS, f"lysis={len(u['lysis_endolysin'])}, tail/RBP={len(u['tail_fiber_rbp'])}"))
    out.append(_row("Phage", "Lytic lifestyle", INFO, "Keyword screen only. Confirm with BACPHLIP/PhageAI, CheckV, CARD and VFDB."))
    return out


def verify_fusion(fr: Optional[dict]) -> list:
    out = []
    if not fr:
        return out
    sc = be.M13_COAT_SCAFFOLDS[fr["scaffold_name"]]
    code = sc["short_code"]
    sig = sc["signal_seq"] if fr["include_signal"] else ""
    mature = fr["peptide"] + (fr["linker"] if fr["linker"] != "None" else "") + sc["mature_seq"]
    # 1 translate the cloning DNA back
    dna = fr["codon_opt_dna"]
    prot = str(Seq(dna).translate())
    expected = sig + mature + "*"
    out.append(_row("Fusion", "DNA translates back to designed protein",
                    PASS if prot == expected else FAIL,
                    "round-trip identical" if prot == expected else f"translated {len(prot)} aa vs expected {len(expected)}"))
    out.append(_row("Fusion", "Single in-frame stop at the end", PASS if prot.count("*") == 1 and prot.endswith("*") and len(dna) % 3 == 0 else FAIL,
                    f"{prot.count('*')} stop(s), length {len(dna)} bp"))
    # 2 leader length vs native biology
    if fr["include_signal"] and code in KNOWN_LEADER_AA:
        want = KNOWN_LEADER_AA[code]
        out.append(_row("Fusion", f"{code} leader length", PASS if len(sig) == want else FAIL,
                        f"{len(sig)} aa in code vs native {want} aa (cleavage after the leader; mature protein then starts '{sc['mature_seq'][:5]}')."))
        if code == "pVIII":
            native = sig + sc["mature_seq"]
            out.append(_row("Fusion", "Native pVIII precursor reconstructs (73 aa)", PASS if native == NATIVE_PVIII_PRECURSOR else FAIL,
                            f"leader+mature = {len(native)} aa; native precursor is {len(NATIVE_PVIII_PRECURSOR)} aa (UniProt P69539)"))
    if code in KNOWN_MATURE_AA:
        out.append(_row("Fusion", f"Mature {code} length", PASS if len(sc["mature_seq"]) == KNOWN_MATURE_AA[code] else FAIL,
                        f"{len(sc['mature_seq'])} aa (native {KNOWN_MATURE_AA[code]} aa)"))
    # 3 arithmetic of the breakdown
    pep, lnk = len(fr["peptide"]), (0 if fr["linker"] == "None" else len(fr["linker"]))
    ok_arith = (fr["aa_length"] == pep + lnk + len(sc["mature_seq"]) and fr["dna_length_bp"] == 3 * (len(sig) + fr["aa_length"]) + 3
                and fr["insert_aa_length"] == pep + lnk)
    out.append(_row("Fusion", "Length arithmetic", PASS if ok_arith else FAIL,
                    f"{pep}+{lnk}+{len(sc['mature_seq'])} = {fr['aa_length']} aa; DNA {fr['dna_length_bp']} bp"))
    # 4 biophysics recomputed independently
    pa = ProteinAnalysis(mature)
    ok_mw = abs(pa.molecular_weight() / 1000 - fr["mw_kda"]) < 0.01 and abs(pa.isoelectric_point() - fr["pI"]) < 0.01
    out.append(_row("Fusion", "MW / pI recomputed", PASS if ok_mw else FAIL, f"MW {fr['mw_kda']} kDa, pI {fr['pI']}"))
    # 5 peptide provenance
    for name, p in be.TUMOR_PEPTIDE_PRESETS.items():
        if fr["peptide_provenance"] == p["provenance"]:
            out.append(_row("Fusion", "Peptide matches its cited preset", PASS if fr["peptide"] == p["seq"] else FAIL, f"{name}: {p['seq']}"))
            break
    else:
        out.append(_row("Fusion", "Peptide provenance", WARN, "User-supplied peptide: verify against the primary paper."))
    ncys = fr["peptide"].count("C")
    if ncys % 2:
        out.append(_row("Fusion", "Cysteine parity (disulfide)", WARN, f"{ncys} Cys in peptide: odd number leaves an unpaired thiol."))
    elif ncys:
        out.append(_row("Fusion", "Cysteine parity (disulfide)", PASS, f"{ncys} Cys can form {ncys//2} disulfide(s); cyclisation must be shown experimentally."))
    # 6 restriction sites incl. reverse complement
    rc = str(Seq(dna).reverse_complement())
    hits = [n for n, s in be.RESTRICTION_SITES.items() if s in dna or s in rc]
    out.append(_row("Fusion", "Restriction sites (both strands)", WARN if hits else PASS, ", ".join(hits) if hits else "none of the 6 listed"))
    out.append(_row("Fusion", "Display feasibility", INFO, fr["display_risk_level"] + " - in-silico estimate only"))
    return out


def _rc(s):
    return str(Seq(s).reverse_complement())


def verify_primers(df: pd.DataFrame, template: Optional[str]) -> list:
    out = []
    if df is None or df.empty:
        return out
    if not template:
        return [_row("Primers", "Template available", SKIP, "Primer template not stored; re-run primer design in Gnoto >=2.0.0.")]
    t = re.sub(r"[^ACGT]", "", template.upper())
    problems, warns = [], []
    for _, r in df.iterrows():
        f, rv, tag = r["Forward_5to3"].upper(), r["Reverse_5to3"].upper(), f"pair {r['Pair']}"
        nf, nr = t.count(f), t.count(_rc(rv))
        if nf != 1 or nr != 1:
            problems.append(f"{tag}: fwd sites={nf}, rev sites={nr} in template (need exactly 1 each)")
            continue
        start, end = t.index(f), t.index(_rc(rv)) + len(rv)
        if end - start != int(r["Amplicon_bp"]):
            problems.append(f"{tag}: amplicon {end - start} bp from template vs reported {r['Amplicon_bp']}")
        for nm, seq, rep in (("Fwd", f, r["Fwd_Tm_C"]), ("Rev", rv, r["Rev_Tm_C"])):
            tm = primer3.calc_tm(seq, mv_conc=50.0, dv_conc=1.5, dntp_conc=0.6, dna_conc=50.0)
            if abs(tm - float(rep)) > 0.6:
                problems.append(f"{tag} {nm}: Tm recomputed {tm:.1f} vs reported {rep}")
            if sum(c in "GC" for c in seq[-5:]) > be.PRIMER_MAX_END_GC:
                warns.append(f"{tag} {nm}: GC clamp >{be.PRIMER_MAX_END_GC} G/C in last 5 nt")
            hp = primer3.calc_hairpin(seq).dg / 1000.0
            hd = primer3.calc_homodimer(seq).dg / 1000.0
            if hp < be.PRIMER_HAIRPIN_DG or hd < be.PRIMER_DIMER_DG:
                warns.append(f"{tag} {nm}: hairpin dG {hp:.1f}, self-dimer dG {hd:.1f} kcal/mol")
        he = primer3.calc_heterodimer(f, rv).dg / 1000.0
        if he < be.PRIMER_DIMER_DG:
            warns.append(f"{tag}: primer-dimer dG {he:.1f} kcal/mol")
        if abs(float(r["Fwd_Tm_C"]) - float(r["Rev_Tm_C"])) > be.PRIMER_MAX_TM_DIFF:
            warns.append(f"{tag}: Tm difference >{be.PRIMER_MAX_TM_DIFF:g} C")
    out.append(_row("Primers", "Binding sites, amplicon size, Tm recomputed", FAIL if problems else PASS,
                    "; ".join(problems) if problems else f"{len(df)} pair(s) re-derived from the template."))
    out.append(_row("Primers", "Clamp / hairpin / dimer screen", WARN if warns else PASS, "; ".join(warns) if warns else "No issues found."))
    out.append(_row("Primers", "Genome-wide specificity", INFO, "Single-template check only. Run NCBI Primer-BLAST against the organism/clinical isolates."))
    return out


# ------------------------------------------------------------------------------------------------
# Genotype vs phenotype: do the KO routes agree with BacDive's recorded carbon utilisation?
# ------------------------------------------------------------------------------------------------
# axis -> words to look for in BacDive positive carbon sources, and the genes that decide the call.
# L-Alanine is decided by dadA (the catabolic step); dadX alone can be the biosynthetic racemase.
PHENOTYPE_AXES = {
    "Sodium Fumarate": (["fumarate", "malate", "succinate"], None),
    "Sodium Pyruvate": (["pyruvate"], None),
    "L-Alanine": (["alanine"], ["dadA"]),
    "D-Mannitol": (["mannitol"], None),
}
_PRESENT = {"primary_present", "primary_variable", "alt_route_only"}


def verify_concordance(wake_df: Optional[pd.DataFrame], bd: Optional[dict], ncbi: Optional[dict] = None) -> list:
    """Compare KO-route predictions with BacDive positive carbon sources.

    BacDive lists only positives that were tested, so a substrate that is NOT listed says nothing
    (INFO). A listed positive with no KO route is the useful case: it means the KO set is incomplete
    for this organism (WARN), not that BacDive or KEGG is wrong.
    """
    out = []
    if wake_df is None or wake_df.empty or not bd or not bd.get("found", True):
        return out
    positives = list(bd.get("carbon_substrates_all") or bd.get("carbon_substrates") or [])
    if not positives:
        return out
    mismatch = bool(ncbi) and not be.check_strain_match(ncbi.get("genome_strain", ""), bd.get("strain_designation", ""))[0]
    caveat = " BacDive record is a different strain from the genome, so this is indicative only." if mismatch else ""
    col = "Route_Call" if "Route_Call" in wake_df.columns else None
    unlisted = []
    for axis, (words, deciders) in PHENOTYPE_AXES.items():
        sub = wake_df[wake_df["Substrate_or_Axis"] == axis]
        if sub.empty:
            continue
        if deciders:
            sub = sub[sub["Gene"].isin(deciders)]
            if sub.empty:
                continue
        if col:
            routes = sub[sub[col].isin(_PRESENT)]
        else:  # table from an older Gnoto/OPUS: fall back to KO presence only
            routes = sub[sub["Conservation_%"].astype(float) > 0]
        predicted = not routes.empty
        hits = sorted({p for p in positives if any(w in p.lower() for w in words)})
        if not hits:
            unlisted.append(axis.replace("Sodium ", ""))
            continue
        genes = ", ".join(routes["Gene"]) if predicted else ", ".join(sub["Gene"])
        if predicted:
            out.append(_row("Genotype-Phenotype", f"{axis}: KO route vs BacDive", PASS,
                            f"BacDive positive ({', '.join(hits)}) and a KO route is present ({genes})."
                            " Concordance supports the KO map; it does not prove priming." + caveat))
        else:
            out.append(_row("Genotype-Phenotype", f"{axis}: KO route vs BacDive", WARN,
                            f"DISCORDANT: BacDive lists {', '.join(hits)} as positive but no KO route was found ({genes})."
                            " The Gnoto KO set is probably incomplete for this organism (another route or transporter); "
                            "do not read the empty KO result as 'cannot use'." + caveat))
    if unlisted:
        out.append(_row("Genotype-Phenotype", "Substrates with no BacDive positive", INFO,
                        "Not listed as positive in the BacDive record: " + ", ".join(unlisted)
                        + ". BacDive lists tested positives only, so this is no evidence either way."))
    return out


def run_offline(state: dict) -> pd.DataFrame:
    """state: dict with keys atlas_ncbi, atlas_bacdive, wake_df, wake_total_strains, phage_scan,
    align_pairs, align_matrix, fusion_result, primer_df, primer_template (any may be missing/empty)."""
    rows = []
    rows += verify_atlas(state.get("atlas_ncbi"), state.get("atlas_bacdive"))
    rows += verify_wake_table(state.get("wake_df"), state.get("wake_total_strains", 0))
    rows += verify_confirmation(state.get("wake_df"))
    rows += verify_concordance(state.get("wake_df"), state.get("atlas_bacdive"), state.get("atlas_ncbi"))
    rows += verify_phage(state.get("phage_scan"))
    rows += verify_alignment(state.get("align_pairs"), state.get("align_matrix"))
    rows += verify_fusion(state.get("fusion_result"))
    rows += verify_primers(state.get("primer_df"), state.get("primer_template"))
    df = pd.DataFrame(rows, columns=["Module", "Check", "Status", "Detail"])
    if not df.empty:
        df = df.sort_values("Status", key=lambda s: s.map(_ORDER), kind="stable").reset_index(drop=True)
    return df


# ------------------------------------------------------------------------------------------------
# Online cross-checks (KEGG record + UniProt)
# ------------------------------------------------------------------------------------------------
def _kegg_record(locus: str, getter: Callable) -> dict:
    txt = getter(f"https://rest.kegg.jp/get/{locus}")
    ko = re.search(r"ORTHOLOGY\s+(K\d{5})", txt)
    name = re.search(r"DEFINITION\s+(.+)", txt) or re.search(r"NAME\s+(.+)", txt)
    aa = re.search(r"AASEQ\s*\n?\s*(\d+)", txt)
    return {"ko": ko.group(1) if ko else None, "name": name.group(1).strip() if name else "", "aa_len": int(aa.group(1)) if aa else None}


def _err(e: Exception) -> str:
    """Readable one-liner for a failed request: status code if the server sent one."""
    resp = getattr(e, "response", None)
    code = getattr(resp, "status_code", None)
    url = str(getattr(getattr(resp, "request", None), "url", "") or getattr(resp, "url", ""))
    head = f"HTTP {code}" if code else type(e).__name__
    body = ""
    if resp is not None:
        try:
            body = " " + re.sub(r"\s+", " ", resp.text)[:160]
        except Exception:
            body = ""
    return (head + (f" for {url.split('?')[0]}" if url else "") + body).strip()


_UNIPROT_FIELDS = "accession,protein_name,gene_names,length,reviewed"


def _uniprot_for_kegg(locus: str, getter: Callable, gene: str = "", taxon: str = "") -> Optional[dict]:
    """Look the locus up in UniProt by KEGG cross-reference.

    The KEGG locus contains a colon (pae:PA0119). Unquoted, `xref:kegg-pae:PA0119` is rejected by
    the UniProt query parser with HTTP 400 - which is why every UniProt row came back SKIP. The
    value must be quoted. A gene+organism search is tried as a fallback.
    """
    queries = [f'xref:"kegg-{locus}"']
    bare = locus.split(":", 1)[1] if ":" in locus else locus
    queries.append(f'xref:"kegg-{bare}"')
    if gene and str(taxon).isdigit():
        queries.append(f'gene:{gene} AND organism_id:{taxon}')
    res, last = [], None
    for q in queries:
        try:
            j = getter("https://rest.uniprot.org/uniprotkb/search",
                       params={"query": q, "fields": _UNIPROT_FIELDS, "format": "json", "size": 3},
                       expect_json=True)
        except Exception as e:
            last = e
            continue
        res = j.get("results", [])
        if res:
            break
    if not res:
        if last is not None:
            raise last
        return None
    r = res[0]
    desc = r.get("proteinDescription", {})
    rec = desc.get("recommendedName") or (desc.get("submissionNames") or [{}])[0]
    return {"acc": r.get("primaryAccession"), "name": rec.get("fullName", {}).get("value", ""),
            "len": r.get("sequence", {}).get("length"), "reviewed": "reviewed" in str(r.get("entryType", "")).lower() and "unreviewed" not in str(r.get("entryType", "")).lower()}


def run_online(wake_df: pd.DataFrame, getter: Optional[Callable] = None, taxon: Optional[str] = None) -> pd.DataFrame:
    """Cross-check every KO example locus against KEGG's own record and UniProt.
    Returns rows in the same Module/Check/Status/Detail format. Never raises: failures become SKIP."""
    getter = getter or be.safe_get
    rows = []
    if wake_df is None or wake_df.empty:
        return pd.DataFrame(rows, columns=["Module", "Check", "Status", "Detail"])
    for _, r in wake_df.iterrows():
        gene, loc, ko = r["Gene"], str(r["Example_Locus"]), r["KO_ID"]
        if ":" not in loc:
            continue
        kws, (lo, hi), _bad = _expected(gene)
        try:
            k = _kegg_record(loc, getter)
        except Exception as e:
            rows.append(_row("Online", f"{gene} {loc} KEGG record", SKIP, f"unreachable: {_err(e)}"))
            continue
        ok_ko = k["ko"] == ko
        rows.append(_row("Online", f"{gene} {loc}: KEGG says KO {k['ko']}", PASS if ok_ko else FAIL,
                         f"expected {ko}; KEGG definition: {k['name']}"))
        # KEGG's own DEFINITION is checked here too: without this, a wrong paralog only shows up
        # in the UniProt row, which is skipped whenever UniProt is unreachable.
        st_k, det_k = check_product_name(gene, k["name"])
        rows.append(_row("Online", f"{gene} {loc}: KEGG product '{k['name']}'", st_k, det_k))
        if k["aa_len"]:
            rows.append(_row("Online", f"{gene} protein length {k['aa_len']} aa", PASS if lo <= k["aa_len"] <= hi else WARN,
                             f"expected window {lo}-{hi} aa"))
        try:
            u = _uniprot_for_kegg(loc, getter, gene=gene, taxon=str(taxon or ""))
        except Exception as e:
            rows.append(_row("Online", f"{gene} UniProt lookup", SKIP, f"unreachable: {_err(e)}"))
            continue
        if not u:
            rows.append(_row("Online", f"{gene} UniProt entry", WARN, f"no UniProt entry cross-references {loc}"))
            continue
        st_u, det_u = check_product_name(gene, u["name"])
        rows.append(_row("Online", f"{gene} UniProt {u['acc']}: '{u['name']}'", st_u, det_u))
        if k["aa_len"] and u["len"]:
            rows.append(_row("Online", f"{gene} KEGG vs UniProt length", PASS if k["aa_len"] == u["len"] else WARN,
                             f"{k['aa_len']} vs {u['len']} aa"))
    # The alternative-route KO IDs in bio_engine.ALT_ROUTES must really be what we say they are.
    seen = set()
    in_table = set(wake_df["Gene"])
    for gene, routes in getattr(be, "ALT_ROUTES", {}).items():
        if gene not in in_table:
            continue
        for ko, label, words in routes:
            if ko in seen:
                continue
            seen.add(ko)
            try:
                txt = getter(f"https://rest.kegg.jp/get/ko:{ko}")
            except Exception as e:
                rows.append(_row("Online", f"Alt-route KO {ko} ({label})", SKIP, f"unreachable: {_err(e)}"))
                continue
            m = re.search(r"NAME\s+(.+)", txt) or re.search(r"DEFINITION\s+(.+)", txt)
            nm = m.group(1).strip() if m else ""
            ok = any(w.lower() in txt.lower() for w in words)
            rows.append(_row("Online", f"Alt-route KO {ko} ({label})", PASS if ok else FAIL,
                             f"KEGG names it: {nm or 'no name returned'}" + ("" if ok else f"; expected a name containing {words}. Fix ALT_ROUTES.")))
    df = pd.DataFrame(rows, columns=["Module", "Check", "Status", "Detail"])
    return df


def summarize(df: pd.DataFrame) -> str:
    if df is None or df.empty:
        return "No verification checks ran."
    c = df["Status"].value_counts().to_dict()
    return " | ".join(f"{k}: {c.get(k, 0)}" for k in (FAIL, WARN, PASS, INFO, SKIP))


def to_markdown(df: pd.DataFrame, title: str = "Automated Verification") -> str:
    lines = [f"## 0. {title}", f"- **Result:** {summarize(df)}",
             "- **Meaning:** PASS = independent recomputation/cross-check found no contradiction; it is not experimental proof. "
             "FAIL rows must be fixed before use; WARN rows need a human look.", ""]
    lines.append(be.df_to_md(df))
    lines.append("")
    return "\n".join(lines)
