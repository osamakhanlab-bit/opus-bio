"""Gnoto <-> post-lab closed-loop contract, schema 0.3 (formerly OPUS schema 0.2).

Priors exported by Gnoto are KO-support fractions (0-1) with a wide SD, NOT predicted log10
gains: no wet-lab data exists yet to calibrate such numbers. The post-lab optimiser maps
them onto the objective scale; posteriors it writes back are in objective units.

One self-contained JSON artifact per round. Each round is a NEW file whose
parent_run_id points at the previous run; never overwrite an earlier round.
"""
from __future__ import annotations
from typing import Literal, Optional
from pydantic import BaseModel, Field, model_validator

SCHEMA_VERSION = "0.3"
RunType = Literal["treatment", "phage_only", "metabolite_only",
                  "osmotic_control", "untreated_dormant"]
Tier = Literal["computational", "literature", "lab-validated"]


class Marker(BaseModel):
    ko: Optional[str] = None
    state: Literal["present", "absent", "unknown"]
    evidence: Literal["genome", "PCR", "RT-qPCR", "public"]


class Isolate(BaseModel):
    isolate_id: str
    type: Literal["clinical", "reference"]
    species: str
    source: dict = {}
    genome: dict = {}                       # accession, method, provenance_match
    dormancy_model: Optional[str] = None    # e.g. stationary / starvation / biofilm
    markers: dict[str, Marker] = {}


class Flag(BaseModel):
    type: str
    protein_id: Optional[str] = None
    locus_tag: Optional[str] = None
    coordinates_bp: Optional[str] = None
    method: Literal["keyword", "HMM", "CARD", "VFDB", "manual"]
    confidence: Optional[Literal["specific", "generic"]] = None
    confirmed: bool = False
    verification_db: Optional[str] = None
    note: Optional[str] = None


class KOProfile(BaseModel):
    """Species-level KEGG KO presence across complete genomes (not a per-isolate result)."""
    gene: str
    ko: str
    axis: str
    n_present: int = Field(ge=0)
    n_total: int = Field(ge=0)
    conservation_pct: float = Field(ge=0, le=100)
    tblastn_checked: Optional[str] = None
    tblastn_rescued: int = Field(0, ge=0)
    tblastn_split_orf: int = Field(0, ge=0)
    tblastn_contig_break: int = Field(0, ge=0)
    tblastn_divergent: int = Field(0, ge=0)
    tblastn_bucket: Optional[str] = None


class Phage(BaseModel):
    phage_id: str
    length_bp: Optional[int] = None
    hypothetical_cds_pct: Optional[float] = Field(None, ge=0, le=100)
    lifestyle: dict = {}                    # call, probability, method
    dormancy_phenotype: Optional[Literal["hibernating", "direct_replicator", "unknown"]] = None
    flags: list[Flag] = []


class Substrate(BaseModel):
    name: str
    conc_mM: Optional[float] = Field(None, ge=0)
    ko_basis: list[str] = []


class Prior(BaseModel):
    """A prior for one substrate set. `scale` says what prior_mean means."""
    isolate_id: str
    substrates: list[Substrate] = Field(min_length=1)
    scale: Literal["ko_support_fraction", "objective_units"] = "ko_support_fraction"
    prior_mean: float
    prior_sd: float = Field(gt=0)
    evidence_tier: Tier


class Posterior(BaseModel):
    isolate_id: str
    substrates: list[Substrate] = Field(min_length=1)
    scale: Literal["objective_units"] = "objective_units"
    posterior_mean: float
    posterior_sd: float = Field(gt=0)
    evidence_tier: Tier
    updated_by: str


class Factor(BaseModel):
    name: str
    type: Literal["continuous", "log_continuous", "categorical"]
    range: Optional[tuple[float, float]] = None
    values: Optional[list[str]] = None

    @model_validator(mode="after")
    def _check(self):
        if self.type == "categorical" and not self.values:
            raise ValueError(f"factor {self.name}: categorical needs values")
        if self.type != "categorical":
            if not self.range or self.range[0] >= self.range[1]:
                raise ValueError(f"factor {self.name}: needs range [lo, hi], lo<hi")
            if self.type == "log_continuous" and self.range[0] <= 0:
                raise ValueError(f"factor {self.name}: log range must be > 0")
        return self


class Objective(BaseModel):
    metric: str
    direction: Literal["maximize", "minimize"]
    timepoint_h: float = Field(gt=0)


class Constraints(BaseModel):
    max_total_metabolite_mM: float = Field(gt=0)
    per_substrate_max_mM: dict[str, float] = {}
    required_controls: list[RunType] = []
    control_specs: dict[str, str] = {}      # how each required control must be built (free text)


class SuggestedRun(BaseModel):
    exp_id: str
    run_type: RunType
    isolate_id: str
    phage_id: Optional[str] = None
    substrates: list[Substrate] = []
    prime_window_h: Optional[float] = Field(None, ge=0)
    moi: Optional[float] = Field(None, gt=0)
    dosing_order: Optional[Literal["wake_first", "simultaneous", "phage_first"]] = None
    replicates_planned: int = Field(3, ge=1)

    @model_validator(mode="after")
    def _window(self):
        """prime_window_h = hours between the first and second agent. It is undefined for
        simultaneous dosing and required (>0) when one agent is dosed before the other."""
        if self.run_type != "treatment" or self.dosing_order is None:
            return self
        w = self.prime_window_h or 0
        if self.dosing_order == "simultaneous" and w != 0:
            raise ValueError(f"{self.exp_id}: simultaneous dosing needs prime_window_h = 0/null, got {w}")
        if self.dosing_order in ("wake_first", "phage_first") and w <= 0:
            raise ValueError(f"{self.exp_id}: {self.dosing_order} needs prime_window_h > 0")
        return self


class Design(BaseModel):
    objective: Objective
    factors: list[Factor]
    constraints: Constraints
    suggested_runs: list[SuggestedRun] = []


class Result(BaseModel):
    exp_id: str
    replicate: int = Field(ge=1)
    replicate_type: Literal["biological", "technical"] = "biological"
    t0_cfu_ml: float = Field(gt=0)
    endpoint_cfu_ml: float = Field(ge=0)
    below_lod: bool
    lod_cfu_ml: float = Field(gt=0)
    log10_reduction: Optional[float] = None   # null when below_lod: treat as censored
    pfu_ml_endpoint: Optional[float] = Field(None, ge=0)
    regrowth_checked: bool = False
    regrowth_24h_cfu_ml: Optional[float] = Field(None, ge=0)
    resistant_colonies_detected: Optional[bool] = None
    counting_method: Literal["manual", "yolo"] = "manual"

    @model_validator(mode="after")
    def _lod(self):
        if self.below_lod and self.endpoint_cfu_ml > self.lod_cfu_ml:
            raise ValueError("below_lod=true but endpoint above LOD")
        if not self.below_lod and self.endpoint_cfu_ml < self.lod_cfu_ml:
            raise ValueError("endpoint below LOD but below_lod=false")
        return self


class Round(BaseModel):
    schema_version: Literal["0.3"]
    run_id: str
    parent_run_id: Optional[str] = None
    iteration: int = Field(ge=1)
    gnoto_version: str
    former_name: Optional[str] = "OPUS"
    created_utc: str
    db_snapshots: dict[str, str]
    isolates: list[Isolate]
    phages: list[Phage] = []
    kegg_profile: list[KOProfile] = []
    wake_priors: list[Prior] = []
    design: Design
    results: list[Result] = []
    wake_posteriors: list[Posterior] = []
    warnings: list[str] = []                # known weaknesses of this round's inputs (see gnoto_export)

    @model_validator(mode="after")
    def _cross(self):
        iso = {i.isolate_id for i in self.isolates}
        ph = {p.phage_id for p in self.phages}
        runs = {r.exp_id: r for r in self.design.suggested_runs}
        if len(runs) != len(self.design.suggested_runs):
            raise ValueError("duplicate exp_id in suggested_runs")
        for r in runs.values():
            if r.isolate_id not in iso:
                raise ValueError(f"{r.exp_id}: unknown isolate {r.isolate_id}")
            if r.phage_id and r.phage_id not in ph:
                raise ValueError(f"{r.exp_id}: unknown phage {r.phage_id}")
            if r.run_type == "treatment" and not (r.substrates and r.phage_id and r.moi and r.dosing_order):
                raise ValueError(f"{r.exp_id}: treatment needs substrates, phage_id, moi, dosing_order")
            tot = sum(s.conc_mM or 0 for s in r.substrates)
            if tot > self.design.constraints.max_total_metabolite_mM:
                raise ValueError(f"{r.exp_id}: total {tot} mM exceeds max")
        for p in list(self.wake_priors) + list(self.wake_posteriors):
            if p.isolate_id not in iso:
                raise ValueError(f"unknown isolate in prior/posterior: {p.isolate_id}")
        for res in self.results:
            if res.exp_id not in runs:
                raise ValueError(f"result for unplanned exp_id {res.exp_id}")
        if self.iteration > 1 and not self.parent_run_id:
            raise ValueError("iteration > 1 needs parent_run_id")
        if self.results:   # controls must exist once data is returned
            have = {runs[r.exp_id].run_type for r in self.results}
            missing = set(self.design.constraints.required_controls) - have
            if missing:
                raise ValueError(f"results missing required controls: {sorted(missing)}")
        return self


def load(path: str) -> Round:
    import json
    with open(path) as f:
        return Round.model_validate(json.load(f))
