from __future__ import annotations

from typing import List, Literal, Optional

from pydantic import BaseModel, Field


ToolVerdict = Literal["supportive", "generic", "conflicting", "insufficient"]
StatusType = Literal["accepted", "uncertain"]
FinalCallType = Literal["full_ec", "partial_ec", "enzyme_unspecified", "not_an_enzyme"]
ConfidenceType = Literal["low", "medium", "high"]
SupportLevel = Literal["yes", "partial", "no"]
LiteratureSource = Literal["europepmc", "pubmed", "web_search_fallback"]
EvidenceType = Literal["abstract", "snippet"]
LiteratureSupportLevel = Literal["abstract-backed", "snippet-only", "none"]
DocumentSource = Literal[
    "europepmc",
    "pubmed",
    "uniprot",
    "interpro",
    "prosite",
    "pfam",
    "wikipedia",
    "web_search_fallback",
]
DocumentType = Literal["full_text", "curated_page", "metadata", "snippet"]
DocumentSupportLevel = Literal["supports", "conflicts", "broad_context", "insufficient"]
CurationDecision = Literal["SEAL", "REJECT", "REVIEW"]
CurationRoute = Literal[
    "exact_swissprot",
    "swissprot_similarity",
    "trembl_like_similarity",
    "weak_or_no_match",
]
BiologicalCallStatus = Literal[
    "sealed",
    "candidate_proposed",
    "no_call",
    "rejected",
]
AnnotationOutputClass = Literal[
    "sealed_ec",
    "candidate_ec",
    "family_level_function",
    "no_reliable_enzyme_call",
    "rejected_candidate",
]
EvidenceTier = Literal[
    "curated_homology",
    "homology_structure",
    "model_only",
    "broad_signal",
    "insufficient",
]
ReactionCheckStatus = Literal["supported", "not_supported", "not_evaluated"]
FollowUpActionType = Literal[
    "unfiltered_blast_check",
    "unfiltered_foldseek_check",
    "blast_rerun",
    "trembl_blast_rerun",
    "diamond_rerun",
    "kofamscan_scan",
    "folddisco_rerun",
    "foldseek_rerun",
    "reaction_rhea_check",
    "uniprot_feature_api_check",
    "rhea_reaction_api_check",
    "quickgo_api_lookup",
    "kegg_api_lookup",
    "interpro_api_lookup",
    "scanprosite_api_scan",
    "domain_signal_check",
    "active_site_conservation_check",
    "interproscan_scan",
    "pfam_hmm_scan",
    "prosite_motif_scan",
]
FollowUpActionStatus = Literal["succeeded", "skipped", "unavailable", "failed"]
ReactionEvidenceSupport = Literal[
    "reaction_equation",
    "rhea_mapping",
    "substrate_cofactor_context",
    "active_site_or_motif",
    "context_only",
]
DomainEvidenceSupport = Literal[
    "pfam",
    "interpro",
    "prosite",
    "smart",
    "active_site_motif",
    "catalytic_residue",
    "context_only",
]


class Citation(BaseModel):
    title: str
    url: str
    snippet: str = ""


class LiteratureEvidence(BaseModel):
    title: str
    url: str
    source: LiteratureSource
    evidence_type: EvidenceType
    abstract_text: str = ""
    abstract_excerpt: str = ""
    query_used: str = ""


class LiteratureBundle(BaseModel):
    queries: List[str] = Field(default_factory=list)
    evidence: List[LiteratureEvidence] = Field(default_factory=list)


class DocumentEvidence(BaseModel):
    title: str
    url: str
    source: DocumentSource
    document_type: DocumentType
    query_used: str = ""
    conclusion_excerpt: str = ""
    function_claim: str = ""
    support_level: DocumentSupportLevel = "insufficient"


class ToolKeyMetrics(BaseModel):
    probability: Optional[float] = None
    evalue: Optional[float] = None
    pident: Optional[float] = None
    qcovs: Optional[float] = None
    bitscore: Optional[float] = None
    bits: Optional[float] = None
    qtmscore: Optional[float] = None
    ttmscore: Optional[float] = None


class ToolVerdictRecord(BaseModel):
    tool: str
    tool_top_call: str
    tool_verdict: ToolVerdict
    tool_rationale: str
    tool_analysis_summary: str = ""
    tool_supports_final_call: SupportLevel = "no"
    tool_key_metrics: ToolKeyMetrics = Field(default_factory=ToolKeyMetrics)
    tool_strengths: List[str] = Field(default_factory=list)
    tool_limitations: List[str] = Field(default_factory=list)
    tool_reasoning: str = ""


class SpecificEcCandidate(BaseModel):
    ec_id: str
    name: str = ""
    confidence: ConfidenceType = "low"
    evidence_basis: List[str] = Field(default_factory=list)
    caveat: str = ""


class ReactionEvidence(BaseModel):
    ec_id: str = ""
    ec_name: str = ""
    rhea_ids: List[str] = Field(default_factory=list)
    reaction_equations: List[str] = Field(default_factory=list)
    go_terms: List[str] = Field(default_factory=list)
    go_names: List[str] = Field(default_factory=list)
    substrates: List[str] = Field(default_factory=list)
    cofactors: List[str] = Field(default_factory=list)
    catalytic_residue_hints: List[str] = Field(default_factory=list)
    active_site_motifs: List[str] = Field(default_factory=list)
    support_types: List[ReactionEvidenceSupport] = Field(default_factory=list)
    evidence_source: str = ""
    evidence_summary: str = ""


class DomainEvidence(BaseModel):
    source: str = ""
    domain_id: str = ""
    domain_name: str = ""
    evidence_type: DomainEvidenceSupport = "context_only"
    active_site_motifs: List[str] = Field(default_factory=list)
    catalytic_residue_hints: List[str] = Field(default_factory=list)
    supports_final_call: SupportLevel = "partial"
    evidence_summary: str = ""


class FollowUpEvidence(BaseModel):
    source: str
    evidence_type: str
    round_number: int = 0
    candidate_call: str = ""
    evidence_added: bool = False
    summary: str = ""
    metrics: dict = Field(default_factory=dict)
    hit_id: str = ""
    hit_title: str = ""
    ec_terms: List[str] = Field(default_factory=list)
    go_terms: List[str] = Field(default_factory=list)
    rhea_ids: List[str] = Field(default_factory=list)


class FollowUpAction(BaseModel):
    action_type: FollowUpActionType
    status: FollowUpActionStatus
    round_number: int = 0
    trigger: str = ""
    input_source: str = ""
    evidence_added: bool = False
    summary: str = ""
    next_tool_if_unresolved: str = ""
    command_summary: str = ""
    exit_code: Optional[int] = None
    runtime_seconds: Optional[float] = None
    output_files: List[str] = Field(default_factory=list)
    new_hits_count: int = 0
    top_hit_summary: str = ""
    rerun_profile: str = ""
    rerun_profile_reason: str = ""
    rerun_parameters: dict = Field(default_factory=dict)
    llm_feedback_used: List[str] = Field(default_factory=list)


class VerificationResult(BaseModel):
    protein_id: str
    input_metadata: dict = Field(default_factory=dict)
    final_call: str
    final_call_type: FinalCallType
    status: StatusType
    confidence: ConfidenceType
    verification_warning: str = ""
    overall_rationale: str
    literature_summary: str
    literature_support_level: LiteratureSupportLevel = "none"
    literature_evidence: List[LiteratureEvidence] = Field(default_factory=list)
    final_decision_summary: str = ""
    final_decision_reason: str = ""
    decisive_evidence: List[str] = Field(default_factory=list)
    conflicting_evidence: List[str] = Field(default_factory=list)
    evidence_gaps: List[str] = Field(default_factory=list)
    confidence_reason: str = ""
    literature_reason: str = ""
    specific_ec_candidates: List[SpecificEcCandidate] = Field(default_factory=list)
    abstract_support_summary: str = ""
    abstract_conflicts: List[str] = Field(default_factory=list)
    abstract_gaps: List[str] = Field(default_factory=list)
    document_evidence: List[DocumentEvidence] = Field(default_factory=list)
    document_support_summary: str = ""
    document_conflicts: List[str] = Field(default_factory=list)
    document_gaps: List[str] = Field(default_factory=list)
    citations: List[Citation] = Field(default_factory=list)
    tool_verdicts: List[ToolVerdictRecord] = Field(default_factory=list)
    candidate_calls: List[str] = Field(default_factory=list)
    curation_decision: CurationDecision = "REVIEW"
    curation_route: CurationRoute = "weak_or_no_match"
    curation_reason: str = ""
    biological_call_status: BiologicalCallStatus = "candidate_proposed"
    annotation_output_class: AnnotationOutputClass = "candidate_ec"
    evidence_tier: EvidenceTier = "insufficient"
    reaction_check_status: ReactionCheckStatus = "not_evaluated"
    reaction_check_reason: str = ""
    reaction_evidence: List[ReactionEvidence] = Field(default_factory=list)
    domain_evidence: List[DomainEvidence] = Field(default_factory=list)
    evidence_provenance: List[str] = Field(default_factory=list)
    seal_reason_summary: str = ""
    review_reason_categories: List[str] = Field(default_factory=list)
    decision_path: List[str] = Field(default_factory=list)
    passed_checks: List[str] = Field(default_factory=list)
    failed_checks: List[str] = Field(default_factory=list)
    not_evaluated_checks: List[str] = Field(default_factory=list)
    recommended_next_actions: List[str] = Field(default_factory=list)
    initial_final_call: str = ""
    initial_curation_decision: str = ""
    initial_confidence: str = ""
    initial_evidence_tier: str = ""
    followup_triggered: bool = False
    followup_actions: List[FollowUpAction] = Field(default_factory=list)
    followup_evidence: List[FollowUpEvidence] = Field(default_factory=list)
    followup_summary: str = ""
    followup_decision_change: str = ""
    followup_round1_summary: str = ""
    followup_round2_summary: str = ""
    followup_round_summaries: List[str] = Field(default_factory=list)
    followup_completed_rounds: int = 1
    followup_added_evidence_summary: List[str] = Field(default_factory=list)
    followup_candidate_evidence_summary: List[str] = Field(default_factory=list)
    followup_seal_grade_evidence_summary: List[str] = Field(default_factory=list)
    followup_no_improvement_reasons: List[str] = Field(default_factory=list)
    followup_remaining_gates: List[str] = Field(default_factory=list)
    followup_runtime_seconds: float = 0.0
    followup_rerun_runtime_seconds: float = 0.0
    workflow_route: str = ""
    fast_gate_decision: str = ""
    llm_adjudication_used: bool = False
    external_retrieval_used: bool = False


class ProteinPacket(BaseModel):
    protein_id: str
    species: str = ""
    description: str
    protein_length: int
    input_metadata: dict = Field(default_factory=dict)
    selected_tools: List[str]
    candidate_calls: List[str]
    tool_predictions: dict
    tool_summaries: list
