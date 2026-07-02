from __future__ import annotations

import json
import re
from typing import Any, Dict, List

from openai import OpenAI

from .config import (
    ALLOWED_LITERATURE_DOMAINS,
    OPENAI_API_KEY,
    OPENAI_MODEL,
    OPENAI_TIMEOUT_SECONDS,
    REFERENCE_DIR,
)
from .schemas import (
    Citation,
    DomainEvidence,
    DocumentEvidence,
    LiteratureBundle,
    LiteratureEvidence,
    ProteinPacket,
    ReactionEvidence,
    SpecificEcCandidate,
    ToolKeyMetrics,
    ToolVerdictRecord,
    VerificationResult,
)


TOOL_KEY_METRICS_SCHEMA: Dict[str, Any] = {
    "type": "object",
    "properties": {
        "probability": {"type": ["number", "null"]},
        "evalue": {"type": ["number", "null"]},
        "pident": {"type": ["number", "null"]},
        "qcovs": {"type": ["number", "null"]},
        "bitscore": {"type": ["number", "null"]},
        "bits": {"type": ["number", "null"]},
        "qtmscore": {"type": ["number", "null"]},
        "ttmscore": {"type": ["number", "null"]},
    },
    "required": [
        "probability",
        "evalue",
        "pident",
        "qcovs",
        "bitscore",
        "bits",
        "qtmscore",
        "ttmscore",
    ],
    "additionalProperties": False,
}


DOCUMENT_EVIDENCE_SCHEMA: Dict[str, Any] = {
    "type": "object",
    "properties": {
        "title": {"type": "string"},
        "url": {"type": "string"},
        "source": {
            "type": "string",
            "enum": [
                "europepmc",
                "pubmed",
                "uniprot",
                "interpro",
                "prosite",
                "pfam",
                "wikipedia",
                "web_search_fallback",
            ],
        },
        "document_type": {
            "type": "string",
            "enum": ["full_text", "curated_page", "metadata", "snippet"],
        },
        "query_used": {"type": "string"},
        "conclusion_excerpt": {"type": "string"},
        "function_claim": {"type": "string"},
        "support_level": {
            "type": "string",
            "enum": ["supports", "conflicts", "broad_context", "insufficient"],
        },
    },
    "required": [
        "title",
        "url",
        "source",
        "document_type",
        "query_used",
        "conclusion_excerpt",
        "function_claim",
        "support_level",
    ],
    "additionalProperties": False,
}


SPECIFIC_EC_CANDIDATE_SCHEMA: Dict[str, Any] = {
    "type": "object",
    "properties": {
        "ec_id": {"type": "string"},
        "name": {"type": "string"},
        "confidence": {"type": "string", "enum": ["low", "medium", "high"]},
        "evidence_basis": {"type": "array", "items": {"type": "string"}},
        "caveat": {"type": "string"},
    },
    "required": ["ec_id", "name", "confidence", "evidence_basis", "caveat"],
    "additionalProperties": False,
}


VERIFICATION_SCHEMA: Dict[str, Any] = {
    "type": "object",
    "properties": {
        "protein_id": {"type": "string"},
        "final_call": {"type": "string"},
        "final_call_type": {
            "type": "string",
            "enum": ["full_ec", "partial_ec", "enzyme_unspecified", "not_an_enzyme"],
        },
        "status": {"type": "string", "enum": ["accepted", "uncertain"]},
        "confidence": {"type": "string", "enum": ["low", "medium", "high"]},
        "verification_warning": {"type": "string"},
        "overall_rationale": {"type": "string"},
        "literature_summary": {"type": "string"},
        "literature_support_level": {
            "type": "string",
            "enum": ["abstract-backed", "snippet-only", "none"],
        },
        "final_decision_summary": {"type": "string"},
        "final_decision_reason": {"type": "string"},
        "decisive_evidence": {"type": "array", "items": {"type": "string"}},
        "conflicting_evidence": {"type": "array", "items": {"type": "string"}},
        "evidence_gaps": {"type": "array", "items": {"type": "string"}},
        "confidence_reason": {"type": "string"},
        "literature_reason": {"type": "string"},
        "specific_ec_candidates": {
            "type": "array",
            "items": SPECIFIC_EC_CANDIDATE_SCHEMA,
        },
        "abstract_support_summary": {"type": "string"},
        "abstract_conflicts": {"type": "array", "items": {"type": "string"}},
        "abstract_gaps": {"type": "array", "items": {"type": "string"}},
        "document_evidence": {"type": "array", "items": DOCUMENT_EVIDENCE_SCHEMA},
        "document_support_summary": {"type": "string"},
        "document_conflicts": {"type": "array", "items": {"type": "string"}},
        "document_gaps": {"type": "array", "items": {"type": "string"}},
        "citations": {
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "title": {"type": "string"},
                    "url": {"type": "string"},
                    "snippet": {"type": "string"},
                },
                "required": ["title", "url", "snippet"],
                "additionalProperties": False,
            },
        },
        "tool_verdicts": {
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "tool": {"type": "string"},
                    "tool_top_call": {"type": "string"},
                    "tool_verdict": {
                        "type": "string",
                        "enum": ["supportive", "generic", "conflicting", "insufficient"],
                    },
                    "tool_rationale": {"type": "string"},
                    "tool_analysis_summary": {"type": "string"},
                    "tool_supports_final_call": {
                        "type": "string",
                        "enum": ["yes", "partial", "no"],
                    },
                    "tool_key_metrics": TOOL_KEY_METRICS_SCHEMA,
                    "tool_strengths": {"type": "array", "items": {"type": "string"}},
                    "tool_limitations": {"type": "array", "items": {"type": "string"}},
                    "tool_reasoning": {"type": "string"},
                },
                "required": [
                    "tool",
                    "tool_top_call",
                    "tool_verdict",
                    "tool_rationale",
                    "tool_analysis_summary",
                    "tool_supports_final_call",
                    "tool_key_metrics",
                    "tool_strengths",
                    "tool_limitations",
                    "tool_reasoning",
                ],
                "additionalProperties": False,
            },
        },
        "candidate_calls": {"type": "array", "items": {"type": "string"}},
        "curation_decision": {
            "type": "string",
            "enum": ["SEAL", "REJECT", "REVIEW"],
        },
        "curation_route": {
            "type": "string",
            "enum": [
                "exact_swissprot",
                "swissprot_similarity",
                "trembl_like_similarity",
                "weak_or_no_match",
            ],
        },
        "curation_reason": {"type": "string"},
        "biological_call_status": {
            "type": "string",
            "enum": ["sealed", "candidate_proposed", "no_call", "rejected"],
        },
        "evidence_tier": {
            "type": "string",
            "enum": [
                "curated_homology",
                "homology_structure",
                "model_only",
                "broad_signal",
                "insufficient",
            ],
        },
        "reaction_check_status": {
            "type": "string",
            "enum": ["supported", "not_supported", "not_evaluated"],
        },
        "reaction_check_reason": {"type": "string"},
        "evidence_provenance": {"type": "array", "items": {"type": "string"}},
        "seal_reason_summary": {"type": "string"},
        "decision_path": {"type": "array", "items": {"type": "string"}},
        "passed_checks": {"type": "array", "items": {"type": "string"}},
        "failed_checks": {"type": "array", "items": {"type": "string"}},
        "not_evaluated_checks": {"type": "array", "items": {"type": "string"}},
        "recommended_next_actions": {"type": "array", "items": {"type": "string"}},
    },
    "required": [
        "protein_id",
        "final_call",
        "final_call_type",
        "status",
        "confidence",
        "verification_warning",
        "overall_rationale",
        "literature_summary",
        "literature_support_level",
        "final_decision_summary",
        "final_decision_reason",
        "decisive_evidence",
        "conflicting_evidence",
        "evidence_gaps",
        "confidence_reason",
        "literature_reason",
        "specific_ec_candidates",
        "abstract_support_summary",
        "abstract_conflicts",
        "abstract_gaps",
        "document_evidence",
        "document_support_summary",
        "document_conflicts",
        "document_gaps",
        "citations",
        "tool_verdicts",
        "candidate_calls",
        "curation_decision",
        "curation_route",
        "curation_reason",
        "biological_call_status",
        "evidence_tier",
        "reaction_check_status",
        "reaction_check_reason",
        "evidence_provenance",
        "seal_reason_summary",
        "decision_path",
        "passed_checks",
        "failed_checks",
        "not_evaluated_checks",
        "recommended_next_actions",
    ],
    "additionalProperties": False,
}


class HeuristicVerifier:
    """Deterministic fallback used for tests and offline development."""

    def verify(
        self,
        packet: ProteinPacket,
        literature_bundle: LiteratureBundle | None = None,
        document_evidence: List[DocumentEvidence] | None = None,
    ) -> VerificationResult:
        bundle = literature_bundle or LiteratureBundle()
        documents = document_evidence or []
        tool_summaries = packet.tool_summaries
        blast_summary = _find_tool(tool_summaries, "blast")
        foldseek_summary = _find_tool(tool_summaries, "foldseek")

        selected_call = _best_candidate_for_packet(packet)
        final_type = _call_type(selected_call)
        status = "uncertain"
        confidence = "low"
        rationale_parts: List[str] = []
        decisive_evidence: List[str] = []
        conflicting_evidence: List[str] = []
        evidence_gaps: List[str] = []

        supportive_tools: List[str] = []
        generic_tools: List[str] = []
        conflicting_tools: List[str] = []
        tool_verdicts: List[ToolVerdictRecord] = []

        for summary in tool_summaries:
            verdict = _classify_tool_verdict(summary, selected_call)
            rationale = _tool_rationale(verdict, summary["top_call"], selected_call)
            analysis_summary = _tool_analysis_summary(summary, verdict, selected_call)
            tool_reasoning = _tool_reasoning(summary, verdict, selected_call)
            tool_verdicts.append(
                ToolVerdictRecord(
                    tool=summary["tool"],
                    tool_top_call=summary["top_call"],
                    tool_verdict=verdict,
                    tool_rationale=rationale,
                    tool_analysis_summary=analysis_summary,
                    tool_supports_final_call=_support_level(verdict),
                    tool_key_metrics=ToolKeyMetrics.model_validate(
                        summary.get("summary_metrics", {})
                    ),
                    tool_strengths=_tool_strengths(summary, verdict),
                    tool_limitations=_tool_limitations(summary, verdict),
                    tool_reasoning=tool_reasoning,
                )
            )
            if verdict == "supportive":
                supportive_tools.append(summary["tool"])
                decisive_evidence.append(_tool_evidence_line(summary))
            elif verdict == "generic":
                generic_tools.append(summary["tool"])
            elif verdict == "conflicting":
                conflicting_tools.append(summary["tool"])
                conflicting_evidence.append(_tool_evidence_line(summary))

        if (
            selected_call not in {"not_an_enzyme", "enzyme_unspecified"}
            and blast_summary
            and foldseek_summary
            and blast_summary["top_call"] == selected_call
            and foldseek_summary["top_call"] == selected_call
        ):
            status = "accepted"
            confidence = "high"
            rationale_parts.append(
                f"BLAST and Foldseek both support the same call {selected_call}."
            )
            decisive_evidence.extend(
                [_tool_evidence_line(blast_summary), _tool_evidence_line(foldseek_summary)]
            )
        elif selected_call == "not_an_enzyme":
            status = "accepted"
            confidence = "medium"
            rationale_parts.append("The selected evidence does not support a specific enzyme call.")
            evidence_gaps.append("No selected tool produced a specific catalytic call worth promoting.")
        elif _is_partial_call(selected_call):
            status = "uncertain"
            confidence = "medium"
            rationale_parts.append(
                "Only broad enzyme evidence is available, so the call stays conservative."
            )
            evidence_gaps.append("No tool resolved the function to a specific full EC number.")
        elif selected_call == "enzyme_unspecified":
            status = "uncertain"
            confidence = "medium"
            rationale_parts.append(
                "Catalytic evidence exists, but it does not resolve to a specific EC call."
            )
            evidence_gaps.append("Catalytic signal is present, but no EC candidate is specific enough.")
        elif supportive_tools:
            status = "uncertain"
            confidence = "medium"
            rationale_parts.append(
                f"The call {selected_call} is proposed by {', '.join(sorted(supportive_tools))}, but it is not sealed by homology, structure, or reaction-level evidence."
            )
            evidence_gaps.append(
                "Full EC requires reaction-level confirmation: substrate/cofactor/domain/active-site evidence is missing."
            )
        else:
            rationale_parts.append("Evidence is limited or internally conflicting.")
            evidence_gaps.append("No tool provided exact support for the selected call.")

        if conflicting_tools:
            status = "uncertain" if status == "accepted" and confidence != "high" else status
            rationale_parts.append(
                f"Conflicts remain for {', '.join(sorted(conflicting_tools))}."
            )
        elif supportive_tools:
            rationale_parts.append("No strong conflicts remain among the selected tools.")

        if generic_tools:
            evidence_gaps.append(
                f"Some support remains broad rather than decisive: {', '.join(sorted(generic_tools))}."
            )

        if not decisive_evidence and supportive_tools:
            decisive_evidence.extend(
                [f"{tool} is directionally consistent with the final call." for tool in sorted(supportive_tools)]
            )

        literature_support_level = _literature_support_level(bundle.evidence)
        abstract_support_summary = _abstract_support_summary(selected_call, bundle.evidence)
        abstract_conflicts = _abstract_conflicts(selected_call, bundle.evidence)
        abstract_gaps = _abstract_gaps(selected_call, bundle.evidence)
        document_support_summary = _document_support_summary(selected_call, documents)
        document_conflicts = _document_conflicts(selected_call, documents)
        document_gaps = _document_gaps(selected_call, documents)
        if abstract_gaps:
            evidence_gaps.extend(abstract_gaps)
        if document_gaps:
            evidence_gaps.extend(document_gaps)
        if document_conflicts:
            conflicting_evidence.extend(document_conflicts)
        if literature_support_level == "abstract-backed":
            decisive_evidence.append("Abstract-backed literature evidence was retrieved before adjudication.")
        if any(item.support_level == "supports" for item in documents):
            decisive_evidence.append("Document conclusions support the selected function candidate.")

        literature_summary = _literature_summary(bundle.evidence)
        literature_reason = _literature_reason(literature_support_level, mode="mock")
        curation = _curation_assessment(
            selected_call=selected_call,
            status=status,
            confidence=confidence,
            tool_summaries=tool_summaries,
            tool_verdicts=tool_verdicts,
            literature_support_level=literature_support_level,
            abstract_conflicts=abstract_conflicts,
            abstract_gaps=abstract_gaps,
            document_evidence=documents,
            document_conflicts=document_conflicts,
            document_gaps=document_gaps,
            evidence_gaps=evidence_gaps,
        )
        strict_status = _strict_status(
            selected_call=selected_call,
            curation_decision=curation["curation_decision"],
            biological_call_status=curation["biological_call_status"],
            confidence=confidence,
        )
        if strict_status != status:
            rationale_parts.append(
                "Biologist-grade gating downgraded the display status because only SEAL decisions are treated as accepted annotations."
            )
        status = strict_status
        if curation["biological_call_status"] == "candidate_proposed":
            rationale_parts.append(
                "This remains a candidate proposal rather than a sealed biological annotation."
            )
        final_decision_summary = _final_decision_summary(
            selected_call,
            status,
            confidence,
            biological_call_status=curation["biological_call_status"],
        )
        final_decision_reason = " ".join(rationale_parts) or "No clear evidence pattern detected."
        confidence_reason = _confidence_reason(
            confidence, supportive_tools, conflicting_tools, selected_call
        )
        reaction_evidence = _reaction_evidence_from_summaries(tool_summaries) or _local_reaction_evidence(selected_call)
        domain_evidence = _domain_evidence_from_summaries(tool_summaries, selected_call)
        provenance = _evidence_provenance(
            tool_summaries=tool_summaries,
            reaction_evidence=reaction_evidence,
            domain_evidence=domain_evidence,
            literature_support_level=literature_support_level,
            document_evidence=documents,
        )
        seal_reason_summary = _seal_reason_summary(
            curation_decision=curation["curation_decision"],
            provenance=provenance,
            reaction_check_status=curation["reaction_check_status"],
            domain_evidence=domain_evidence,
        )
        specific_ec_candidates = _specific_ec_candidates(
            packet=packet,
            selected_call=selected_call,
            reaction_evidence=reaction_evidence,
        )

        return VerificationResult(
            protein_id=packet.protein_id,
            input_metadata=packet.input_metadata,
            final_call=selected_call,
            final_call_type=final_type,
            status=status,
            confidence=confidence,
            verification_warning="",
            overall_rationale=final_decision_reason,
            literature_summary=literature_summary,
            literature_support_level=literature_support_level,
            literature_evidence=bundle.evidence,
            final_decision_summary=final_decision_summary,
            final_decision_reason=final_decision_reason,
            decisive_evidence=_unique_strings(decisive_evidence),
            conflicting_evidence=_unique_strings(conflicting_evidence),
            evidence_gaps=_unique_strings(evidence_gaps),
            confidence_reason=confidence_reason,
            literature_reason=literature_reason,
            specific_ec_candidates=specific_ec_candidates,
            abstract_support_summary=abstract_support_summary,
            abstract_conflicts=_unique_strings(abstract_conflicts),
            abstract_gaps=_unique_strings(abstract_gaps),
            document_evidence=documents,
            document_support_summary=document_support_summary,
            document_conflicts=_unique_strings(document_conflicts),
            document_gaps=_unique_strings(document_gaps),
            citations=_merge_citations(
                _citations_from_evidence(bundle.evidence),
                _citations_from_documents(documents),
            ),
            reaction_evidence=reaction_evidence,
            domain_evidence=domain_evidence,
            evidence_provenance=provenance,
            seal_reason_summary=seal_reason_summary,
            tool_verdicts=tool_verdicts,
            candidate_calls=packet.candidate_calls,
            **curation,
        )


class OpenAIProteinVerifier:
    def __init__(self, model: str = OPENAI_MODEL, api_key: str = OPENAI_API_KEY) -> None:
        if not api_key:
            raise ValueError("OPENAI_API_KEY is required for the OpenAI verifier.")
        self.model = model
        self.client = OpenAI(api_key=api_key, timeout=OPENAI_TIMEOUT_SECONDS)

    def verify(
        self,
        packet: ProteinPacket,
        literature_bundle: LiteratureBundle | None = None,
        document_evidence: List[DocumentEvidence] | None = None,
    ) -> VerificationResult:
        bundle = literature_bundle or LiteratureBundle()
        documents = document_evidence or []
        system_prompt = (
            "You are an expert protein function verifier. "
            "You must adjudicate between candidate enzyme calls using the supplied tool summaries "
            "and literature/document evidence. "
            "The literature_evidence array is pre-retrieved evidence and should be treated as the primary literature input. "
            "The document_evidence array contains conclusion or function snippets from public documents, curated protein-family pages, and low-priority public knowledge sources such as Wikipedia. "
            "Use built-in web_search only when the provided literature evidence is missing or insufficient, and treat such results as snippet-only fallback support. "
            "Do not invent any new EC numbers for final_call. Select final_call only from candidate_calls or not_an_enzyme. "
            "However, when the evidence is broad or uncertain, also return specific_ec_candidates: 2-3 plausible full EC hypotheses for follow-up whenever any enzyme-class, domain, hit-title, reaction, literature, or document evidence gives a reasonable direction. "
            "Prefer concrete EC-form hypotheses such as 3.1.21.10 over broad labels such as hydrolase activity; broad labels may explain the rationale but should not be the user-facing candidate output. "
            "Those specific_ec_candidates may include tentative full ECs suggested by tool text, literature, documents, close homologs, reaction names, or domain/family context, but they must be marked low confidence unless directly supported. "
            "Never treat specific_ec_candidates as sealed annotations unless they are also the final_call and pass the curation gates. "
            "Abstract evidence may support or weaken the final_call, but it must not create a new final_call. "
            "Document evidence may support or weaken the final_call, but it must not create a new final_call. "
            "If the abstract evidence only supports a broad enzyme family or class, keep the result partial or uncertain. "
            "If document evidence only supports an enzyme family, domain, or general activity, keep the result REVIEW/partial instead of upgrading to a full EC. "
            "Return concise, reviewable explanation blocks rather than hidden chain-of-thought. "
            "Clearly separate which conclusions come from tool evidence, abstract evidence, and document evidence. "
            "Set verification_warning to an empty string unless there is a meaningful verifier-side warning to report. "
            "For the protein-level output, always provide the final decision summary, final decision reason, decisive evidence, conflicting evidence, evidence gaps, confidence reason, literature reason, specific EC candidate shortlist, abstract support summary, abstract conflicts, abstract gaps, document support summary, document conflicts, and document gaps. "
            "Also produce a curator-style decision using the curation workflow: curation_decision must be SEAL, REJECT, or REVIEW; curation_route must be exact_swissprot, swissprot_similarity, trembl_like_similarity, or weak_or_no_match. "
            "Use SEAL only when a specific function is supported by strong curated homology or combined homology+structure evidence and literature does not conflict. Use REJECT only when the selected annotation is contradicted by strong evidence. Use REVIEW when evidence is broad, partial, insufficient, model-only, or needs extra domain, variant, active-site, substrate, or co-expression analysis. "
            "Set status=accepted only when curation_decision=SEAL or a high-confidence explicit no-call is justified; REVIEW and REJECT full EC calls must be status=uncertain. "
            "Set biological_call_status to sealed for SEAL, candidate_proposed for REVIEW enzyme calls, rejected for REJECT, or no_call for high-confidence non-enzyme/no-call cases. "
            "Assign evidence_tier as curated_homology, homology_structure, model_only, broad_signal, or insufficient. ML/PLM-only full EC support must be evidence_tier=model_only and cannot produce SEAL. "
            "For full EC calls, explicitly evaluate reaction_check_status. If substrate/cofactor/domain/active-site or strong curated homology/structure evidence is missing, set reaction_check_status=not_evaluated or not_supported and add this exact evidence gap: Full EC requires reaction-level confirmation: substrate/cofactor/domain/active-site evidence is missing. "
            "Always include evidence_provenance as short labels explaining the evidence chain, e.g. Swiss-Prot BLAST, Foldseek, Rhea/reaction equation, domain/motif, abstract, document. "
            "If curation_decision is SEAL, seal_reason_summary must explain the specific evidence chain that makes the annotation sealable. "
            "For curation checks, include a document conclusion check under passed_checks, failed_checks, or not_evaluated_checks based on the supplied document_evidence. "
            "Always include decision_path as a short ordered list of curator-style routing steps, similar to a decision tree. "
            "When the decision is REVIEW or REJECT, recommended_next_actions should include a feedback-loop suggestion: use the verifier's evidence gaps or conflicts to choose targeted tools/searches to re-run, then verify the updated outputs again. "
            "Some tool summaries may include local follow-up evidence from unfiltered BLAST/Foldseek or EC/Rhea reaction lookup; treat this as additional evidence, but do not treat it as a newly executed heavy model. "
            "Domain comparison, variant effect prediction, active-site prediction, substrate prediction, and co-expression analysis are not actually run in this V1 system; list them under not_evaluated_checks or recommended_next_actions when relevant. "
            "For each tool, explain whether its top call supports the final call, what the key metrics mean, what the tool contributes, and what its limitations are. "
            "Prefer curated academic sources such as PubMed, PMC, Europe PMC, OpenAlex, and DOI landing pages. "
            f"Allowed literature domains: {', '.join(ALLOWED_LITERATURE_DOMAINS)}. "
            "Return structured JSON that matches the schema exactly."
        )
        user_payload = {
            "protein_id": packet.protein_id,
            "species": packet.species,
            "description": packet.description,
            "protein_length": packet.protein_length,
            "candidate_calls": packet.candidate_calls,
            "selected_tools": packet.selected_tools,
            "tool_summaries": packet.tool_summaries,
            "literature_queries": bundle.queries,
            "literature_evidence": [
                {
                    "title": item.title,
                    "url": item.url,
                    "source": item.source,
                    "evidence_type": item.evidence_type,
                    "abstract_excerpt": item.abstract_excerpt,
                    "abstract_text": item.abstract_text,
                    "query_used": item.query_used,
                }
                for item in bundle.evidence
            ],
            "document_evidence": [
                {
                    "title": item.title,
                    "url": item.url,
                    "source": item.source,
                    "document_type": item.document_type,
                    "query_used": item.query_used,
                    "conclusion_excerpt": item.conclusion_excerpt,
                    "function_claim": item.function_claim,
                    "support_level": item.support_level,
                }
                for item in documents
            ],
        }
        request_kwargs: Dict[str, Any] = {
            "model": self.model,
            "tools": [_build_web_search_tool(self.model)],
            "tool_choice": "auto",
            "include": ["web_search_call.action.sources"],
            "input": [
                {"role": "system", "content": system_prompt},
                {"role": "user", "content": json.dumps(user_payload, ensure_ascii=False)},
            ],
            "text": {
                "format": {
                    "type": "json_schema",
                    "name": "synaps_verification_result",
                    "strict": True,
                    "schema": VERIFICATION_SCHEMA,
                }
            },
        }
        if self.model.lower().startswith("gpt-5"):
            request_kwargs["reasoning"] = {"effort": "medium"}

        response = self.client.responses.create(**request_kwargs)
        payload = json.loads(response.output_text)
        result = VerificationResult.model_validate(payload)
        return _hydrate_result_with_literature(
            result=result,
            literature_bundle=bundle,
            document_evidence=documents,
            response_payload=response.model_dump(),
            packet=packet,
        )


def _build_web_search_tool(model: str) -> Dict[str, Any]:
    tool: Dict[str, Any] = {"type": "web_search"}
    model_name = model.lower()
    if model_name.startswith("gpt-5"):
        tool["filters"] = {"allowed_domains": ALLOWED_LITERATURE_DOMAINS}
    return tool


class SafeVerifier:
    def __init__(self, mode: str = "mock") -> None:
        self.mode = mode
        self.heuristic = HeuristicVerifier()
        self.openai = OpenAIProteinVerifier() if mode == "openai" else None

    def verify(
        self,
        packet: ProteinPacket,
        literature_bundle: LiteratureBundle | None = None,
        document_evidence: List[DocumentEvidence] | None = None,
    ) -> VerificationResult:
        bundle = literature_bundle or LiteratureBundle()
        documents = document_evidence or []
        if self.mode != "openai":
            return self.heuristic.verify(packet, bundle, documents)
        try:
            assert self.openai is not None
            return self.openai.verify(packet, bundle, documents)
        except Exception as exc:  # noqa: BLE001
            fallback = self.heuristic.verify(packet, bundle, documents)
            warning = _format_verifier_exception(exc)
            fallback.verification_warning = (
                "OpenAI verification failed, so this result uses heuristic fallback. "
                f"{warning}"
            )
            fallback.literature_reason = (
                "OpenAI literature verification failed, so abstract-backed evidence was kept when available and the final call comes from heuristic adjudication."
            )
            return fallback


def _hydrate_result_with_literature(
    *,
    result: VerificationResult,
    literature_bundle: LiteratureBundle,
    document_evidence: List[DocumentEvidence],
    response_payload: Dict[str, Any],
    packet: ProteinPacket,
) -> VerificationResult:
    extracted_citations = _extract_sources(response_payload)
    evidence = list(literature_bundle.evidence)
    if not any(item.evidence_type == "abstract" for item in evidence):
        evidence.extend(_fallback_evidence_from_citations(extracted_citations, literature_bundle.queries))

    result.literature_evidence = _dedupe_literature_evidence(evidence)
    result.literature_support_level = _literature_support_level(result.literature_evidence)
    if not result.abstract_support_summary:
        result.abstract_support_summary = _abstract_support_summary(
            result.final_call, result.literature_evidence
        )
    if not result.abstract_conflicts:
        result.abstract_conflicts = _abstract_conflicts(
            result.final_call, result.literature_evidence
        )
    if not result.abstract_gaps:
        result.abstract_gaps = _abstract_gaps(result.final_call, result.literature_evidence)
    if not result.literature_summary:
        result.literature_summary = _literature_summary(result.literature_evidence)
    if not result.literature_reason:
        result.literature_reason = _literature_reason(result.literature_support_level, mode="openai")
    result.document_evidence = _dedupe_document_evidence(
        result.document_evidence or document_evidence
    )
    if not result.document_support_summary:
        result.document_support_summary = _document_support_summary(
            result.final_call, result.document_evidence
        )
    if not result.document_conflicts:
        result.document_conflicts = _document_conflicts(
            result.final_call, result.document_evidence
        )
    if not result.document_gaps:
        result.document_gaps = _document_gaps(result.final_call, result.document_evidence)
    result.citations = _merge_citations(
        result.citations,
        _citations_from_evidence(result.literature_evidence),
        _citations_from_documents(result.document_evidence),
        extracted_citations,
    )
    if not result.reaction_evidence:
        result.reaction_evidence = _reaction_evidence_from_summaries(
            packet.tool_summaries
        ) or _local_reaction_evidence(result.final_call)
    if not result.domain_evidence:
        result.domain_evidence = _domain_evidence_from_summaries(
            packet.tool_summaries, result.final_call
        )
    if not result.evidence_provenance:
        result.evidence_provenance = _evidence_provenance(
            tool_summaries=packet.tool_summaries,
            reaction_evidence=result.reaction_evidence,
            domain_evidence=result.domain_evidence,
            literature_support_level=result.literature_support_level,
            document_evidence=result.document_evidence,
        )
    if not result.seal_reason_summary:
        result.seal_reason_summary = _seal_reason_summary(
            curation_decision=result.curation_decision,
            provenance=result.evidence_provenance,
            reaction_check_status=result.reaction_check_status,
            domain_evidence=result.domain_evidence,
        )
    result.specific_ec_candidates = _sanitize_specific_ec_candidates(
        result.specific_ec_candidates
    ) or _specific_ec_candidates(
        packet=packet,
        selected_call=result.final_call,
        reaction_evidence=result.reaction_evidence,
    )
    result.input_metadata = packet.input_metadata
    _apply_biologist_grade_gates(result)
    return result


def _format_verifier_exception(exc: Exception) -> str:
    raw_message = str(exc).strip()
    raw_body = getattr(exc, "body", None)
    combined = " ".join(str(item) for item in [raw_message, raw_body] if item)
    if "invalid_api_key" in combined or "Incorrect API key" in combined or "Error code: 401" in combined:
        return (
            "OpenAI authentication failed: the configured API key is invalid or has been revoked. "
            "Generate a new key, update OPENAI_API_KEY in .env, and restart the web server."
        )

    parts = [type(exc).__name__]
    message = _redact_sensitive_error_text(raw_message)
    if message:
        parts.append(message)

    body = raw_body
    if body and not isinstance(body, str):
        try:
            body = json.dumps(body, ensure_ascii=False)
        except Exception:  # noqa: BLE001
            body = str(body)
    body = _redact_sensitive_error_text(str(body)) if body else body
    if body and body not in message:
        parts.append(str(body))

    return ": ".join(part for part in parts if part)


def _redact_sensitive_error_text(text: str) -> str:
    text = re.sub(r"sk-[A-Za-z0-9_\\-]{12,}", "sk-***REDACTED***", text)
    text = re.sub(r"sk-proj-[A-Za-z0-9_\\-]{12,}", "sk-proj-***REDACTED***", text)
    return text


def _apply_biologist_grade_gates(result: VerificationResult) -> None:
    """Normalize OpenAI output so biological curation semantics stay strict."""
    is_full_ec = result.final_call_type == "full_ec"
    has_blast_support = any(
        item.tool == "blast" and item.tool_verdict == "supportive"
        for item in result.tool_verdicts
    )
    has_foldseek_support = any(
        item.tool == "foldseek"
        and item.tool_verdict == "supportive"
        and float(item.tool_key_metrics.bits or 0) >= 150
        and float(item.tool_key_metrics.qtmscore or 0) >= 0.8
        and float(item.tool_key_metrics.ttmscore or 0) >= 0.8
        for item in result.tool_verdicts
    )
    has_reaction_followup_support = any(
        item.tool == "reaction_check" and item.tool_verdict == "supportive"
        for item in result.tool_verdicts
    )
    has_model_specific_support = any(
        item.tool in {"clean", "deepgose", "proteinfer", "protrek"}
        and item.tool_verdict == "supportive"
        and item.tool_top_call == result.final_call
        for item in result.tool_verdicts
    )

    if is_full_ec and has_model_specific_support and not (has_blast_support or has_foldseek_support):
        result.evidence_tier = "model_only"
        result.curation_decision = "REVIEW"
        result.biological_call_status = "candidate_proposed"
        result.status = "uncertain"
        if not has_reaction_followup_support:
            result.reaction_check_status = "not_evaluated"
            result.reaction_check_reason = (
                "Full EC requires reaction-level confirmation: substrate/cofactor/domain/active-site evidence is missing."
            )
    elif is_full_ec and result.curation_decision == "SEAL":
        if result.evidence_tier not in {"curated_homology", "homology_structure"}:
            result.evidence_tier = "homology_structure" if has_foldseek_support and has_blast_support else result.evidence_tier
        if result.evidence_tier not in {"curated_homology", "homology_structure"}:
            result.curation_decision = "REVIEW"
            result.biological_call_status = "candidate_proposed"
            result.status = "uncertain"

    if result.curation_decision == "SEAL":
        result.status = "accepted"
        result.biological_call_status = "sealed"
    elif result.curation_decision == "REJECT":
        result.status = "uncertain"
        result.biological_call_status = "rejected"
    elif result.final_call == "not_an_enzyme" and result.confidence == "high":
        result.biological_call_status = "no_call"
        result.status = "accepted"
    else:
        result.biological_call_status = "candidate_proposed"
        result.status = "uncertain"

    if is_full_ec and result.reaction_check_status != "supported":
        gap = "Full EC requires reaction-level confirmation: substrate/cofactor/domain/active-site evidence is missing."
        if gap not in result.evidence_gaps:
            result.evidence_gaps.append(gap)
        failed = f"Reaction-level support check failed: {gap}"
        if not any("reaction-level support" in item.lower() for item in result.failed_checks):
            result.failed_checks.append(failed)
        if not result.reaction_check_reason:
            result.reaction_check_reason = gap

    if result.biological_call_status == "candidate_proposed" and not any(
        "candidate" in item.lower() for item in result.decision_path
    ):
        result.decision_path.append("Therefore the candidate remains REVIEW rather than a sealed annotation.")
    if result.final_decision_summary:
        result.final_decision_summary = _final_decision_summary(
            result.final_call,
            result.status,
            result.confidence,
            biological_call_status=result.biological_call_status,
        )
    result.annotation_output_class = _annotation_output_class(
        selected_call=result.final_call,
        selected_call_type=result.final_call_type,
        curation_decision=result.curation_decision,
        biological_call_status=result.biological_call_status,
    )
    result.seal_reason_summary = _seal_reason_summary(
        curation_decision=result.curation_decision,
        provenance=result.evidence_provenance,
        reaction_check_status=result.reaction_check_status,
        domain_evidence=result.domain_evidence,
    )


def _extract_sources(response_payload: Dict[str, Any]) -> List[Citation]:
    citations: List[Citation] = []

    def walk(node: Any) -> None:
        if isinstance(node, dict):
            sources = node.get("sources")
            if isinstance(sources, list):
                for source in sources:
                    url = source.get("url")
                    if not url:
                        continue
                    citations.append(
                        Citation(
                            title=source.get("title", url),
                            url=url,
                            snippet=source.get("snippet", ""),
                        )
                    )
            for value in node.values():
                walk(value)
        elif isinstance(node, list):
            for item in node:
                walk(item)

    walk(response_payload)
    return _merge_citations(citations)


def _fallback_evidence_from_citations(
    citations: List[Citation], queries: List[str]
) -> List[LiteratureEvidence]:
    query_used = queries[0] if queries else "openai_web_search"
    evidence: List[LiteratureEvidence] = []
    for citation in citations:
        evidence.append(
            LiteratureEvidence(
                title=citation.title,
                url=citation.url,
                source="web_search_fallback",
                evidence_type="snippet",
                abstract_text="",
                abstract_excerpt=citation.snippet,
                query_used=query_used,
            )
        )
    return evidence


def _citations_from_evidence(evidence: List[LiteratureEvidence]) -> List[Citation]:
    return _merge_citations(
        [
            Citation(
                title=item.title,
                url=item.url,
                snippet=item.abstract_excerpt or item.abstract_text,
            )
            for item in evidence
        ]
    )


def _citations_from_documents(evidence: List[DocumentEvidence]) -> List[Citation]:
    return _merge_citations(
        [
            Citation(
                title=item.title,
                url=item.url,
                snippet=item.conclusion_excerpt or item.function_claim,
            )
            for item in evidence
        ]
    )


def _merge_citations(*citation_lists: List[Citation]) -> List[Citation]:
    merged: List[Citation] = []
    seen = set()
    for citation_list in citation_lists:
        for citation in citation_list:
            if citation.url in seen:
                continue
            seen.add(citation.url)
            merged.append(citation)
    return merged


def _dedupe_literature_evidence(
    evidence: List[LiteratureEvidence],
) -> List[LiteratureEvidence]:
    deduped: List[LiteratureEvidence] = []
    seen = set()
    for item in evidence:
        if item.url in seen:
            continue
        seen.add(item.url)
        deduped.append(item)
    return deduped


def _dedupe_document_evidence(
    evidence: List[DocumentEvidence],
) -> List[DocumentEvidence]:
    deduped: List[DocumentEvidence] = []
    seen = set()
    for item in evidence:
        if item.url in seen:
            continue
        seen.add(item.url)
        deduped.append(item)
    return deduped


def _literature_support_level(evidence: List[LiteratureEvidence]) -> str:
    if any(item.evidence_type == "abstract" for item in evidence):
        return "abstract-backed"
    if evidence:
        return "snippet-only"
    return "none"


def _literature_summary(evidence: List[LiteratureEvidence]) -> str:
    support_level = _literature_support_level(evidence)
    if support_level == "none":
        return "No abstract-backed evidence was retrieved before adjudication."
    if support_level == "snippet-only":
        return "No explicit abstract was retrieved, so only snippet-level literature evidence was available."
    titles = ", ".join(item.title for item in evidence[:2])
    return f"Abstract-backed literature evidence was retrieved and used during adjudication. Top items include: {titles}."


def _literature_reason(support_level: str, *, mode: str) -> str:
    if support_level == "abstract-backed":
        return f"{mode.capitalize()} verification used explicit abstract evidence together with tool outputs."
    if support_level == "snippet-only":
        return (
            f"{mode.capitalize()} verification did not retrieve an abstract, so only low-priority snippet evidence was available."
        )
    return f"{mode.capitalize()} verification relied on tool evidence because no literature evidence was retrieved."


def _abstract_support_summary(
    selected_call: str, evidence: List[LiteratureEvidence]
) -> str:
    support_level = _literature_support_level(evidence)
    if support_level == "none":
        return "No abstract-backed literature evidence was available."
    if support_level == "snippet-only":
        return "Only snippet-level literature evidence was available, so literature support remained weak."
    return (
        f"Retrieved {sum(item.evidence_type == 'abstract' for item in evidence)} abstract-backed literature item(s) to contextualize the selected call {selected_call}."
    )


def _abstract_conflicts(selected_call: str, evidence: List[LiteratureEvidence]) -> List[str]:
    if selected_call == "not_an_enzyme":
        if any(
            any(marker in (item.abstract_text + " " + item.abstract_excerpt).lower() for marker in ["enzyme", "enzymatic", "hydrolase", "transferase", "oxidoreductase"])
            for item in evidence
        ):
            return ["Some literature language is enzyme-like, so the non-enzyme call remains conservative rather than definitive."]
    return []


def _abstract_gaps(selected_call: str, evidence: List[LiteratureEvidence]) -> List[str]:
    support_level = _literature_support_level(evidence)
    gaps: List[str] = []
    if support_level == "none":
        gaps.append("No abstract-backed evidence was retrieved.")
    elif support_level == "snippet-only":
        gaps.append("Only snippet-level literature support was available; no explicit abstract was retrieved.")
    if _is_partial_call(selected_call):
        gaps.append("Abstract evidence does not narrow the function to a specific full EC number.")
    if selected_call == "enzyme_unspecified":
        gaps.append("Abstract evidence does not resolve the protein beyond a general enzyme-like role.")
    return gaps


def _document_support_summary(
    selected_call: str, evidence: List[DocumentEvidence]
) -> str:
    if not evidence:
        return "No document-level conclusion evidence was retrieved for this protein."
    support_counts = {
        "supports": sum(item.support_level == "supports" for item in evidence),
        "conflicts": sum(item.support_level == "conflicts" for item in evidence),
        "broad_context": sum(item.support_level == "broad_context" for item in evidence),
        "insufficient": sum(item.support_level == "insufficient" for item in evidence),
    }
    if support_counts["supports"]:
        return (
            f"Document conclusions include {support_counts['supports']} item(s) supporting {selected_call}, "
            f"with {support_counts['broad_context']} broad-context item(s)."
        )
    if support_counts["conflicts"]:
        return (
            f"Document conclusions include {support_counts['conflicts']} item(s) conflicting with {selected_call}."
        )
    if support_counts["broad_context"]:
        return (
            f"Document conclusions provide broad functional context for {selected_call}, but not enough specificity to seal the call."
        )
    return "Retrieved documents did not contain a usable function conclusion."


def _document_conflicts(
    selected_call: str, evidence: List[DocumentEvidence]
) -> List[str]:
    conflicts: List[str] = []
    for item in evidence:
        if item.support_level != "conflicts":
            continue
        conflicts.append(
            f"Document conclusion conflict from {item.source}: {item.function_claim or item.conclusion_excerpt}"
        )
    if selected_call == "not_an_enzyme":
        for item in evidence:
            if item.support_level in {"supports", "broad_context"}:
                conflicts.append(
                    f"Document evidence is enzyme-like despite not_an_enzyme final call: {item.function_claim or item.conclusion_excerpt}"
                )
    return _unique_strings(conflicts)


def _document_gaps(selected_call: str, evidence: List[DocumentEvidence]) -> List[str]:
    gaps: List[str] = []
    if not evidence:
        gaps.append("No document conclusion snippets were retrieved.")
        return gaps
    if not any(item.support_level == "supports" for item in evidence):
        gaps.append("Document evidence does not directly support the selected candidate.")
    if _is_partial_call(selected_call) or selected_call == "enzyme_unspecified":
        gaps.append("Document evidence does not resolve the function beyond broad family or enzyme context.")
    if all(item.support_level == "broad_context" for item in evidence):
        gaps.append("Document snippets provide broad context only; no specific full EC conclusion was found.")
    return _unique_strings(gaps)


def _reaction_evidence_from_summaries(tool_summaries: List[Dict[str, Any]]) -> List[ReactionEvidence]:
    evidence: List[ReactionEvidence] = []
    for summary in tool_summaries:
        for prediction in summary.get("predictions", []) or []:
            payload = prediction.get("reaction_evidence")
            if isinstance(payload, dict):
                evidence.append(ReactionEvidence.model_validate(payload))
                continue
            ec_id = prediction.get("EC_ID")
            if summary.get("tool") != "reaction_check" or not ec_id:
                continue
            rhea_ids = _as_list(prediction.get("Rhea_ID"))
            reaction_text = str(prediction.get("Rhea_description") or prediction.get("reaction_equation") or "")
            evidence.append(
                ReactionEvidence(
                    ec_id=str(ec_id),
                    ec_name=str(prediction.get("EC_description") or ""),
                    rhea_ids=[str(item) for item in rhea_ids],
                    reaction_equations=[reaction_text] if reaction_text else [],
                    go_terms=[str(item) for item in _as_list(prediction.get("GO_term"))],
                    substrates=[str(item) for item in _as_list(prediction.get("substrates"))],
                    cofactors=[str(item) for item in _as_list(prediction.get("cofactors"))],
                    active_site_motifs=[str(item) for item in _as_list(prediction.get("active_site_motifs"))],
                    support_types=_reaction_support_types(prediction),
                    evidence_source=str(prediction.get("followup_source") or "reaction_check"),
                    evidence_summary=str(
                        prediction.get("reaction_equation")
                        or prediction.get("Rhea_description")
                        or prediction.get("EC_description")
                        or ""
                    ),
                )
            )
    return _dedupe_reaction_evidence(evidence)


def _reaction_support_types(prediction: Dict[str, Any]) -> List[str]:
    support: List[str] = []
    if prediction.get("reaction_equation") or prediction.get("Rhea_description"):
        support.append("reaction_equation")
    if prediction.get("Rhea_ID"):
        support.append("rhea_mapping")
    if prediction.get("substrates") or prediction.get("cofactors"):
        support.append("substrate_cofactor_context")
    if prediction.get("active_site_motifs") or prediction.get("catalytic_residue_hints"):
        support.append("active_site_or_motif")
    return support or ["context_only"]


def _dedupe_reaction_evidence(evidence: List[ReactionEvidence]) -> List[ReactionEvidence]:
    deduped: List[ReactionEvidence] = []
    seen: set[str] = set()
    for item in evidence:
        key = f"{item.ec_id}|{';'.join(item.rhea_ids)}|{';'.join(item.reaction_equations)}"
        if key in seen:
            continue
        seen.add(key)
        deduped.append(item)
    return deduped


def _domain_evidence_from_summaries(
    tool_summaries: List[Dict[str, Any]], selected_call: str
) -> List[DomainEvidence]:
    evidence: List[DomainEvidence] = []
    for summary in tool_summaries:
        tool = str(summary.get("tool") or "")
        for prediction in summary.get("predictions", []) or []:
            payload = prediction.get("domain_evidence")
            if isinstance(payload, dict):
                evidence.append(DomainEvidence.model_validate(payload))
                continue
            for value, evidence_type in _domain_values_from_prediction(prediction):
                evidence.append(
                    DomainEvidence(
                        source=str(prediction.get("followup_source") or tool or "selected outputs"),
                        domain_id=_domain_id(value),
                        domain_name=_domain_name(value),
                        evidence_type=evidence_type,
                        active_site_motifs=[
                            str(item)
                            for item in _as_list(
                                prediction.get("active_site_motifs")
                                or prediction.get("active_site_motif")
                                or prediction.get("prosite_motif")
                            )
                        ],
                        catalytic_residue_hints=[
                            str(item)
                            for item in _as_list(
                                prediction.get("catalytic_residue_hints")
                                or prediction.get("catalytic_residue")
                                or prediction.get("catalytic_residues")
                            )
                        ],
                        supports_final_call=_domain_support_level(prediction, selected_call),
                        evidence_summary=_domain_summary(value, prediction, selected_call),
                    )
                )
    return _dedupe_domain_evidence(evidence)


def _domain_values_from_prediction(prediction: Dict[str, Any]) -> List[tuple[str, str]]:
    values: List[tuple[str, str]] = []
    for key, evidence_type in (
        ("pfam_prediction", "pfam"),
        ("pfam_description", "pfam"),
        ("interpro_id", "interpro"),
        ("interpro_description", "interpro"),
        ("prosite_id", "prosite"),
        ("prosite_motif", "active_site_motif"),
        ("active_site_motif", "active_site_motif"),
        ("active_site_motifs", "active_site_motif"),
        ("catalytic_residue", "catalytic_residue"),
        ("catalytic_residues", "catalytic_residue"),
    ):
        for value in _as_list(prediction.get(key)):
            text = str(value).strip()
            if text:
                values.append((text, evidence_type))
    return values


def _domain_id(value: str) -> str:
    match = re.search(r"\b(PF\d{5}|IPR\d{6}|PS\d{5}|SM\d{5})\b", value)
    return match.group(1) if match else ""


def _domain_name(value: str) -> str:
    return re.sub(r"\b(PF\d{5}|IPR\d{6}|PS\d{5}|SM\d{5})\b", "", value).strip(" ():-")


def _domain_support_level(prediction: Dict[str, Any], selected_call: str) -> str:
    if selected_call in {"not_an_enzyme", "enzyme_unspecified"} or _is_partial_call(selected_call):
        return "partial"
    ec_values = [str(value) for value in _as_list(prediction.get("EC_ID"))]
    if selected_call in ec_values:
        return "yes"
    if ec_values or prediction.get("GO_term") or prediction.get("GO_name"):
        return "partial"
    return "partial"


def _domain_summary(value: str, prediction: Dict[str, Any], selected_call: str) -> str:
    active_site = _as_list(
        prediction.get("active_site_motifs")
        or prediction.get("active_site_motif")
        or prediction.get("prosite_motif")
    )
    catalytic = _as_list(
        prediction.get("catalytic_residue_hints")
        or prediction.get("catalytic_residue")
        or prediction.get("catalytic_residues")
    )
    pieces = [f"Domain/motif signal: {value}"]
    if selected_call and selected_call not in {"not_an_enzyme", "enzyme_unspecified"}:
        pieces.append(f"checked against {selected_call}")
    if active_site:
        pieces.append(f"active-site motif hint: {', '.join(str(item) for item in active_site[:3])}")
    if catalytic:
        pieces.append(f"catalytic residue hint: {', '.join(str(item) for item in catalytic[:3])}")
    return "; ".join(pieces)


def _dedupe_domain_evidence(evidence: List[DomainEvidence]) -> List[DomainEvidence]:
    deduped: List[DomainEvidence] = []
    seen: set[str] = set()
    for item in evidence:
        key = f"{item.source}|{item.domain_id}|{item.domain_name}|{item.evidence_type}|{';'.join(item.active_site_motifs)}"
        if key in seen:
            continue
        seen.add(key)
        deduped.append(item)
    return deduped[:8]


def _evidence_provenance(
    *,
    tool_summaries: List[Dict[str, Any]],
    reaction_evidence: List[ReactionEvidence],
    domain_evidence: List[DomainEvidence],
    literature_support_level: str,
    document_evidence: List[DocumentEvidence],
) -> List[str]:
    provenance: List[str] = []
    for summary in tool_summaries:
        tool = str(summary.get("tool") or "")
        top_call = str(summary.get("top_call") or "")
        metrics = summary.get("summary_metrics", {}) or {}
        if tool == "blast" and top_call != "no_signal":
            provenance.append(
                "Swiss-Prot BLAST evidence"
                + _metric_suffix(metrics, ["pident", "qcovs", "evalue", "bitscore"])
            )
        elif tool == "trembl_blast" and top_call != "no_signal":
            provenance.append(
                "TrEMBL BLAST expansion evidence"
                + _metric_suffix(metrics, ["pident", "qcovs", "evalue", "bitscore"])
            )
        elif tool == "foldseek" and top_call != "no_signal":
            provenance.append(
                "Foldseek structural evidence"
                + _metric_suffix(metrics, ["bits", "qtmscore", "ttmscore"])
            )
        elif tool == "reaction_check":
            provenance.append("Local EC/Rhea reaction evidence")
        elif tool == "domain_check":
            provenance.append("Domain/motif evidence from selected outputs")
        elif tool in {"clean", "deepgose", "proteinfer", "protrek"} and top_call != "no_signal":
            provenance.append(f"{tool} ML/PLM prediction evidence")
    if reaction_evidence:
        support = sorted({support for item in reaction_evidence for support in item.support_types})
        provenance.append("Reaction-level support: " + (", ".join(support) if support else "context"))
    if domain_evidence:
        support = sorted({item.evidence_type for item in domain_evidence})
        provenance.append("Domain/motif support: " + ", ".join(support))
    if literature_support_level == "abstract-backed":
        provenance.append("Abstract-backed literature evidence")
    if any(item.support_level == "supports" for item in document_evidence):
        provenance.append("Curated/document conclusion support")
    elif any(item.support_level == "broad_context" for item in document_evidence):
        provenance.append("Curated/document broad family context")
    return _unique_strings(provenance)


def _metric_suffix(metrics: Dict[str, Any], keys: List[str]) -> str:
    values = [f"{key}={metrics[key]}" for key in keys if metrics.get(key) not in {None, ""}]
    return f" ({', '.join(values)})" if values else ""


def _seal_reason_summary(
    *,
    curation_decision: str,
    provenance: List[str],
    reaction_check_status: str,
    domain_evidence: List[DomainEvidence],
) -> str:
    if curation_decision != "SEAL":
        return "Not sealed: result remains REVIEW/REJECT until the missing evidence gates are resolved."
    pieces = [item for item in provenance if item][:5]
    if reaction_check_status == "supported":
        pieces.append("reaction gate passed")
    if domain_evidence:
        pieces.append("domain/motif evidence recorded")
    if not pieces:
        return "Sealed because strong curated evidence supported the same specific function without conflicts."
    return "Sealed because: " + "; ".join(_unique_strings(pieces)[:6]) + "."


def _local_reaction_evidence(ec_id: str) -> List[ReactionEvidence]:
    if ec_id in {"", "not_an_enzyme", "enzyme_unspecified"} or _is_partial_call(ec_id):
        return []
    try:
        ec_info = json.loads((REFERENCE_DIR / "ec_dict.json").read_text()).get(ec_id)
    except Exception:  # noqa: BLE001
        return []
    if not ec_info:
        return []
    rhea_ids = [str(item) for item in (ec_info[1] if len(ec_info) > 1 and ec_info[1] else [])]
    go_terms = [str(item) for item in (ec_info[2] if len(ec_info) > 2 and ec_info[2] else [])]
    go_names = [str(item) for item in (ec_info[3] if len(ec_info) > 3 and ec_info[3] else [])]
    reaction_text = str(ec_info[5][0]) if len(ec_info) > 5 and ec_info[5] else ""
    substrates, cofactors = _reaction_participants(reaction_text)
    support_types: List[str] = []
    if reaction_text:
        support_types.append("reaction_equation")
    if rhea_ids:
        support_types.append("rhea_mapping")
    if substrates or cofactors:
        support_types.append("substrate_cofactor_context")
    return [
        ReactionEvidence(
            ec_id=ec_id,
            ec_name=str(ec_info[0]),
            rhea_ids=rhea_ids,
            reaction_equations=[reaction_text] if reaction_text else [],
            go_terms=go_terms,
            go_names=go_names,
            substrates=substrates,
            cofactors=cofactors,
            support_types=support_types or ["context_only"],
            evidence_source="local ec_dict.json",
            evidence_summary=_reaction_summary(ec_id, str(ec_info[0]), reaction_text, rhea_ids, substrates, cofactors),
        )
    ]


_EC_CLASS_FALLBACK_CANDIDATES: Dict[str, List[tuple[str, str]]] = {
    "1": [
        ("1.1.1.1", "alcohol dehydrogenase"),
        ("1.1.1.37", "malate dehydrogenase"),
        ("1.2.1.12", "glyceraldehyde-3-phosphate dehydrogenase"),
    ],
    "2": [
        ("2.7.1.1", "hexokinase"),
        ("2.7.7.7", "DNA-directed DNA polymerase"),
        ("2.1.1.37", "DNA methyltransferase"),
    ],
    "3": [
        ("3.1.1.1", "carboxylesterase"),
        ("3.1.2.12", "S-formylglutathione hydrolase"),
        ("3.1.3.2", "acid phosphatase"),
    ],
    "4": [
        ("4.1.1.1", "pyruvate decarboxylase"),
        ("4.2.1.1", "carbonic anhydrase"),
        ("4.3.1.3", "histidine ammonia-lyase"),
    ],
    "5": [
        ("5.3.1.9", "glucose-6-phosphate isomerase"),
        ("5.4.2.2", "phosphoglucomutase"),
        ("5.1.3.2", "UDP-glucose 4-epimerase"),
    ],
    "6": [
        ("6.3.1.14", "diphthine-ammonia ligase"),
        ("6.3.2.2", "glutamate-cysteine ligase"),
        ("6.3.4.13", "phosphoribosylamine-glycine ligase"),
    ],
    "7": [
        ("7.1.2.2", "NADH:ubiquinone reductase"),
        ("7.2.2.8", "P-type Na+ transporter"),
        ("7.4.2.8", "ABC-type phosphate transporter"),
    ],
}

_EC_DICT_CACHE: Dict[str, Any] | None = None


def _specific_ec_candidates(
    *,
    packet: ProteinPacket,
    selected_call: str,
    reaction_evidence: List[ReactionEvidence] | None = None,
) -> List[SpecificEcCandidate]:
    """Build a low-risk shortlist of concrete EC hypotheses for curator follow-up."""
    scored: Dict[str, Dict[str, Any]] = {}

    def add(
        ec_id: str,
        *,
        name: str = "",
        confidence: str = "low",
        basis: str = "",
        caveat: str = "",
        score: float = 0.0,
    ) -> None:
        ec_id = str(ec_id).strip()
        if not _looks_like_full_ec(ec_id):
            return
        existing = scored.setdefault(
            ec_id,
            {
                "name": _ec_name(ec_id) or name,
                "confidence": confidence,
                "evidence_basis": [],
                "caveat": caveat
                or "Tentative candidate for follow-up; not a sealed annotation.",
                "score": 0.0,
            },
        )
        if name and not existing["name"]:
            existing["name"] = name
        if basis and basis not in existing["evidence_basis"]:
            existing["evidence_basis"].append(basis)
        if _confidence_rank(confidence) > _confidence_rank(existing["confidence"]):
            existing["confidence"] = confidence
        existing["score"] = max(existing["score"], score) + (0.5 if basis else 0.0)

    if _looks_like_full_ec(selected_call):
        add(
            selected_call,
            confidence="medium",
            basis="Selected by the verifier as the current best concrete EC candidate.",
            caveat="Still subject to curation gates; REVIEW means this is proposed, not sealed.",
            score=80,
        )

    for candidate in packet.candidate_calls:
        add(
            candidate,
            confidence="medium" if candidate == selected_call else "low",
            basis="Present in the normalized SYNAPS candidate set.",
            caveat="Candidate came from selected tool outputs; verify with homology/reaction/domain evidence.",
            score=60 if candidate == selected_call else 45,
        )

    for summary in packet.tool_summaries:
        tool = str(summary.get("tool") or "tool")
        top_call = str(summary.get("top_call") or "")
        if _looks_like_full_ec(top_call):
            add(
                top_call,
                confidence="medium",
                basis=f"{tool} top call.",
                caveat="Tool-level candidate; requires independent biological verification.",
                score=55,
            )
        for ec_id in summary.get("top_ec_terms", []) or []:
            add(
                str(ec_id),
                confidence="low",
                basis=f"{tool} reported this EC among top terms.",
                caveat="Tool-reported candidate; may be weak or conflicting.",
                score=40,
            )
        for prediction in summary.get("predictions", []) or []:
            for ec_id in _as_list(prediction.get("EC_ID")):
                add(
                    str(ec_id),
                    confidence="low",
                    basis=f"{tool} prediction list contains this EC.",
                    caveat="Long-list candidate; use only as a follow-up hypothesis.",
                    score=25,
                )

    for reaction in reaction_evidence or []:
        add(
            reaction.ec_id,
            name=reaction.ec_name,
            confidence="medium",
            basis=(
                f"Reaction/Rhea lookup found {reaction.ec_id}"
                + (f" ({reaction.ec_name})" if reaction.ec_name else "")
            ),
            caveat="Reaction metadata exists, but protein-specific active-site/substrate support may still be missing.",
            score=58,
        )

    if not scored:
        for index, (ec_id, name) in enumerate(_fallback_candidates_from_partial_calls(packet.candidate_calls)):
            add(
                ec_id,
                name=name,
                confidence="low",
                basis="Generated from broad EC class only because no specific EC was resolved.",
                caveat="Hypothesis-only class fallback; useful for prioritizing follow-up searches, not annotation.",
                score=5 - (index * 0.1),
            )

    ranked = sorted(
        scored.items(),
        key=lambda item: (
            _confidence_rank(item[1]["confidence"]),
            item[1]["score"],
            len(item[1]["evidence_basis"]),
            item[0],
        ),
        reverse=True,
    )
    return [
        SpecificEcCandidate(
            ec_id=ec_id,
            name=str(payload.get("name") or _ec_name(ec_id) or ""),
            confidence=payload.get("confidence", "low"),
            evidence_basis=_unique_strings(payload.get("evidence_basis", []))[:4],
            caveat=str(payload.get("caveat") or "Tentative candidate for follow-up."),
        )
        for ec_id, payload in ranked[:3]
    ]


def _sanitize_specific_ec_candidates(
    candidates: List[SpecificEcCandidate],
) -> List[SpecificEcCandidate]:
    sanitized: List[SpecificEcCandidate] = []
    seen: set[str] = set()
    for item in candidates or []:
        if not _looks_like_full_ec(item.ec_id) or item.ec_id in seen:
            continue
        seen.add(item.ec_id)
        sanitized.append(
            SpecificEcCandidate(
                ec_id=item.ec_id,
                name=item.name or _ec_name(item.ec_id) or "",
                confidence=item.confidence,
                evidence_basis=item.evidence_basis[:4],
                caveat=item.caveat
                or "Tentative candidate for follow-up; not a sealed annotation.",
            )
        )
        if len(sanitized) >= 3:
            break
    return sanitized


def _fallback_candidates_from_partial_calls(candidate_calls: List[str]) -> List[tuple[str, str]]:
    for call in candidate_calls:
        parts = str(call).split(".")
        if len(parts) != 4 or not parts[0].isdigit() or "-" not in parts:
            continue
        class_candidates = _EC_CLASS_FALLBACK_CANDIDATES.get(parts[0], [])
        if parts[1].isdigit():
            prefix = f"{parts[0]}.{parts[1]}."
            narrowed = [item for item in class_candidates if item[0].startswith(prefix)]
            if narrowed:
                return narrowed[:3]
        return class_candidates[:3]
    return []


def _ec_name(ec_id: str) -> str:
    global _EC_DICT_CACHE
    if _EC_DICT_CACHE is None:
        try:
            _EC_DICT_CACHE = json.loads((REFERENCE_DIR / "ec_dict.json").read_text())
        except Exception:  # noqa: BLE001
            _EC_DICT_CACHE = {}
    ec_info = _EC_DICT_CACHE.get(ec_id) if _EC_DICT_CACHE else None
    if isinstance(ec_info, list) and ec_info:
        return str(ec_info[0])
    return ""


def _confidence_rank(confidence: str) -> int:
    return {"low": 1, "medium": 2, "high": 3}.get(str(confidence), 1)


def _reaction_participants(reaction_text: str) -> tuple[List[str], List[str]]:
    if not reaction_text:
        return [], []
    text = re.sub(r"^Catalysis of (the )?(reversible )?reaction:\s*", "", reaction_text, flags=re.I)
    text = text.rstrip(".")
    sides = re.split(r"\s+=\s+|\s+<=>\s+|\s+=>\s+", text, maxsplit=1)
    raw_terms = re.split(r"\s+\+\s+", sides[0] if sides else text)
    skip = {"h+", "h2o", "water", "phosphate", "diphosphate", "orthophosphate"}
    cofactor_markers = {
        "atp",
        "adp",
        "amp",
        "nad+",
        "nadh",
        "nadp+",
        "nadph",
        "coa",
        "fad",
        "fadh2",
        "gdp",
        "gtp",
        "ctp",
        "utp",
        "udp",
    }
    substrates: List[str] = []
    cofactors: List[str] = []
    for raw in raw_terms:
        term = raw.strip()
        if not term:
            continue
        normalized = term.lower()
        if normalized in cofactor_markers:
            cofactors.append(term)
        elif normalized not in skip and not normalized.isdigit():
            substrates.append(term)
    return _unique_strings(substrates)[:6], _unique_strings(cofactors)[:6]


def _reaction_summary(
    ec_id: str,
    ec_name: str,
    reaction_text: str,
    rhea_ids: List[str],
    substrates: List[str],
    cofactors: List[str],
) -> str:
    parts = [f"{ec_id} {ec_name}".strip()]
    if rhea_ids:
        parts.append(f"Rhea {', '.join(rhea_ids[:3])}")
    if reaction_text:
        parts.append(reaction_text)
    if substrates:
        parts.append(f"substrate context: {', '.join(substrates[:3])}")
    if cofactors:
        parts.append(f"cofactor context: {', '.join(cofactors[:3])}")
    return "; ".join(parts)


def _as_list(value: Any) -> List[Any]:
    if value is None or value == "":
        return []
    if isinstance(value, list):
        return value
    if isinstance(value, tuple):
        return list(value)
    if isinstance(value, str) and ";" in value:
        return [item.strip() for item in value.split(";") if item.strip()]
    return [value]


def _best_candidate_for_packet(packet: ProteinPacket) -> str:
    full_ec = [
        candidate
        for candidate in packet.candidate_calls
        if _looks_like_full_ec(candidate)
    ]
    if full_ec:
        ranked = sorted(
            full_ec,
            key=lambda candidate: (
                _candidate_evidence_score(candidate, packet.tool_summaries),
                candidate,
            ),
            reverse=True,
        )
        return ranked[0]
    return _best_candidate(packet.candidate_calls)


def _candidate_evidence_score(candidate: str, tool_summaries: List[Dict[str, Any]]) -> float:
    score = 0.0
    for summary in tool_summaries:
        tool = str(summary.get("tool") or "").lower()
        top_call = str(summary.get("top_call") or "")
        top_ec_terms = [str(item) for item in summary.get("top_ec_terms", []) or []]
        metrics = summary.get("summary_metrics", {}) or {}
        if top_call == candidate:
            score += _tool_base_score(tool) + _metric_support_bonus(tool, metrics)
        elif candidate in top_ec_terms:
            score += (_tool_base_score(tool) * 0.55) + (_metric_support_bonus(tool, metrics) * 0.4)
        for prediction in summary.get("predictions", []) or []:
            ec_values = [str(item) for item in _as_list(prediction.get("EC_ID"))]
            if candidate in ec_values:
                score += _tool_prediction_score(tool, prediction)
    if _ec_name(candidate):
        score += 1.0
    return score


def _tool_base_score(tool: str) -> float:
    if tool == "blast":
        return 45.0
    if tool == "foldseek":
        return 40.0
    if tool == "clean":
        return 18.0
    if tool in {"deepgose", "proteinfer", "protrek"}:
        return 14.0
    if tool in {"reaction_check", "domain_check"}:
        return 24.0
    return 8.0


def _metric_support_bonus(tool: str, metrics: Dict[str, Any]) -> float:
    bonus = 0.0
    if tool == "blast":
        pident = _safe_float(metrics.get("pident"))
        qcovs = _safe_float(metrics.get("qcovs"))
        bitscore = _safe_float(metrics.get("bitscore"))
        if pident >= 95 and qcovs >= 90:
            bonus += 30
        elif pident >= 60 and qcovs >= 70:
            bonus += 18
        elif pident >= 35 and qcovs >= 40:
            bonus += 8
        if bitscore >= 200:
            bonus += 8
    elif tool == "foldseek":
        qtmscore = _safe_float(metrics.get("qtmscore"))
        ttmscore = _safe_float(metrics.get("ttmscore"))
        bits = _safe_float(metrics.get("bits"))
        if qtmscore >= 0.8 and ttmscore >= 0.8:
            bonus += 26
        elif qtmscore >= 0.5 and ttmscore >= 0.5:
            bonus += 12
        if bits >= 150:
            bonus += 8
    else:
        probability = _safe_float(metrics.get("probability"))
        if probability >= 0.9:
            bonus += 6
        elif probability >= 0.7:
            bonus += 3
    return bonus


def _tool_prediction_score(tool: str, prediction: Dict[str, Any]) -> float:
    metrics = {
        "pident": prediction.get("pident"),
        "qcovs": prediction.get("qcovs"),
        "bitscore": prediction.get("bitscore"),
        "bits": prediction.get("bits"),
        "qtmscore": prediction.get("qtmscore"),
        "ttmscore": prediction.get("ttmscore"),
        "probability": prediction.get("probability"),
    }
    return max(1.0, (_tool_base_score(tool) * 0.2) + (_metric_support_bonus(tool, metrics) * 0.2))


def _safe_float(value: Any) -> float:
    try:
        if value is None or value == "":
            return 0.0
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def _best_candidate(candidates: List[str]) -> str:
    full_ec = [
        candidate
        for candidate in candidates
        if candidate not in {"not_an_enzyme", "enzyme_unspecified"} and "-" not in candidate
    ]
    if full_ec:
        return sorted(full_ec)[0]
    partial_ec = [
        candidate for candidate in candidates if candidate not in {"not_an_enzyme", "enzyme_unspecified"}
    ]
    if partial_ec:
        return sorted(partial_ec)[0]
    if "enzyme_unspecified" in candidates:
        return "enzyme_unspecified"
    return "not_an_enzyme"


def _call_type(call: str) -> str:
    if call == "not_an_enzyme":
        return "not_an_enzyme"
    if call == "enzyme_unspecified":
        return "enzyme_unspecified"
    if "-" in call:
        return "partial_ec"
    return "full_ec"


def _is_partial_call(call: str) -> bool:
    return call not in {"not_an_enzyme", "enzyme_unspecified"} and "-" in call


def _looks_like_full_ec(call: str) -> bool:
    parts = str(call).strip().split(".")
    return len(parts) == 4 and all(part.isdigit() for part in parts)


def _classify_tool_verdict(summary: Dict[str, Any], selected_call: str) -> str:
    tool_top_call = summary.get("top_call", "no_signal")
    prediction_type = summary.get("top_prediction_type", "no_signal")
    if tool_top_call == "no_signal":
        return "insufficient"
    if tool_top_call == selected_call or selected_call in summary.get("top_ec_terms", []):
        if _is_partial_call(selected_call):
            return "generic"
        return "supportive"
    if _is_partial_support(tool_top_call, selected_call) or any(
        _is_partial_support(candidate, selected_call)
        for candidate in summary.get("top_ec_terms", [])
    ):
        return "generic"
    if selected_call == "enzyme_unspecified":
        if prediction_type in {"full_ec", "partial_ec"} or "activity" in tool_top_call.lower():
            return "generic"
        return "insufficient"
    if selected_call == "not_an_enzyme":
        if prediction_type in {"full_ec", "partial_ec"} or "activity" in tool_top_call.lower():
            return "conflicting"
        return "insufficient"
    if prediction_type in {"partial_ec", "go_term"} or "activity" in tool_top_call.lower():
        return "generic"
    return "conflicting"


def _tool_rationale(verdict: str, tool_top_call: str, selected_call: str) -> str:
    if verdict == "supportive":
        return f"The top signal {tool_top_call} is consistent with the final call {selected_call}."
    if verdict == "generic":
        return f"The tool only provides a broad signal ({tool_top_call}) rather than a decisive call."
    if verdict == "conflicting":
        return f"The tool points toward {tool_top_call}, which conflicts with the final call {selected_call}."
    return "This tool did not provide enough evidence for a meaningful verdict."


def _find_tool(tool_summaries: List[Dict[str, Any]], tool_name: str) -> Dict[str, Any] | None:
    for summary in tool_summaries:
        if summary["tool"] == tool_name:
            return summary
    return None


def _support_level(verdict: str) -> str:
    if verdict == "supportive":
        return "yes"
    if verdict == "generic":
        return "partial"
    return "no"


def _tool_analysis_summary(summary: Dict[str, Any], verdict: str, selected_call: str) -> str:
    excerpt = summary.get("evidence_excerpt") or _tool_evidence_line(summary)
    tool = summary.get("tool", "tool")
    if verdict == "supportive":
        return f"{tool} directly supports the final call {selected_call}. {excerpt}"
    if verdict == "generic":
        return f"{tool} provides only partial support for {selected_call}. {excerpt}"
    if verdict == "conflicting":
        return f"{tool} points away from the final call {selected_call}. {excerpt}"
    return f"{tool} does not provide enough evidence to weigh on {selected_call}."


def _tool_strengths(summary: Dict[str, Any], verdict: str) -> List[str]:
    strengths: List[str] = []
    metrics = summary.get("summary_metrics", {})
    if "pident" in metrics and "qcovs" in metrics:
        strengths.append("Provides sequence homology metrics for the top hit.")
    if "qtmscore" in metrics or "ttmscore" in metrics:
        strengths.append("Provides structural agreement metrics for the top hit.")
    if "probability" in metrics:
        strengths.append("Includes an explicit model confidence score for the top prediction.")
    if summary.get("top_ec_terms"):
        strengths.append("Offers EC-linked functional candidates.")
    elif summary.get("top_go_terms"):
        strengths.append("Provides GO-based functional context.")
    if verdict == "supportive" and not strengths:
        strengths.append("Top prediction is directionally aligned with the final call.")
    return strengths[:3]


def _tool_limitations(summary: Dict[str, Any], verdict: str) -> List[str]:
    limitations: List[str] = []
    top_call = summary.get("top_call", "no_signal")
    prediction_type = summary.get("top_prediction_type", "no_signal")
    if prediction_type in {"go_term", "partial_ec"} or "activity" in top_call.lower():
        limitations.append("Signal is broad and does not fully resolve a specific EC call.")
    if verdict == "conflicting":
        limitations.append("Top prediction conflicts with the selected final call.")
    if verdict == "insufficient":
        limitations.append("Top evidence is too weak or too sparse for adjudication.")
    if not summary.get("summary_metrics"):
        limitations.append("No strong ranking metrics were available for the top prediction.")
    return limitations[:3]


def _tool_reasoning(summary: Dict[str, Any], verdict: str, selected_call: str) -> str:
    excerpt = summary.get("evidence_excerpt") or _tool_evidence_line(summary)
    if verdict == "supportive":
        return f"{excerpt} This is aligned with the selected call {selected_call}."
    if verdict == "generic":
        return f"{excerpt} It supports enzyme-like activity, but it remains broader than {selected_call}."
    if verdict == "conflicting":
        return f"{excerpt} This differs from the selected call {selected_call}, so it is treated as conflicting evidence."
    return f"{excerpt} The signal is not specific enough to materially affect the final decision."


def _tool_evidence_line(summary: Dict[str, Any]) -> str:
    excerpt = summary.get("evidence_excerpt")
    if excerpt:
        return excerpt
    return f"{summary.get('tool', 'tool')} top call: {summary.get('top_call', 'no_signal')}."


def _confidence_reason(
    confidence: str,
    supportive_tools: List[str],
    conflicting_tools: List[str],
    selected_call: str,
) -> str:
    if confidence == "high":
        return (
            f"Confidence is high because multiple specific tools agree on {selected_call} without meaningful conflict."
        )
    if confidence == "medium":
        if conflicting_tools:
            return "Confidence is medium because the evidence is useful but still contains unresolved conflicts."
        if _is_partial_call(selected_call) or selected_call == "enzyme_unspecified":
            return "Confidence is medium because the evidence supports an enzyme-like role but not a fully specific annotation."
        return "Confidence is medium because the final call has support, but the evidence is not decisive across all tools."
    if supportive_tools:
        return "Confidence is low because only limited tool support is available for the selected call."
    return "Confidence is low because the evidence is sparse, broad, or internally inconsistent."


def _final_decision_summary(
    selected_call: str,
    status: str,
    confidence: str,
    *,
    biological_call_status: str = "",
) -> str:
    display_status = _biological_status_label(biological_call_status) if biological_call_status else status
    if selected_call == "not_an_enzyme":
        return f"Final decision: not an enzyme ({display_status}, {confidence} confidence)."
    return f"Final decision: {selected_call} ({display_status}, {confidence} confidence)."


def _curation_assessment(
    *,
    selected_call: str,
    status: str,
    confidence: str,
    tool_summaries: List[Dict[str, Any]],
    tool_verdicts: List[ToolVerdictRecord],
    literature_support_level: str,
    abstract_conflicts: List[str],
    abstract_gaps: List[str],
    document_evidence: List[DocumentEvidence],
    document_conflicts: List[str],
    document_gaps: List[str],
    evidence_gaps: List[str],
) -> Dict[str, Any]:
    blast_summary = _find_tool(tool_summaries, "blast")
    trembl_summary = _find_tool(tool_summaries, "trembl_blast")
    foldseek_summary = _find_tool(tool_summaries, "foldseek")
    reaction_summary = _find_tool(tool_summaries, "reaction_check")
    active_site_summary = _find_tool(tool_summaries, "active_site_check")
    domain_summary = _find_tool(tool_summaries, "domain_check")
    reaction_context_summary = _reaction_context_summary(reaction_summary) or _reaction_context_summary(active_site_summary)
    domain_evidence = _domain_evidence_from_summaries(tool_summaries, selected_call)
    domain_support = any(item.supports_final_call != "no" for item in domain_evidence) or bool(domain_summary)
    active_site_support = any(
        (item.active_site_motifs or item.catalytic_residue_hints)
        and item.supports_final_call in {"yes", "partial"}
        and item.evidence_type != "context_only"
        for item in domain_evidence
    )
    active_site_conflict = any(
        (item.active_site_motifs or item.catalytic_residue_hints)
        and item.supports_final_call == "no"
        for item in domain_evidence
    )
    exact_swissprot = _is_exact_swissprot_match(blast_summary, selected_call)
    swissprot_like = _is_swissprot_like_match(blast_summary, selected_call)
    trembl_like = _is_trembl_like_match(trembl_summary, selected_call)
    foldseek_support = _tool_supports_call(foldseek_summary, selected_call)
    active_site_followup_support = _tool_supports_call(active_site_summary, selected_call)
    reaction_followup_support = (
        _tool_supports_call(reaction_summary, selected_call)
        or active_site_followup_support
    )
    rerun_full_ec_support = _has_rerun_support(blast_summary, selected_call) or _has_rerun_support(
        foldseek_summary, selected_call
    )
    model_support = _has_model_agreement(tool_verdicts)
    model_specific_support = _has_model_specific_support(tool_verdicts, selected_call)
    has_conflicts = any(item.tool_verdict == "conflicting" for item in tool_verdicts)
    has_literature_conflict = bool(abstract_conflicts)
    has_document_conflict = bool(document_conflicts)
    document_supports = any(item.support_level == "supports" for item in document_evidence)
    document_broad = any(item.support_level == "broad_context" for item in document_evidence)
    is_specific_call = selected_call not in {"not_an_enzyme", "enzyme_unspecified"} and not _is_partial_call(selected_call)
    evidence_tier = _evidence_tier(
        selected_call=selected_call,
        exact_swissprot=exact_swissprot,
        swissprot_like=swissprot_like,
        trembl_like=trembl_like,
        foldseek_support=foldseek_support,
        model_specific_support=model_specific_support,
        model_support=model_support,
    )
    reaction_check_status, reaction_check_reason = _reaction_level_check(
        selected_call=selected_call,
        evidence_tier=evidence_tier,
        exact_swissprot=exact_swissprot,
        swissprot_like=swissprot_like,
        foldseek_support=foldseek_support,
        reaction_followup_support=reaction_followup_support,
        reaction_context_summary=reaction_context_summary,
        document_supports=document_supports,
        literature_support_level=literature_support_level,
    )

    if exact_swissprot:
        route = "exact_swissprot"
    elif swissprot_like:
        route = "swissprot_similarity"
    elif trembl_like:
        route = "trembl_like_similarity"
    elif model_support:
        route = "trembl_like_similarity"
    else:
        route = "weak_or_no_match"

    passed_checks: List[str] = []
    failed_checks: List[str] = []
    not_evaluated_checks: List[str] = [
        "Functional domain comparison against Pfam/PROSITE/SMART was not run in V1.",
        "Variant effect prediction with VESM/SPURS was not run in V1.",
        "Active-site and substrate prediction were not run in V1.",
        "Co-expression analysis was not run in V1.",
    ]

    if exact_swissprot:
        passed_checks.append("Swiss-Prot exact-match check: BLAST has 100% identity and 100% coverage for the selected call.")
    elif swissprot_like:
        passed_checks.append("Swiss-Prot similarity check: BLAST supports the selected call with at least 60% identity/similarity.")
    else:
        failed_checks.append("Swiss-Prot similarity check did not provide a >=60% selected-call match.")
    if trembl_like:
        passed_checks.append("TrEMBL expansion check: TrEMBL BLAST found EC/GO/Rhea-mapped support for the selected call.")

    if foldseek_support:
        passed_checks.append("Structure check: Foldseek supports the selected call.")
    elif foldseek_summary:
        failed_checks.append("Structure check did not support the selected call.")
    else:
        not_evaluated_checks.append("Foldseek structural support was not available for this protein.")

    if model_support:
        passed_checks.append("ML agreement check: at least one selected ML/PLM tool supports or partially supports the selected call.")
    else:
        failed_checks.append("ML agreement check did not provide support beyond homology/structure evidence.")

    if domain_support:
        passed_checks.append(
            "Domain/motif check: Pfam/InterPro/PROSITE or local domain evidence was captured for this protein."
        )
    elif is_specific_call:
        not_evaluated_checks.append(
            "Domain/motif check: no Pfam/InterPro/PROSITE evidence was available; this remains a propagation risk for non-exact matches."
        )
    if active_site_support:
        passed_checks.append(
            "Active-site conservation check: motif or catalytic-residue hints were captured in local evidence."
        )
    elif active_site_conflict:
        failed_checks.append(
            "Active-site conservation check failed: curated active/binding-site residues were mismatched, unmapped, or outside the supporting alignment."
        )
        evidence_gaps.append(
            "Active-site conservation does not currently support sealing this specific EC call."
        )
    elif is_specific_call:
        not_evaluated_checks.append(
            "Active-site conservation check was not evaluated; motif/residue conservation should be checked before broad propagation."
        )
    if active_site_support or active_site_conflict:
        not_evaluated_checks = [
            item
            for item in not_evaluated_checks
            if "Active-site and substrate prediction" not in item
        ]

    if not has_literature_conflict:
        if literature_support_level == "abstract-backed":
            passed_checks.append("Literature check: retrieved abstracts do not conflict with the selected call.")
        else:
            passed_checks.append("Literature conflict check: no direct conflict was detected in available evidence.")
    else:
        failed_checks.extend(abstract_conflicts)
    if literature_support_level != "abstract-backed":
        not_evaluated_checks.append("Literature agreement was weak because no abstract-backed evidence was retrieved.")

    if has_document_conflict:
        failed_checks.extend(document_conflicts)
    elif document_supports:
        passed_checks.append("Document conclusion check: retrieved document snippets support the selected candidate.")
    elif document_broad:
        if is_specific_call:
            passed_checks.append("Document conclusion check: snippets provide broad family/function context and do not conflict with the selected call.")
        else:
            failed_checks.append("Document conclusion check: snippets provide only broad family/function context.")
    elif document_evidence:
        failed_checks.append("Document conclusion check: retrieved snippets were not specific enough to support the selected candidate.")
    else:
        not_evaluated_checks.append("Document conclusion check was not triggered or did not retrieve usable snippets.")

    if _is_partial_call(selected_call):
        failed_checks.append("Full EC resolution check failed: selected call is partial or broad.")
    if selected_call == "enzyme_unspecified":
        failed_checks.append("Specific function check failed: catalytic evidence does not resolve to an EC call.")
    if is_specific_call and reaction_check_status == "supported":
        passed_checks.append(f"Reaction-level support check: {reaction_check_reason}")
    elif is_specific_call:
        failed_checks.append(f"Reaction-level support check failed: {reaction_check_reason}")
        evidence_gaps.append(
            "Full EC requires reaction-level confirmation: substrate/cofactor/domain/active-site evidence is missing."
        )
    if rerun_full_ec_support and is_specific_call:
        not_evaluated_checks.append(
            "Rerun-supported full EC still needs domain/active-site/substrate verification before biological handoff."
        )
        if not exact_swissprot:
            evidence_gaps.append(
                "Rerun found a specific EC candidate, but active-site or substrate-level conservation has not been checked."
            )
    if has_conflicts:
        failed_checks.append("Conflict check failed: at least one selected tool points away from the final call.")
    for gap in abstract_gaps:
        lowered_gap = gap.lower()
        if "no abstract-backed" in lowered_gap or "snippet-level" in lowered_gap:
            not_evaluated_checks.append(gap)
        else:
            failed_checks.append(gap)
    for gap in document_gaps:
        lowered_gap = gap.lower()
        if "no document conclusion" in lowered_gap:
            not_evaluated_checks.append(gap)
        elif document_broad and is_specific_call and "directly support" in lowered_gap:
            not_evaluated_checks.append(gap)
        else:
            failed_checks.append(gap)

    if (
        is_specific_call
        and evidence_tier in {"curated_homology", "homology_structure"}
        and reaction_check_status == "supported"
        and not has_literature_conflict
        and not has_document_conflict
        and not active_site_conflict
    ):
        decision = "SEAL"
        reason = "Specific function can be sealed because strong homology/structure evidence supports it and no literature conflict was detected."
    elif (has_literature_conflict or has_document_conflict) and has_conflicts and not (exact_swissprot or foldseek_support):
        decision = "REJECT"
        reason = "Selected annotation is rejected because external evidence and selected tool evidence both conflict with it."
    else:
        decision = "REVIEW"
        if evidence_tier == "model_only" and is_specific_call:
            reason = "Specific full EC is treated as a candidate proposal because support comes from ML/PLM evidence without reaction-level confirmation."
        else:
            reason = "Annotation needs curator review because evidence is partial, broad, conflicting, or missing one or more curation checks."

    biological_call_status = _biological_call_status(
        selected_call=selected_call,
        curation_decision=decision,
        evidence_tier=evidence_tier,
    )
    annotation_output_class = _annotation_output_class(
        selected_call=selected_call,
        selected_call_type=_call_type(selected_call),
        curation_decision=decision,
        biological_call_status=biological_call_status,
    )

    next_actions = _recommended_next_actions(
        decision=decision,
        selected_call=selected_call,
        route=route,
        has_conflicts=has_conflicts,
        literature_support_level=literature_support_level,
        evidence_gaps=evidence_gaps,
        evidence_tier=evidence_tier,
        reaction_check_status=reaction_check_status,
    )
    decision_path = _decision_path(
        selected_call=selected_call,
        decision=decision,
        route=route,
        exact_swissprot=exact_swissprot,
        swissprot_like=swissprot_like,
        trembl_like=trembl_like,
        foldseek_summary=foldseek_summary,
        foldseek_support=foldseek_support,
        model_support=model_support,
        literature_support_level=literature_support_level,
        has_literature_conflict=has_literature_conflict,
        document_evidence=document_evidence,
        has_document_conflict=has_document_conflict,
        is_specific_call=is_specific_call,
        evidence_tier=evidence_tier,
        reaction_check_status=reaction_check_status,
        reaction_check_reason=reaction_check_reason,
        biological_call_status=biological_call_status,
        domain_support=domain_support,
        active_site_support=active_site_support,
        active_site_conflict=active_site_conflict,
    )

    return {
        "curation_decision": decision,
        "curation_route": route,
        "curation_reason": reason,
        "biological_call_status": biological_call_status,
        "annotation_output_class": annotation_output_class,
        "evidence_tier": evidence_tier,
        "reaction_check_status": reaction_check_status,
        "reaction_check_reason": reaction_check_reason,
        "decision_path": _unique_strings(decision_path),
        "passed_checks": _unique_strings(passed_checks),
        "failed_checks": _unique_strings(failed_checks),
        "not_evaluated_checks": _unique_strings(not_evaluated_checks),
        "recommended_next_actions": _unique_strings(next_actions),
    }


def _is_exact_swissprot_match(summary: Dict[str, Any] | None, selected_call: str) -> bool:
    if not _tool_supports_call(summary, selected_call):
        return False
    metrics = summary.get("summary_metrics", {}) if summary else {}
    return float(metrics.get("pident", 0) or 0) >= 99.9 and float(metrics.get("qcovs", 0) or 0) >= 99.9


def _is_swissprot_like_match(summary: Dict[str, Any] | None, selected_call: str) -> bool:
    if not _tool_supports_call(summary, selected_call):
        return False
    metrics = summary.get("summary_metrics", {}) if summary else {}
    return float(metrics.get("pident", 0) or 0) >= 60


def _is_trembl_like_match(summary: Dict[str, Any] | None, selected_call: str) -> bool:
    if not _tool_supports_call(summary, selected_call):
        return False
    metrics = summary.get("summary_metrics", {}) if summary else {}
    return (
        float(metrics.get("pident", 0) or 0) >= 40
        and float(metrics.get("qcovs", 0) or 0) >= 50
    )


def _tool_supports_call(summary: Dict[str, Any] | None, selected_call: str) -> bool:
    if not summary or selected_call in {"not_an_enzyme", "enzyme_unspecified"}:
        return False
    matches_call = summary.get("top_call") == selected_call or selected_call in summary.get("top_ec_terms", [])
    if not matches_call:
        return False
    if summary.get("tool") == "active_site_check":
        for prediction in summary.get("predictions", []) or []:
            payload = prediction.get("reaction_evidence")
            support_types = payload.get("support_types", []) if isinstance(payload, dict) else []
            if "active_site_or_motif" in support_types and selected_call in {
                str(value) for value in _as_list(prediction.get("EC_ID"))
            }:
                return True
        return False
    if summary.get("tool") == "foldseek":
        metrics = summary.get("summary_metrics", {})
        return (
            float(metrics.get("bits", 0) or 0) >= 150
            and float(metrics.get("qtmscore", 0) or 0) >= 0.8
            and float(metrics.get("ttmscore", 0) or 0) >= 0.8
        )
    return True


def _has_rerun_support(summary: Dict[str, Any] | None, selected_call: str) -> bool:
    if not summary or selected_call in {"not_an_enzyme", "enzyme_unspecified"}:
        return False
    for prediction in summary.get("predictions", []) or []:
        source = str(prediction.get("followup_source") or "")
        if "rerun" not in source:
            continue
        ec_value = prediction.get("EC_ID")
        ec_values = ec_value if isinstance(ec_value, list) else ([ec_value] if ec_value else [])
        if selected_call in [str(value) for value in ec_values]:
            return True
    return False


def _has_model_agreement(tool_verdicts: List[ToolVerdictRecord]) -> bool:
    model_tools = {"clean", "deepgose", "proteinfer", "protrek"}
    return any(
        item.tool in model_tools and item.tool_verdict in {"supportive", "generic"}
        for item in tool_verdicts
    )


def _has_model_specific_support(
    tool_verdicts: List[ToolVerdictRecord], selected_call: str
) -> bool:
    model_tools = {"clean", "deepgose", "proteinfer", "protrek"}
    if selected_call in {"not_an_enzyme", "enzyme_unspecified"} or _is_partial_call(selected_call):
        return False
    return any(
        item.tool in model_tools
        and item.tool_verdict == "supportive"
        and item.tool_top_call == selected_call
        for item in tool_verdicts
    )


def _annotation_output_class(
    *,
    selected_call: str,
    selected_call_type: str,
    curation_decision: str,
    biological_call_status: str,
) -> str:
    if curation_decision == "REJECT" or biological_call_status == "rejected":
        return "rejected_candidate"
    if selected_call_type == "full_ec":
        return "sealed_ec" if curation_decision == "SEAL" else "candidate_ec"
    if selected_call_type in {"partial_ec", "enzyme_unspecified"}:
        return "family_level_function"
    return "no_reliable_enzyme_call"


def _evidence_tier(
    *,
    selected_call: str,
    exact_swissprot: bool,
    swissprot_like: bool,
    trembl_like: bool,
    foldseek_support: bool,
    model_specific_support: bool,
    model_support: bool,
) -> str:
    if selected_call == "not_an_enzyme":
        return "insufficient"
    if exact_swissprot:
        return "curated_homology"
    if selected_call not in {"enzyme_unspecified"} and not _is_partial_call(selected_call):
        if foldseek_support and (swissprot_like or trembl_like or model_specific_support):
            return "homology_structure"
        if swissprot_like and model_specific_support:
            return "homology_structure"
        if model_specific_support:
            return "model_only"
        if trembl_like:
            return "broad_signal"
    if _is_partial_call(selected_call) or selected_call == "enzyme_unspecified" or model_support:
        return "broad_signal"
    return "insufficient"


def _reaction_level_check(
    *,
    selected_call: str,
    evidence_tier: str,
    exact_swissprot: bool,
    swissprot_like: bool,
    foldseek_support: bool,
    reaction_followup_support: bool,
    reaction_context_summary: str,
    document_supports: bool,
    literature_support_level: str,
) -> tuple[str, str]:
    if selected_call in {"not_an_enzyme", "enzyme_unspecified"} or _is_partial_call(selected_call):
        return (
            "not_evaluated",
            "Reaction-level check applies only to specific full EC calls.",
        )
    if exact_swissprot:
        return (
            "supported",
            "a curated Swiss-Prot exact match transfers the specific full EC reaction context.",
        )
    if evidence_tier == "homology_structure" and swissprot_like and foldseek_support:
        return (
            "supported",
            "sequence homology and Foldseek structural evidence agree on the same specific EC.",
        )
    if reaction_followup_support:
        return (
            "supported",
            reaction_context_summary
            or "local EC/Rhea follow-up found reaction name/equation context for the selected full EC.",
        )
    if document_supports and literature_support_level == "abstract-backed" and foldseek_support:
        return (
            "supported",
            "document, abstract, and structural evidence jointly support the specific full EC.",
        )
    return (
        "not_evaluated",
        "Full EC requires reaction-level confirmation: substrate/cofactor/domain/active-site evidence is missing.",
    )


def _reaction_context_summary(summary: Dict[str, Any] | None) -> str:
    if not summary:
        return ""
    for prediction in summary.get("predictions", []) or []:
        payload = prediction.get("reaction_evidence")
        if isinstance(payload, dict) and payload.get("evidence_summary"):
            support = payload.get("support_types") or []
            suffix = f" Support types: {', '.join(str(item) for item in support)}." if support else ""
            return f"{payload['evidence_summary']}{suffix}"
        reaction_text = prediction.get("reaction_equation") or prediction.get("Rhea_description")
        if reaction_text:
            return str(reaction_text)
    return summary.get("evidence_excerpt", "")


def _biological_call_status(
    *, selected_call: str, curation_decision: str, evidence_tier: str
) -> str:
    if curation_decision == "SEAL":
        return "sealed"
    if curation_decision == "REJECT":
        return "rejected"
    if selected_call == "not_an_enzyme" and evidence_tier == "insufficient":
        return "no_call"
    return "candidate_proposed"


def _strict_status(
    *,
    selected_call: str,
    curation_decision: str,
    biological_call_status: str,
    confidence: str,
) -> str:
    if curation_decision == "SEAL":
        return "accepted"
    if selected_call == "not_an_enzyme" and biological_call_status == "no_call" and confidence == "high":
        return "accepted"
    return "uncertain"


def _biological_status_label(status: str) -> str:
    labels = {
        "sealed": "Sealed annotation",
        "candidate_proposed": "Candidate proposed",
        "no_call": "No-call",
        "rejected": "Rejected candidate",
    }
    return labels.get(status, status or "unknown")


def _recommended_next_actions(
    *,
    decision: str,
    selected_call: str,
    route: str,
    has_conflicts: bool,
    literature_support_level: str,
    evidence_gaps: List[str],
    evidence_tier: str,
    reaction_check_status: str,
) -> List[str]:
    if decision == "SEAL":
        return [
            "Seal the annotation with BLAST/Foldseek provenance attached.",
            "Attach literature provenance when abstract-backed evidence is available.",
            "Before downstream propagation, retain the reaction/domain/active-site check as an auditable gate; run a motif or active-site spot-check when the match is not exact.",
        ]
    if decision == "REJECT":
        return [
            "Do not propagate this annotation.",
            "Inspect conflicting tool and literature evidence before proposing an alternative function.",
            "Use the conflict summary as feedback to re-run targeted searches/tools for alternative candidates, then verify the updated outputs again.",
        ]

    actions = [
        "Feedback loop: feed the verifier's evidence gaps back into SYNAPS, re-run targeted tools/searches for the missing evidence, then re-run verification on the updated outputs.",
        "Run functional-domain comparison against Pfam/PROSITE/SMART before sealing.",
        "Use active-site and substrate prediction to refine broad enzyme evidence.",
    ]
    if evidence_tier == "model_only" or reaction_check_status != "supported":
        actions.insert(
            1,
            "Use missing reaction/domain/active-site evidence as feedback to re-run targeted tools, then verify again.",
        )
    if route in {"weak_or_no_match", "trembl_like_similarity"}:
        actions.append("Expand database search beyond Swiss-Prot to TrEMBL, UniPARC, and MGNify; include accession-to-GO/EC/Rhea mapping so hits become usable curation evidence.")
    if has_conflicts:
        actions.append("Manually inspect conflicting tool outputs and homology hits.")
    if literature_support_level != "abstract-backed":
        actions.append("Run a targeted literature search with refined protein family and domain queries.")
    if _is_partial_call(selected_call) or selected_call == "enzyme_unspecified":
        actions.append("Avoid propagating a full EC until domain or active-site evidence resolves specificity.")
    if evidence_gaps:
        actions.append("Review evidence gaps before using this call in downstream biological interpretation.")
    return actions


def _decision_path(
    *,
    selected_call: str,
    decision: str,
    route: str,
    exact_swissprot: bool,
    swissprot_like: bool,
    trembl_like: bool,
    foldseek_summary: Dict[str, Any] | None,
    foldseek_support: bool,
    model_support: bool,
    literature_support_level: str,
    has_literature_conflict: bool,
    document_evidence: List[DocumentEvidence],
    has_document_conflict: bool,
    is_specific_call: bool,
    evidence_tier: str,
    reaction_check_status: str,
    reaction_check_reason: str,
    biological_call_status: str,
    domain_support: bool = False,
    active_site_support: bool = False,
    active_site_conflict: bool = False,
) -> List[str]:
    path: List[str] = [
        "Input gate: normalize the selected SYNAPS tool outputs and build the candidate set before any curation decision."
    ]
    if exact_swissprot:
        path.append("Curated homology gate: Swiss-Prot exact match found, with 100% identity and coverage supporting the selected call.")
    elif swissprot_like:
        path.append("Curated homology gate: Swiss-Prot-like BLAST support is above the 60% similarity threshold for the selected call.")
    else:
        path.append("Curated homology gate: no qualifying Swiss-Prot match supports the selected call, so continue to secondary evidence.")

    if trembl_like:
        path.append("TrEMBL expansion gate: TrEMBL BLAST added accession-mapped GO/EC/Rhea evidence, treated as useful but unreviewed support.")

    if foldseek_support:
        path.append("Structure gate: Foldseek supports the same selected function, adding structural evidence.")
    elif foldseek_summary:
        path.append("Structure gate: Foldseek result is present but does not support the selected function.")
    else:
        path.append("Structure gate: Foldseek structural evidence is unavailable for this protein.")

    if model_support:
        path.append("Model evidence gate: ML/PLM tools provide supporting or broad enzyme evidence, treated as proposal evidence rather than direct curation proof.")
    else:
        path.append("Model evidence gate: ML/PLM tools do not add support beyond homology/structure evidence.")

    path.append(f"Evidence tier assigned: {evidence_tier}.")
    if evidence_tier == "model_only":
        path.append("Model-only gate: the specific full EC came from ML/PLM only, so it is treated as a candidate proposal.")

    if domain_support:
        path.append("Domain/motif gate: Pfam/InterPro/PROSITE or local domain evidence is available for this protein.")
    elif is_specific_call:
        path.append("Domain/motif gate: no domain-level evidence was available, so non-exact matches should not be propagated without review.")

    if active_site_support:
        path.append("Active-site gate: motif or catalytic-residue hints were captured in local evidence.")
    elif active_site_conflict:
        path.append("Active-site gate: curated active/binding-site residues do not currently match, map cleanly, or fall inside the supporting alignment.")
    elif is_specific_call:
        path.append("Active-site gate: active-site conservation was not evaluated in this V1 run.")

    if has_literature_conflict:
        path.append("External knowledge gate: abstract literature conflicts with the selected call.")
    elif literature_support_level == "abstract-backed":
        path.append("External knowledge gate: abstract literature is available and does not conflict with the selected call.")
    else:
        path.append("External knowledge gate: no abstract-backed literature support was retrieved.")

    if has_document_conflict:
        path.append("External document gate: public/curated document snippets conflict with the selected call.")
    elif any(item.support_level == "supports" for item in document_evidence):
        path.append("External document gate: public/curated document snippets directly support the selected call.")
    elif any(item.support_level == "broad_context" for item in document_evidence):
        path.append("External document gate: public/curated document snippets provide broad context only, not full specificity.")
    elif document_evidence:
        path.append("External document gate: snippets were retrieved but are insufficient for function confirmation.")
    else:
        path.append("External document gate: no usable document conclusion snippets were retrieved.")

    if not is_specific_call:
        path.append("Specificity gate: selected call is broad/partial, so it cannot be sealed as a full EC.")
    elif reaction_check_status == "supported":
        path.append(f"Reaction-level gate: passed because {reaction_check_reason}")
    else:
        path.append(f"Reaction-level gate: support missing because {reaction_check_reason}")

    path.append(f"Route selected: {route}.")
    if biological_call_status == "candidate_proposed":
        path.append("Therefore the candidate remains REVIEW rather than a sealed annotation.")
    elif biological_call_status == "sealed":
        path.append("Therefore this can be shown as a sealed annotation.")
    elif biological_call_status == "rejected":
        path.append("Therefore this candidate is rejected rather than propagated.")
    path.append(f"Final curation decision: {decision} for {selected_call}.")
    return path


def _is_partial_support(tool_call: str, selected_call: str) -> bool:
    if selected_call in {"not_an_enzyme", "enzyme_unspecified"}:
        return False
    if "-" not in tool_call:
        return False
    tool_parts = tool_call.split(".")
    selected_parts = selected_call.split(".")
    for tool_part, selected_part in zip(tool_parts, selected_parts):
        if tool_part == "-":
            continue
        if tool_part != selected_part:
            return False
    return True


def _unique_strings(values: List[str]) -> List[str]:
    seen = set()
    unique: List[str] = []
    for value in values:
        if not value or value in seen:
            continue
        seen.add(value)
        unique.append(value)
    return unique
