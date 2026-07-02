from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from . import config
from .schemas import DocumentEvidence, LiteratureBundle, ProteinPacket, VerificationResult


def get_cached_literature(packet: ProteinPacket) -> LiteratureBundle | None:
    if not config.ENABLE_RETRIEVAL_CACHE:
        return None
    path = _cache_path("literature", _packet_key(packet))
    if not path.exists():
        shared_path = _cache_path("literature_shared", _shared_evidence_key(packet))
        if not shared_path.exists():
            return None
        return LiteratureBundle.model_validate(json.loads(shared_path.read_text()))
    return LiteratureBundle.model_validate(json.loads(path.read_text()))


def set_cached_literature(packet: ProteinPacket, bundle: LiteratureBundle) -> None:
    if not config.ENABLE_RETRIEVAL_CACHE:
        return
    path = _cache_path("literature", _packet_key(packet))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(bundle.model_dump(), indent=2, ensure_ascii=False))
    shared_path = _cache_path("literature_shared", _shared_evidence_key(packet))
    shared_path.parent.mkdir(parents=True, exist_ok=True)
    shared_path.write_text(json.dumps(bundle.model_dump(), indent=2, ensure_ascii=False))


def get_cached_documents(
    packet: ProteinPacket, preliminary_result: VerificationResult
) -> list[DocumentEvidence] | None:
    if not config.ENABLE_RETRIEVAL_CACHE:
        return None
    path = _cache_path("documents", _document_key(packet, preliminary_result))
    if not path.exists():
        shared_path = _cache_path(
            "documents_shared", _shared_document_key(packet, preliminary_result)
        )
        if not shared_path.exists():
            return None
        return [DocumentEvidence.model_validate(item) for item in json.loads(shared_path.read_text())]
    return [DocumentEvidence.model_validate(item) for item in json.loads(path.read_text())]


def set_cached_documents(
    packet: ProteinPacket,
    preliminary_result: VerificationResult,
    evidence: list[DocumentEvidence],
) -> None:
    if not config.ENABLE_RETRIEVAL_CACHE:
        return
    path = _cache_path("documents", _document_key(packet, preliminary_result))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps([item.model_dump() for item in evidence], indent=2, ensure_ascii=False)
    )
    shared_path = _cache_path(
        "documents_shared", _shared_document_key(packet, preliminary_result)
    )
    shared_path.parent.mkdir(parents=True, exist_ok=True)
    shared_path.write_text(
        json.dumps([item.model_dump() for item in evidence], indent=2, ensure_ascii=False)
    )


def _cache_path(namespace: str, key: str) -> Path:
    return config.CACHE_ROOT / namespace / f"{key}.json"


def _packet_key(packet: ProteinPacket) -> str:
    return _hash_payload(
        {
            "protein_id": packet.protein_id,
            "species": packet.species,
            "description": packet.description,
            "protein_length": packet.protein_length,
            "candidate_calls": packet.candidate_calls,
            "tool_summaries": _compact_tool_summaries(packet),
        }
    )


def _document_key(packet: ProteinPacket, preliminary_result: VerificationResult) -> str:
    return _hash_payload(
        {
            "packet": _packet_key(packet),
            "final_call": preliminary_result.final_call,
            "curation_decision": preliminary_result.curation_decision,
            "confidence": preliminary_result.confidence,
            "candidate_calls": preliminary_result.candidate_calls,
        }
    )


def _shared_evidence_key(packet: ProteinPacket) -> str:
    signature = _evidence_signature(packet)
    if not any(signature.values()):
        return _packet_key(packet)
    return _hash_payload(
        {
            "species": packet.species,
            "signature": signature,
        }
    )


def _shared_document_key(
    packet: ProteinPacket, preliminary_result: VerificationResult
) -> str:
    signature = _evidence_signature(packet)
    if not any(signature.values()):
        return _document_key(packet, preliminary_result)
    return _hash_payload(
        {
            "signature": signature,
            "final_call": preliminary_result.final_call,
            "curation_decision": preliminary_result.curation_decision,
        }
    )


def _evidence_signature(packet: ProteinPacket) -> dict[str, list[str]]:
    accessions: list[str] = []
    ecs: list[str] = []
    domains: list[str] = []
    for summary in packet.tool_summaries:
        ecs.extend(str(item) for item in summary.get("top_ec_terms", []) or [])
        domains.extend(str(item) for item in summary.get("top_pfam_terms", []) or [])
        for prediction in summary.get("predictions", []) or []:
            for key in ("uniprot_acc", "accession", "target", "sseqid"):
                value = prediction.get(key)
                if value:
                    accessions.append(str(value))
            ec_value = prediction.get("EC_ID")
            ecs.extend(str(item) for item in (ec_value if isinstance(ec_value, list) else [ec_value] if ec_value else []))
            for key in ("pfam_prediction", "interpro_id", "prosite_id"):
                value = prediction.get(key)
                if value:
                    domains.append(str(value))
    return {
        "accessions": sorted(set(accessions))[:8],
        "ecs": sorted(set(ecs))[:8],
        "domains": sorted(set(domains))[:8],
    }


def _compact_tool_summaries(packet: ProteinPacket) -> list[dict[str, Any]]:
    values: list[dict[str, Any]] = []
    for summary in packet.tool_summaries:
        values.append(
            {
                "tool": summary.get("tool"),
                "top_call": summary.get("top_call"),
                "summary_metrics": summary.get("summary_metrics"),
                "top_go_terms": summary.get("top_go_terms"),
                "top_ec_terms": summary.get("top_ec_terms"),
                "top_pfam_terms": summary.get("top_pfam_terms"),
            }
        )
    return values


def _hash_payload(payload: Any) -> str:
    text = json.dumps(payload, sort_keys=True, default=str, ensure_ascii=False)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:24]
