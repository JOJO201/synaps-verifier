from __future__ import annotations

import csv
import hashlib
import json
import re
import urllib.error
import urllib.parse
import urllib.request
from io import StringIO
from pathlib import Path
from typing import Any, Iterable, Mapping, NamedTuple

from . import config
from .schemas import FollowUpAction, FollowUpEvidence, ProteinPacket, VerificationResult


class ExternalApiResult(NamedTuple):
    action: FollowUpAction
    evidence: list[FollowUpEvidence]
    predictions: list[dict[str, Any]]


UNIPROT_ENTRY_URL = "https://rest.uniprot.org/uniprotkb/{accession}.json"
RHEA_QUERY_URL = "https://www.rhea-db.org/rhea/"
INTERPRO_PROTEIN_ENTRY_URL = "https://www.ebi.ac.uk/interpro/api/entry/InterPro/protein/UniProt/{accession}/"
SCANPROSITE_URL = "https://prosite.expasy.org/cgi-bin/prosite/scanprosite/PSScan.cgi"
QUICKGO_TERM_URL = "https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/{go_id}"
KEGG_ENZYME_URL = "https://rest.kegg.jp/get/ec:{ec_id}"

ACCESSION_RE = re.compile(r"(?:sp|tr)\|([A-Z0-9]{6,10})\||\b([A-Z][A-Z0-9]{5,9})\b")
FULL_EC_RE = re.compile(r"^\d+\.\d+\.\d+\.\d+$")
GO_RE = re.compile(r"GO:\d{7}")


def run_uniprot_feature_api_check(
    *,
    packet: ProteinPacket,
    result: VerificationResult,
    output_dir: Path,
    max_accessions: int = 3,
) -> ExternalApiResult:
    trigger = "Use UniProt REST to retrieve curated hit features, EC/Rhea mappings, and active/binding-site annotations."
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "uniprot_feature_api.json"
    accessions = _top_accessions(packet, max_items=max_accessions)
    if not accessions:
        action = _api_action(
            "uniprot_feature_api_check",
            "unavailable",
            trigger,
            "No UniProt accession was available in selected tool outputs.",
            metadata_path,
            next_tool="Keep UniProt accessions in BLAST/Foldseek/ProTrek outputs, then re-run verification.",
        )
        _write_metadata(metadata_path, action=action)
        return ExternalApiResult(action, [], [])

    entries: list[dict[str, Any]] = []
    for accession in accessions:
        entry = _fetch_uniprot_entry(accession)
        if entry:
            entries.append(entry)

    if not entries:
        action = _api_action(
            "uniprot_feature_api_check",
            "unavailable",
            trigger,
            "UniProt API returned no usable entries for the selected hit accessions.",
            metadata_path,
            input_source=", ".join(accessions),
            next_tool="Re-run BLAST/Foldseek against UniProt accessions or inspect the hit pages manually.",
        )
        _write_metadata(metadata_path, action=action, accessions=accessions)
        return ExternalApiResult(action, [], [])

    predictions: list[dict[str, Any]] = []
    evidence: list[FollowUpEvidence] = []
    final_call = result.final_call if _looks_like_full_ec(result.final_call) else _first_full_ec(packet.candidate_calls)
    for entry in entries:
        parsed = _parse_uniprot_entry(entry, final_call)
        accession = parsed["accession"]
        if parsed["ec_terms"] or parsed["rhea_ids"]:
            prediction = {
                "tool": "uniprot_api",
                "uniprot_acc": accession,
                "EC_ID": parsed["ec_terms"][:1] or ([final_call] if final_call else []),
                "EC_description": parsed["protein_name"],
                "Rhea_ID": parsed["rhea_ids"],
                "GO_term": parsed["go_terms"],
                "reaction_evidence": parsed["reaction_evidence"],
                "followup_source": "uniprot_feature_api",
            }
            predictions.append(prediction)
            evidence.append(
                FollowUpEvidence(
                    source="UniProt REST API",
                    evidence_type="reaction_level",
                    candidate_call=final_call or "",
                    evidence_added=True,
                    summary=parsed["reaction_evidence"]["evidence_summary"],
                    hit_id=accession,
                    hit_title=parsed["protein_name"],
                    ec_terms=parsed["ec_terms"],
                    go_terms=parsed["go_terms"],
                    rhea_ids=parsed["rhea_ids"],
                )
            )
        for domain_payload in parsed["domain_evidence"]:
            predictions.append(
                {
                    "tool": "uniprot_api",
                    "uniprot_acc": accession,
                    "domain_evidence": domain_payload,
                    "followup_source": "uniprot_feature_api",
                }
            )
            evidence.append(
                FollowUpEvidence(
                    source="UniProt REST API",
                    evidence_type="domain_signal",
                    candidate_call=final_call or "",
                    evidence_added=True,
                    summary=domain_payload["evidence_summary"],
                    hit_id=accession,
                    hit_title=parsed["protein_name"],
                )
            )

    if not predictions:
        action = _api_action(
            "uniprot_feature_api_check",
            "skipped",
            trigger,
            "UniProt entries were retrieved but did not add EC/Rhea/domain evidence.",
            metadata_path,
            input_source=", ".join(accessions),
            next_tool="Use InterPro/ScanProsite or active-site predictors for additional curation evidence.",
        )
        _write_metadata(metadata_path, action=action, accessions=accessions, entries=entries)
        return ExternalApiResult(action, [], [])

    action = FollowUpAction(
        action_type="uniprot_feature_api_check",
        status="succeeded",
        trigger=trigger,
        input_source=", ".join(accessions),
        evidence_added=True,
        summary=f"Added UniProt API evidence from {len(entries)} hit accession(s).",
        next_tool_if_unresolved="If still REVIEW, compare conserved active/binding-site residues or run substrate/reaction predictors.",
        output_files=[str(metadata_path)],
        new_hits_count=len(entries),
        top_hit_summary=evidence[0].summary if evidence else "",
    )
    _write_metadata(metadata_path, action=action, accessions=accessions, parsed=[_parse_uniprot_entry(entry, final_call) for entry in entries])
    return ExternalApiResult(action, evidence[:8], predictions[:12])


def run_rhea_reaction_api_check(
    *,
    packet: ProteinPacket,
    result: VerificationResult,
    output_dir: Path,
) -> ExternalApiResult:
    trigger = "Use Rhea REST to retrieve reaction equation, ChEBI participants, GO, and PubMed evidence for a full EC candidate."
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "rhea_reaction_api.json"
    candidate = _first_full_ec([result.final_call, *packet.candidate_calls])
    if not candidate:
        action = _api_action(
            "rhea_reaction_api_check",
            "skipped",
            trigger,
            "No full EC candidate was available for Rhea lookup.",
            metadata_path,
            next_tool="Resolve a full EC candidate before querying reaction databases.",
        )
        _write_metadata(metadata_path, action=action)
        return ExternalApiResult(action, [], [])

    entries = _fetch_rhea_by_ec(candidate)
    if not entries:
        action = _api_action(
            "rhea_reaction_api_check",
            "unavailable",
            trigger,
            f"Rhea API returned no reaction entry for EC {candidate}.",
            metadata_path,
            input_source=f"ec:{candidate}",
            next_tool="Check BRENDA/KEGG or experimental literature for reaction-level support.",
        )
        _write_metadata(metadata_path, action=action, candidate=candidate)
        return ExternalApiResult(action, [], [])

    top = entries[0]
    rhea_ids = [str(item) for item in _as_list(top.get("rhea_id"))]
    equation = str(top.get("equation") or "")
    chebi_names = _split_semicolon(top.get("chebi") or "")
    substrates, cofactors = _reaction_participants(equation, chebi_names)
    go_terms = [item.split()[0] for item in _split_semicolon(top.get("go") or "") if item.startswith("GO:")]
    ec_name = _ec_name_from_packet(packet, candidate) or str(top.get("ec") or candidate)
    support_types = ["reaction_equation"]
    if rhea_ids:
        support_types.append("rhea_mapping")
    if substrates or cofactors:
        support_types.append("substrate_cofactor_context")
    reaction_payload = {
        "ec_id": candidate,
        "ec_name": ec_name,
        "rhea_ids": rhea_ids,
        "reaction_equations": [equation] if equation else [],
        "go_terms": go_terms,
        "go_names": [item for item in _split_semicolon(top.get("go") or "") if item],
        "substrates": substrates,
        "cofactors": cofactors,
        "catalytic_residue_hints": [],
        "active_site_motifs": [],
        "support_types": support_types,
        "evidence_source": "Rhea REST API",
        "evidence_summary": _reaction_summary(candidate, ec_name, equation, rhea_ids, substrates, cofactors),
    }
    prediction = {
        "tool": "rhea_api",
        "EC_ID": candidate,
        "EC_description": ec_name,
        "Rhea_ID": rhea_ids,
        "Rhea_description": equation,
        "GO_term": go_terms,
        "reaction_equation": equation,
        "substrates": substrates,
        "cofactors": cofactors,
        "reaction_evidence": reaction_payload,
        "followup_source": "rhea_reaction_api",
    }
    evidence = FollowUpEvidence(
        source="Rhea REST API",
        evidence_type="reaction_level",
        candidate_call=candidate,
        evidence_added=True,
        summary=reaction_payload["evidence_summary"],
        metrics={
            "query": f"ec:{candidate}",
            "rhea_ids": rhea_ids,
            "reaction_equation": equation,
            "chebi": chebi_names,
            "go_terms": go_terms,
            "pubmed": _split_semicolon(top.get("pubmed") or ""),
        },
        ec_terms=[candidate],
        go_terms=go_terms,
        rhea_ids=rhea_ids,
    )
    action = FollowUpAction(
        action_type="rhea_reaction_api_check",
        status="succeeded",
        trigger=trigger,
        input_source=f"ec:{candidate}",
        evidence_added=True,
        summary=f"Added Rhea reaction evidence for {candidate}.",
        next_tool_if_unresolved="If still REVIEW, validate active-site residues and substrate/cofactor compatibility.",
        output_files=[str(metadata_path)],
        new_hits_count=len(entries),
        top_hit_summary=reaction_payload["evidence_summary"],
    )
    _write_metadata(metadata_path, action=action, candidate=candidate, entries=entries)
    return ExternalApiResult(action, [evidence], [prediction])


def run_quickgo_api_lookup(
    *,
    packet: ProteinPacket,
    result: VerificationResult,
    output_dir: Path,
    max_terms: int = 5,
) -> ExternalApiResult:
    trigger = "Use QuickGO REST to retrieve GO definitions and EC/Rhea cross-references for candidate molecular-function terms."
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "quickgo_api.json"
    go_terms = _go_terms(packet)[:max_terms]
    if not go_terms:
        action = _api_action(
            "quickgo_api_lookup",
            "skipped",
            trigger,
            "No GO term was available for QuickGO lookup.",
            metadata_path,
        )
        _write_metadata(metadata_path, action=action)
        return ExternalApiResult(action, [], [])

    records = [_fetch_quickgo_term(go_id) for go_id in go_terms]
    records = [record for record in records if record]
    if not records:
        action = _api_action(
            "quickgo_api_lookup",
            "unavailable",
            trigger,
            "QuickGO returned no usable GO term records.",
            metadata_path,
            input_source=", ".join(go_terms),
        )
        _write_metadata(metadata_path, action=action, go_terms=go_terms)
        return ExternalApiResult(action, [], [])

    candidate = _first_full_ec([result.final_call, *packet.candidate_calls])
    predictions: list[dict[str, Any]] = []
    evidence: list[FollowUpEvidence] = []
    for record in records:
        xrefs = record.get("definition", {}).get("xrefs", []) or []
        ec_terms = [str(x.get("dbId")) for x in xrefs if x.get("dbCode") == "EC" and x.get("dbId")]
        rhea_ids = [str(x.get("dbId")) for x in xrefs if x.get("dbCode") == "RHEA" and x.get("dbId")]
        if not ec_terms and not rhea_ids:
            continue
        go_id = str(record.get("id") or "")
        name = str(record.get("name") or "")
        definition = str((record.get("definition") or {}).get("text") or "")
        prediction = {
            "tool": "quickgo_api",
            "GO_term": go_id,
            "GO_name": name,
            "GO_description": definition,
            "EC_ID": ec_terms,
            "Rhea_ID": rhea_ids,
            "followup_source": "quickgo_api",
        }
        if candidate and candidate in ec_terms:
            prediction["reaction_evidence"] = {
                "ec_id": candidate,
                "ec_name": name,
                "rhea_ids": rhea_ids,
                "reaction_equations": [definition] if definition else [],
                "go_terms": [go_id],
                "go_names": [name],
                "substrates": [],
                "cofactors": [],
                "catalytic_residue_hints": [],
                "active_site_motifs": [],
                "support_types": ["reaction_equation", "rhea_mapping"] if rhea_ids else ["reaction_equation"],
                "evidence_source": "QuickGO REST API",
                "evidence_summary": f"{go_id} {name}: {definition}",
            }
        predictions.append(prediction)
        evidence.append(
            FollowUpEvidence(
                source="QuickGO REST API",
                evidence_type="reaction_level",
                candidate_call=candidate or "",
                evidence_added=True,
                summary=f"{go_id} {name}: {definition}",
                ec_terms=ec_terms,
                go_terms=[go_id],
                rhea_ids=rhea_ids,
            )
        )

    if not predictions:
        action = _api_action(
            "quickgo_api_lookup",
            "skipped",
            trigger,
            "QuickGO records did not add EC/Rhea cross-reference evidence.",
            metadata_path,
            input_source=", ".join(go_terms),
        )
        _write_metadata(metadata_path, action=action, records=records)
        return ExternalApiResult(action, [], [])

    action = FollowUpAction(
        action_type="quickgo_api_lookup",
        status="succeeded",
        trigger=trigger,
        input_source=", ".join(go_terms),
        evidence_added=True,
        summary=f"Added QuickGO cross-reference evidence from {len(predictions)} term(s).",
        output_files=[str(metadata_path)],
        new_hits_count=len(predictions),
        top_hit_summary=evidence[0].summary if evidence else "",
    )
    _write_metadata(metadata_path, action=action, records=records)
    return ExternalApiResult(action, evidence[:6], predictions[:8])


def run_kegg_api_lookup(
    *,
    packet: ProteinPacket,
    result: VerificationResult,
    output_dir: Path,
) -> ExternalApiResult:
    trigger = "Use KEGG REST to retrieve enzyme names, substrate/product context, pathways, and KO mappings for a full EC candidate."
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "kegg_api.json"
    candidate = _first_full_ec([result.final_call, *packet.candidate_calls])
    if not candidate:
        action = _api_action(
            "kegg_api_lookup",
            "skipped",
            trigger,
            "No full EC candidate was available for KEGG lookup.",
            metadata_path,
        )
        _write_metadata(metadata_path, action=action)
        return ExternalApiResult(action, [], [])
    text = _fetch_kegg_ec(candidate)
    parsed = _parse_kegg_enzyme(text)
    if not parsed:
        action = _api_action(
            "kegg_api_lookup",
            "unavailable",
            trigger,
            f"KEGG returned no enzyme entry for EC {candidate}.",
            metadata_path,
            input_source=f"ec:{candidate}",
        )
        _write_metadata(metadata_path, action=action, candidate=candidate)
        return ExternalApiResult(action, [], [])

    reaction_text = parsed.get("reaction", "")
    substrates = parsed.get("substrates", [])
    cofactors = [value for value in parsed.get("substrates", []) if _is_cofactor(value)]
    ec_name = parsed.get("name") or _ec_name_from_packet(packet, candidate)
    support_types = ["context_only"]
    if reaction_text:
        support_types = ["reaction_equation"]
    if substrates or cofactors:
        support_types.append("substrate_cofactor_context")
    reaction_payload = {
        "ec_id": candidate,
        "ec_name": ec_name,
        "rhea_ids": [],
        "reaction_equations": [reaction_text] if reaction_text else [],
        "go_terms": [],
        "go_names": [],
        "substrates": substrates,
        "cofactors": cofactors,
        "catalytic_residue_hints": [],
        "active_site_motifs": [],
        "support_types": support_types,
        "evidence_source": "KEGG REST API",
        "evidence_summary": _reaction_summary(candidate, ec_name, reaction_text, [], substrates, cofactors),
    }
    prediction = {
        "tool": "kegg_api",
        "EC_ID": candidate,
        "EC_description": ec_name,
        "reaction_equation": reaction_text,
        "substrates": substrates,
        "cofactors": cofactors,
        "reaction_evidence": reaction_payload,
        "followup_source": "kegg_api",
    }
    evidence = FollowUpEvidence(
        source="KEGG REST API",
        evidence_type="reaction_level",
        candidate_call=candidate,
        evidence_added=True,
        summary=reaction_payload["evidence_summary"],
        metrics={
            "pathways": parsed.get("pathways", []),
            "orthology": parsed.get("orthology", []),
            "substrates": substrates,
            "products": parsed.get("products", []),
        },
        ec_terms=[candidate],
    )
    action = FollowUpAction(
        action_type="kegg_api_lookup",
        status="succeeded",
        trigger=trigger,
        input_source=f"ec:{candidate}",
        evidence_added=True,
        summary=f"Added KEGG enzyme context for {candidate}.",
        next_tool_if_unresolved="If still REVIEW, validate active-site residues or reaction specificity.",
        output_files=[str(metadata_path)],
        new_hits_count=1,
        top_hit_summary=reaction_payload["evidence_summary"],
    )
    _write_metadata(metadata_path, action=action, candidate=candidate, parsed=parsed)
    return ExternalApiResult(action, [evidence], [prediction])


def run_interpro_api_lookup(
    *,
    packet: ProteinPacket,
    result: VerificationResult,
    output_dir: Path,
    max_accessions: int = 3,
) -> ExternalApiResult:
    trigger = "Use InterPro REST to retrieve family/domain/site evidence for UniProt hit accessions."
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "interpro_api.json"
    accessions = _top_accessions(packet, max_items=max_accessions)
    if not accessions:
        action = _api_action(
            "interpro_api_lookup",
            "unavailable",
            trigger,
            "No UniProt accession was available for InterPro lookup.",
            metadata_path,
            next_tool="Run BLAST/Foldseek/ProTrek against UniProt and preserve hit accessions.",
        )
        _write_metadata(metadata_path, action=action)
        return ExternalApiResult(action, [], [])

    entries: list[dict[str, Any]] = []
    for accession in accessions:
        entries.extend(_fetch_interpro_entries(accession)[:8])
    if not entries:
        action = _api_action(
            "interpro_api_lookup",
            "unavailable",
            trigger,
            "InterPro API returned no domain/family entries for the selected hit accessions.",
            metadata_path,
            input_source=", ".join(accessions),
        )
        _write_metadata(metadata_path, action=action, accessions=accessions)
        return ExternalApiResult(action, [], [])

    candidate = result.final_call if result.final_call else _first_full_ec(packet.candidate_calls) or ""
    predictions: list[dict[str, Any]] = []
    evidence: list[FollowUpEvidence] = []
    for entry in entries[:10]:
        metadata = entry.get("metadata", {}) or {}
        accession = str(metadata.get("accession") or "")
        name = str(metadata.get("name") or "")
        entry_type = _interpro_evidence_type(str(metadata.get("type") or ""))
        supports = "partial" if candidate else "no"
        payload = {
            "source": "InterPro REST API",
            "domain_id": accession,
            "domain_name": name,
            "evidence_type": entry_type,
            "active_site_motifs": [],
            "catalytic_residue_hints": _interpro_site_hints(entry),
            "supports_final_call": supports,
            "evidence_summary": f"{accession} ({metadata.get('type', 'entry')}): {name}",
        }
        predictions.append(
            {
                "tool": "interpro_api",
                "interpro_id": accession,
                "interpro_description": name,
                "domain_evidence": payload,
                "GO_term": [term.get("identifier") for term in entry.get("go_terms", []) or [] if term.get("identifier")],
                "followup_source": "interpro_api",
            }
        )
        evidence.append(
            FollowUpEvidence(
                source="InterPro REST API",
                evidence_type="domain_signal",
                candidate_call=candidate,
                evidence_added=True,
                summary=payload["evidence_summary"],
                go_terms=[
                    str(term.get("identifier"))
                    for term in entry.get("go_terms", []) or []
                    if term.get("identifier")
                ],
            )
        )

    action = FollowUpAction(
        action_type="interpro_api_lookup",
        status="succeeded",
        trigger=trigger,
        input_source=", ".join(accessions),
        evidence_added=True,
        summary=f"Added InterPro domain/family evidence from {len(entries)} entry match(es).",
        next_tool_if_unresolved="If still REVIEW, compare active-site residues or run PROSITE/InterProScan on the query sequence.",
        output_files=[str(metadata_path)],
        new_hits_count=len(entries),
        top_hit_summary=evidence[0].summary if evidence else "",
    )
    _write_metadata(metadata_path, action=action, accessions=accessions, entries=entries[:20])
    return ExternalApiResult(action, evidence[:8], predictions[:12])


def run_scanprosite_api_scan(
    *,
    packet: ProteinPacket,
    result: VerificationResult,
    mapping_file: Path | None,
    output_dir: Path,
) -> ExternalApiResult:
    trigger = "Use ScanProsite REST to scan the query sequence for PROSITE motifs and predicted biologically meaningful features."
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "scanprosite_api.json"
    query_record = _query_record(packet, mapping_file)
    if not query_record:
        action = _api_action(
            "scanprosite_api_scan",
            "unavailable",
            trigger,
            "Query sequence was unavailable for ScanProsite.",
            metadata_path,
            next_tool="Provide protein_ID_map.json or FASTA input, then re-run motif scanning.",
        )
        _write_metadata(metadata_path, action=action)
        return ExternalApiResult(action, [], [])

    payload = _fetch_scanprosite(query_record["protein_id"], query_record["sequence"])
    matches = payload.get("matchset", []) if isinstance(payload, dict) else []
    if not matches:
        action = _api_action(
            "scanprosite_api_scan",
            "skipped",
            trigger,
            "ScanProsite returned no motif/profile matches for the query sequence.",
            metadata_path,
            input_source=query_record["protein_id"],
            next_tool="If motif evidence is needed, run InterProScan/Pfam locally or inspect family-specific motifs.",
        )
        _write_metadata(metadata_path, action=action, payload=payload)
        return ExternalApiResult(action, [], [])

    candidate = result.final_call if result.final_call else _first_full_ec(packet.candidate_calls) or ""
    predictions: list[dict[str, Any]] = []
    evidence: list[FollowUpEvidence] = []
    for match in matches[:10]:
        sig = str(match.get("signature_ac") or match.get("signature") or match.get("sig") or "")
        name = str(match.get("signature_id") or match.get("signature_name") or match.get("level_tag") or sig)
        start = match.get("start") or match.get("from")
        stop = match.get("stop") or match.get("to")
        summary = f"{sig or 'PROSITE motif'} {name}".strip()
        if start and stop:
            summary += f" at {start}-{stop}"
        payload_domain = {
            "source": "ScanProsite REST API",
            "domain_id": sig,
            "domain_name": name,
            "evidence_type": "prosite",
            "active_site_motifs": [summary],
            "catalytic_residue_hints": _scanprosite_feature_hints(match),
            "supports_final_call": "partial" if candidate else "no",
            "evidence_summary": summary,
        }
        predictions.append(
            {
                "tool": "scanprosite_api",
                "prosite_id": sig,
                "prosite_motif": summary,
                "domain_evidence": payload_domain,
                "active_site_motifs": [summary],
                "catalytic_residue_hints": payload_domain["catalytic_residue_hints"],
                "followup_source": "scanprosite_api",
            }
        )
        evidence.append(
            FollowUpEvidence(
                source="ScanProsite REST API",
                evidence_type="active_site_motif",
                candidate_call=candidate,
                evidence_added=True,
                summary=summary,
            )
        )

    action = FollowUpAction(
        action_type="scanprosite_api_scan",
        status="succeeded",
        trigger=trigger,
        input_source=query_record["protein_id"],
        evidence_added=True,
        summary=f"Added {len(predictions)} ScanProsite motif/profile signal(s).",
        next_tool_if_unresolved="If still REVIEW, map motif residues onto BLAST/Foldseek alignments or run active-site predictors.",
        output_files=[str(metadata_path)],
        new_hits_count=len(predictions),
        top_hit_summary=evidence[0].summary if evidence else "",
    )
    _write_metadata(metadata_path, action=action, payload=payload)
    return ExternalApiResult(action, evidence[:8], predictions[:12])


def _fetch_uniprot_entry(accession: str) -> dict[str, Any]:
    url = UNIPROT_ENTRY_URL.format(accession=urllib.parse.quote(accession))
    return _http_get_json(url, {}, namespace="uniprot")


def _fetch_rhea_by_ec(ec_id: str) -> list[dict[str, str]]:
    text = _http_get_text(
        RHEA_QUERY_URL,
        {
            "query": f"ec:{ec_id}",
            "columns": "rhea-id,equation,chebi,ec,go,pubmed",
            "format": "tsv",
            "limit": "10",
        },
        namespace="rhea",
    )
    if not text.strip():
        return []
    rows = list(csv.DictReader(StringIO(text), delimiter="\t"))
    entries: list[dict[str, str]] = []
    for row in rows:
        entries.append(
            {
                "rhea_id": row.get("Reaction identifier", "").replace("RHEA:", ""),
                "equation": row.get("Equation", ""),
                "chebi": row.get("ChEBI name", ""),
                "ec": row.get("EC number", ""),
                "go": row.get("Gene Ontology", ""),
                "pubmed": row.get("PubMed", ""),
            }
        )
    return [entry for entry in entries if entry.get("rhea_id") or entry.get("equation")]


def _fetch_quickgo_term(go_id: str) -> dict[str, Any]:
    safe_go = urllib.parse.quote(go_id, safe="")
    payload = _http_get_json(
        QUICKGO_TERM_URL.format(go_id=safe_go),
        {},
        namespace="quickgo",
    )
    results = payload.get("results", []) if isinstance(payload, dict) else []
    return results[0] if results else {}


def _fetch_kegg_ec(ec_id: str) -> str:
    return _http_get_text(
        KEGG_ENZYME_URL.format(ec_id=urllib.parse.quote(ec_id)),
        {},
        namespace="kegg",
    )


def _fetch_interpro_entries(accession: str) -> list[dict[str, Any]]:
    payload = _http_get_json(
        INTERPRO_PROTEIN_ENTRY_URL.format(accession=urllib.parse.quote(accession)),
        {"page_size": "20"},
        namespace="interpro",
    )
    if not isinstance(payload, dict):
        return []
    return list(payload.get("results", []) or [])


def _fetch_scanprosite(protein_id: str, sequence: str) -> dict[str, Any]:
    fasta = f">{protein_id}\n{sequence}"
    return _http_get_json(
        SCANPROSITE_URL,
        {
            "seq": fasta,
            "output": "json",
        },
        namespace="scanprosite",
    )


def _http_get_json(url: str, params: Mapping[str, Any], *, namespace: str) -> dict[str, Any]:
    text = _http_get_text(url, params, namespace=namespace)
    if not text:
        return {}
    try:
        payload = json.loads(text)
    except json.JSONDecodeError:
        return {}
    return payload if isinstance(payload, dict) else {}


def _http_get_text(url: str, params: Mapping[str, Any], *, namespace: str) -> str:
    cache_path = _cache_path(namespace, {"url": url, "params": dict(params)})
    if config.ENABLE_RETRIEVAL_CACHE and cache_path.exists():
        return cache_path.read_text()
    if params:
        url = f"{url}?{urllib.parse.urlencode(params, doseq=True)}"
    request = urllib.request.Request(
        url,
        headers={
            "Accept": "application/json,text/plain,text/tab-separated-values,*/*",
            "User-Agent": config.EXTERNAL_API_USER_AGENT,
        },
    )
    try:
        with urllib.request.urlopen(
            request,
            timeout=config.EXTERNAL_API_TIMEOUT_SECONDS,
        ) as response:
            text = response.read().decode("utf-8", errors="replace")
    except (urllib.error.URLError, TimeoutError, UnicodeDecodeError):
        return ""
    if config.ENABLE_RETRIEVAL_CACHE:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(text)
    return text


def _cache_path(namespace: str, payload: Mapping[str, Any]) -> Path:
    text = json.dumps(payload, sort_keys=True, default=str)
    key = hashlib.sha256(text.encode("utf-8")).hexdigest()[:24]
    return config.CACHE_ROOT / "external_api" / namespace / f"{key}.txt"


def _write_metadata(path: Path, **payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(_json_safe(payload), indent=2, ensure_ascii=False, default=str))


def _json_safe(value: Any) -> Any:
    if hasattr(value, "model_dump"):
        return value.model_dump()
    if isinstance(value, dict):
        return {str(k): _json_safe(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_json_safe(item) for item in value]
    return value


def _api_action(
    action_type: str,
    status: str,
    trigger: str,
    summary: str,
    metadata_path: Path,
    *,
    input_source: str = "",
    next_tool: str = "",
) -> FollowUpAction:
    return FollowUpAction(
        action_type=action_type,  # type: ignore[arg-type]
        status=status,  # type: ignore[arg-type]
        trigger=trigger,
        input_source=input_source,
        summary=summary,
        next_tool_if_unresolved=next_tool,
        output_files=[str(metadata_path)],
    )


def _parse_uniprot_entry(entry: Mapping[str, Any], final_call: str | None) -> dict[str, Any]:
    accession = str((entry.get("primaryAccession") or entry.get("accession") or "")).strip()
    protein_name = _protein_name(entry.get("proteinDescription") or {})
    entry_type = str(entry.get("entryType") or "")
    ec_terms = _unique(_extract_ec_numbers(entry.get("proteinDescription") or {}))
    go_terms: list[str] = []
    rhea_ids: list[str] = []
    domains: list[dict[str, str]] = []
    for ref in entry.get("uniProtKBCrossReferences") or []:
        database = str(ref.get("database") or "")
        ref_id = str(ref.get("id") or "").strip()
        if not ref_id:
            continue
        if database == "GO":
            go_terms.append(ref_id)
        elif database == "Rhea":
            rhea_ids.append(_normalize_rhea(ref_id))
        elif database in {"InterPro", "Pfam", "PROSITE"}:
            domains.append(
                {
                    "source": database,
                    "id": ref_id,
                    "name": _xref_property(ref, "entry name") or _xref_property(ref, "match status") or ref_id,
                }
            )
    features = entry.get("features") or []
    feature_hints = _feature_hints(features)
    for comment in entry.get("comments") or []:
        if comment.get("commentType") != "CATALYTIC ACTIVITY":
            continue
        reaction = comment.get("reaction") or {}
        if reaction.get("ecNumber"):
            ec_terms.append(str(reaction["ecNumber"]))
        for xref in reaction.get("reactionCrossReferences") or []:
            if xref.get("database") == "Rhea" and xref.get("id"):
                rhea_ids.append(_normalize_rhea(str(xref["id"])))
    ec_terms = _unique(ec_terms)
    rhea_ids = _unique(rhea_ids)
    go_terms = _unique(go_terms)
    support_types = ["context_only"]
    if rhea_ids:
        support_types = ["rhea_mapping"]
    if feature_hints:
        support_types.append("active_site_or_motif")
    reaction_summary = (
        f"{accession} {protein_name}: UniProt {entry_type}; "
        f"EC {', '.join(ec_terms) if ec_terms else final_call or 'not specified'}; "
        f"Rhea {', '.join(rhea_ids[:3]) if rhea_ids else 'not listed'}"
    )
    reaction_payload = {
        "ec_id": final_call if final_call and _looks_like_full_ec(final_call) else (ec_terms[0] if ec_terms else ""),
        "ec_name": protein_name,
        "rhea_ids": rhea_ids,
        "reaction_equations": [],
        "go_terms": go_terms,
        "go_names": [],
        "substrates": [],
        "cofactors": [],
        "catalytic_residue_hints": feature_hints,
        "active_site_motifs": feature_hints,
        "support_types": support_types,
        "evidence_source": "UniProt REST API",
        "evidence_summary": reaction_summary,
    }
    domain_payloads = []
    for domain in domains[:6]:
        evidence_type = {
            "Pfam": "pfam",
            "InterPro": "interpro",
            "PROSITE": "prosite",
        }.get(domain["source"], "context_only")
        domain_payloads.append(
            {
                "source": "UniProt REST API",
                "domain_id": domain["id"],
                "domain_name": domain["name"],
                "evidence_type": evidence_type,
                "active_site_motifs": feature_hints,
                "catalytic_residue_hints": feature_hints,
                "supports_final_call": "partial",
                "evidence_summary": f"{accession} has {domain['source']} annotation {domain['id']} ({domain['name']}).",
            }
        )
    return {
        "accession": accession,
        "protein_name": protein_name,
        "entry_type": entry_type,
        "ec_terms": ec_terms,
        "go_terms": go_terms,
        "rhea_ids": rhea_ids,
        "features": feature_hints,
        "reaction_evidence": reaction_payload,
        "domain_evidence": domain_payloads,
    }


def _extract_ec_numbers(node: Any) -> list[str]:
    values: list[str] = []
    if isinstance(node, dict):
        for key, value in node.items():
            if key == "ecNumbers" and isinstance(value, list):
                for item in value:
                    ec_value = item.get("value") if isinstance(item, dict) else item
                    if ec_value:
                        values.append(str(ec_value))
            else:
                values.extend(_extract_ec_numbers(value))
    elif isinstance(node, list):
        for item in node:
            values.extend(_extract_ec_numbers(item))
    return values


def _protein_name(description: Mapping[str, Any]) -> str:
    for key in ("recommendedName", "submissionNames"):
        value: Any = description.get(key)
        if isinstance(value, list):
            value = value[0] if value else {}
        if not isinstance(value, dict):
            continue
        full_name = value.get("fullName")
        if isinstance(full_name, dict) and full_name.get("value"):
            return str(full_name["value"])
    return ""


def _xref_property(ref: Mapping[str, Any], key: str) -> str:
    for prop in ref.get("properties") or []:
        if prop.get("key") == key and prop.get("value"):
            return str(prop["value"])
    return ""


def _feature_hints(features: Iterable[Mapping[str, Any]]) -> list[str]:
    hints: list[str] = []
    for feature in features:
        feature_type = str(feature.get("type") or "")
        if feature_type not in {"Active site", "Binding site", "Metal binding", "Site"}:
            continue
        location = feature.get("location") or {}
        start = (location.get("start") or {}).get("value")
        end = (location.get("end") or {}).get("value")
        ligand = (feature.get("ligand") or {}).get("name") if isinstance(feature.get("ligand"), dict) else ""
        description = str(feature.get("description") or ligand or "").strip()
        pos = str(start) if start == end or not end else f"{start}-{end}"
        hints.append(f"{feature_type} {pos}: {description}".strip(": "))
    return _unique(hints)[:8]


def _parse_kegg_enzyme(text: str) -> dict[str, Any]:
    if not text.strip() or text.startswith("///"):
        return {}
    fields: dict[str, list[str]] = {}
    current = ""
    for raw_line in text.splitlines():
        if raw_line.startswith("///"):
            break
        key = raw_line[:12].strip()
        value = raw_line[12:].strip()
        if key:
            current = key
            fields.setdefault(current, []).append(value)
        elif current:
            fields.setdefault(current, []).append(value)
    name = " ".join(fields.get("NAME", [])).split(";")[0].strip()
    reaction = " ".join(fields.get("REACTION", [])).strip()
    return {
        "name": name,
        "reaction": reaction,
        "substrates": [_strip_kegg_ref(item) for line in fields.get("SUBSTRATE", []) for item in line.split(";") if item.strip()],
        "products": [_strip_kegg_ref(item) for line in fields.get("PRODUCT", []) for item in line.split(";") if item.strip()],
        "pathways": fields.get("PATHWAY", []),
        "orthology": fields.get("ORTHOLOGY", []),
    }


def _strip_kegg_ref(value: str) -> str:
    return re.sub(r"\s+\[[^\]]+\]", "", value).strip()


def _interpro_evidence_type(entry_type: str) -> str:
    text = entry_type.lower()
    if "site" in text:
        return "catalytic_residue"
    if "family" in text:
        return "interpro"
    if "domain" in text:
        return "interpro"
    return "context_only"


def _interpro_site_hints(entry: Mapping[str, Any]) -> list[str]:
    hints: list[str] = []
    for protein in entry.get("proteins", []) or []:
        for location in protein.get("entry_protein_locations", []) or []:
            for fragment in location.get("fragments", []) or []:
                start = fragment.get("start")
                end = fragment.get("end")
                if start and end:
                    hints.append(f"InterPro location {start}-{end}")
    return hints[:4]


def _scanprosite_feature_hints(match: Mapping[str, Any]) -> list[str]:
    hints: list[str] = []
    for key in ("feature", "features", "level_tag", "sequence_ac"):
        value = match.get(key)
        if value:
            hints.append(str(value))
    return _unique(hints)[:4]


def _top_accessions(packet: ProteinPacket, *, max_items: int) -> list[str]:
    values: list[str] = []
    for tool in ("blast", "foldseek", "protrek", "trembl_blast", "diamond"):
        for prediction in packet.tool_predictions.get(tool, []) or []:
            accession = _prediction_accession(prediction)
            if accession:
                values.append(accession)
    for predictions in packet.tool_predictions.values():
        for prediction in predictions:
            accession = _prediction_accession(prediction)
            if accession:
                values.append(accession)
    return _unique(values)[:max_items]


def _prediction_accession(prediction: Mapping[str, Any]) -> str:
    for key in ("uniprot_acc", "accession", "sseqid", "target", "hit_id"):
        value = prediction.get(key)
        if not value:
            continue
        match = ACCESSION_RE.search(str(value))
        if match:
            return match.group(1) or match.group(2) or ""
    return ""


def _go_terms(packet: ProteinPacket) -> list[str]:
    values: list[str] = []
    for predictions in packet.tool_predictions.values():
        for prediction in predictions:
            for value in _as_list(prediction.get("GO_term")):
                match = GO_RE.search(str(value))
                if match:
                    values.append(match.group(0))
    return _unique(values)


def _query_record(packet: ProteinPacket, mapping_file: Path | None) -> dict[str, str] | None:
    if not mapping_file or not mapping_file.exists():
        return None
    try:
        data = json.loads(mapping_file.read_text())
    except json.JSONDecodeError:
        return None
    normalized_packet_id = _normalized_id(packet.protein_id)
    for internal_id, payload in data.items():
        if not isinstance(payload, list) or len(payload) < 3:
            continue
        original_id = str(payload[0])
        sequence = re.sub(r"\s+", "", str(payload[2])).upper()
        if not sequence:
            continue
        if _normalized_id(original_id) == normalized_packet_id or _normalized_id(internal_id) == normalized_packet_id:
            return {
                "internal_id": str(internal_id),
                "protein_id": original_id,
                "sequence": sequence,
            }
    return None


def _normalized_id(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", value.lower())


def _first_full_ec(values: Iterable[Any]) -> str:
    for value in values:
        text = str(value or "").strip()
        if _looks_like_full_ec(text):
            return text
    return ""


def _looks_like_full_ec(value: str) -> bool:
    return bool(FULL_EC_RE.match(str(value or "").strip()))


def _ec_name_from_packet(packet: ProteinPacket, ec_id: str) -> str:
    for predictions in packet.tool_predictions.values():
        for prediction in predictions:
            ec_values = {str(value) for value in _as_list(prediction.get("EC_ID"))}
            if ec_id in ec_values:
                for key in ("EC_name", "EC_description", "GO_name"):
                    if prediction.get(key):
                        return str(prediction[key])
    return ""


def _reaction_participants(equation: str, chebi_names: list[str]) -> tuple[list[str], list[str]]:
    values = chebi_names or re.split(r"\s+[+=]\s+|=", equation)
    substrates: list[str] = []
    cofactors: list[str] = []
    for value in values:
        clean = re.sub(r"\([^)]*\)", "", str(value)).strip()
        if not clean or clean in {"H(+)", "hydron", "water"}:
            continue
        if _is_cofactor(clean):
            cofactors.append(clean)
        elif len(substrates) < 8:
            substrates.append(clean)
    return _unique(substrates)[:8], _unique(cofactors)[:6]


def _is_cofactor(value: str) -> bool:
    lowered = value.lower()
    return any(term in lowered for term in ("atp", "adp", "nad", "fad", "coa", "glutathione", "metal", "mg", "mn", "zn", "fe"))


def _reaction_summary(
    ec_id: str,
    ec_name: str,
    reaction_text: str,
    rhea_ids: list[str],
    substrates: list[str],
    cofactors: list[str],
) -> str:
    parts = [f"{ec_id} {ec_name}".strip()]
    if rhea_ids:
        parts.append(f"Rhea {', '.join(rhea_ids[:3])}")
    if reaction_text:
        parts.append(reaction_text)
    if substrates:
        parts.append(f"participants: {', '.join(substrates[:4])}")
    if cofactors:
        parts.append(f"cofactor-like terms: {', '.join(cofactors[:3])}")
    return " | ".join(part for part in parts if part)


def _normalize_rhea(value: str) -> str:
    match = re.search(r"RHEA:(\d+)|(\d+)", value)
    return match.group(1) or match.group(2) if match else value


def _as_list(value: Any) -> list[Any]:
    if value is None:
        return []
    if isinstance(value, list):
        return value
    if isinstance(value, tuple):
        return list(value)
    if isinstance(value, str) and ";" in value:
        return [item.strip() for item in value.split(";") if item.strip()]
    return [value]


def _split_semicolon(value: str) -> list[str]:
    return [item.strip() for item in str(value or "").split(";") if item.strip()]


def _unique(values: Iterable[str]) -> list[str]:
    unique: list[str] = []
    seen: set[str] = set()
    for value in values:
        clean = str(value or "").strip()
        if not clean or clean in seen:
            continue
        seen.add(clean)
        unique.append(clean)
    return unique
