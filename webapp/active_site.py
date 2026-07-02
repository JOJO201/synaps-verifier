from __future__ import annotations

import json
import re
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping

from . import config
from .schemas import FollowUpAction, FollowUpEvidence, ProteinPacket


FEATURE_TYPES = {
    "Active site",
    "Binding site",
    "Metal binding",
    "Site",
    "Mutagenesis",
}

CONSERVATIVE_GROUPS = [
    set("AVLIM"),
    set("FYW"),
    set("ST"),
    set("NQ"),
    set("DE"),
    set("KRH"),
    set("C"),
    set("GP"),
]


@dataclass(frozen=True)
class ActiveSiteRun:
    action: FollowUpAction
    evidence: list[FollowUpEvidence]
    predictions: list[dict[str, Any]]


def run_active_site_conservation_check(
    *,
    packet: ProteinPacket,
    result_final_call: str,
    mapping_file: Path | None,
    output_dir: Path,
    max_hits: int = 3,
) -> ActiveSiteRun:
    trigger = (
        "Curator gate needs active-site / binding-site residue conservation "
        "between the query protein and the supporting UniProt hit."
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "active_site_conservation.json"
    query_record = _query_record(packet, mapping_file)
    if not query_record:
        action = FollowUpAction(
            action_type="active_site_conservation_check",
            status="unavailable",
            trigger=trigger,
            summary="Query sequence was unavailable, so active-site conservation could not be checked.",
            next_tool_if_unresolved="Provide protein_ID_map.json or FASTA sequence input, then re-run active-site conservation.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action)
        return ActiveSiteRun(action=action, evidence=[], predictions=[])

    hit_candidates = _supporting_hit_candidates(packet, result_final_call, max_hits=max_hits)
    if not hit_candidates:
        action = FollowUpAction(
            action_type="active_site_conservation_check",
            status="unavailable",
            trigger=trigger,
            summary="No BLAST/Foldseek/ProTrek UniProt hit accession was available for active-site lookup.",
            next_tool_if_unresolved="Keep hit accessions in SYNAPS outputs or run BLAST/Foldseek/ProTrek against UniProt.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action)
        return ActiveSiteRun(action=action, evidence=[], predictions=[])

    comparisons: list[dict[str, Any]] = []
    for candidate in hit_candidates:
        accession = candidate["accession"]
        try:
            entry = _fetch_uniprot_entry(accession)
        except Exception as exc:  # noqa: BLE001
            comparisons.append(
                {
                    "accession": accession,
                    "tool": candidate["tool"],
                    "status": "fetch_failed",
                    "summary": f"Could not fetch UniProt features for {accession}: {exc}",
                }
            )
            continue

        features = _active_site_features(entry)
        hit_sequence = str(entry.get("sequence", {}).get("value") or "")
        if not features:
            comparisons.append(
                {
                    "accession": accession,
                    "tool": candidate["tool"],
                    "status": "no_features",
                    "summary": f"UniProt entry {accession} has no active/binding-site features suitable for residue comparison.",
                }
            )
            continue
        if not hit_sequence:
            comparisons.append(
                {
                    "accession": accession,
                    "tool": candidate["tool"],
                    "status": "no_sequence",
                    "summary": f"UniProt entry {accession} did not include a sequence.",
                }
            )
            continue

        mapped = _compare_features(
            query_sequence=query_record["sequence"],
            hit_sequence=hit_sequence,
            features=features,
            alignment_bounds=candidate.get("alignment_bounds"),
        )
        mapped.update(
            {
                "accession": accession,
                "tool": candidate["tool"],
                "hit_title": candidate.get("hit_title", ""),
                "entry_type": entry.get("entryType", ""),
                "protein_name": _protein_name(entry),
                "alignment_bounds": candidate.get("alignment_bounds") or {},
            }
        )
        comparisons.append(mapped)

    usable = [item for item in comparisons if item.get("status") == "evaluated"]
    if not usable:
        action = FollowUpAction(
            action_type="active_site_conservation_check",
            status="unavailable",
            trigger=trigger,
            input_source=", ".join(candidate["accession"] for candidate in hit_candidates),
            summary="UniProt active/binding-site features were not available for the selected hits.",
            next_tool_if_unresolved="Use AF2BIND/EnzymeCAGE/Boltz-2 or manually inspect curated feature annotations.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, comparisons=comparisons)
        return ActiveSiteRun(action=action, evidence=[], predictions=[])

    best = max(usable, key=lambda item: (float(item.get("conservation_score") or 0), int(item.get("evaluated_sites") or 0)))
    evidence_added = (
        float(best.get("conservation_score") or 0) >= 0.75
        and int(best.get("evaluated_sites") or 0) > 0
        and int(best.get("mismatches") or 0) == 0
        and int(best.get("unmapped_sites") or 0) == 0
        and int(best.get("outside_alignment_sites") or 0) == 0
    )
    action = FollowUpAction(
        action_type="active_site_conservation_check",
        status="succeeded" if evidence_added else "skipped",
        trigger=trigger,
        input_source=", ".join(candidate["accession"] for candidate in hit_candidates),
        evidence_added=evidence_added,
        summary=_comparison_summary(best),
        next_tool_if_unresolved=(
            "If active-site residues are not conserved, keep the result in REVIEW and run binding-site/reaction predictors."
        ),
        output_files=[str(metadata_path)],
        new_hits_count=len(usable),
        top_hit_summary=_comparison_summary(best),
        rerun_parameters={
            "active_site_rule": "support requires >=0.75 conservation score, no mismatches, no unmapped sites, and all sites inside the supporting alignment range",
            "best_accession": best.get("accession"),
            "best_tool": best.get("tool"),
            "alignment_bounds": best.get("alignment_bounds") or {},
            "sites": best.get("sites", [])[:12],
        },
    )
    evidence = [
        FollowUpEvidence(
            source="UniProt active-site feature comparison",
            evidence_type="active_site_conservation",
            candidate_call=result_final_call,
            evidence_added=evidence_added,
            summary=_comparison_summary(best),
            metrics={
                "hit_accession": best.get("accession"),
                "tool": best.get("tool"),
                "conservation_score": best.get("conservation_score"),
                "exact_matches": best.get("exact_matches"),
                "conservative_matches": best.get("conservative_matches"),
                "mismatches": best.get("mismatches"),
                "unmapped_sites": best.get("unmapped_sites"),
                "outside_alignment_sites": best.get("outside_alignment_sites"),
                "evaluated_sites": best.get("evaluated_sites"),
                "sites": best.get("sites", [])[:12],
            },
            hit_id=str(best.get("accession") or ""),
            hit_title=str(best.get("protein_name") or best.get("hit_title") or ""),
            ec_terms=[result_final_call] if _looks_like_full_ec(result_final_call) else [],
        )
    ]
    predictions = [_active_site_prediction(best, result_final_call, evidence_added)]
    _write_metadata(metadata_path, action=action, comparisons=comparisons, best=best)
    return ActiveSiteRun(
        action=action,
        evidence=evidence,
        predictions=predictions,
    )


def _query_record(packet: ProteinPacket, mapping_file: Path | None) -> dict[str, str] | None:
    if not mapping_file or not mapping_file.exists():
        return None
    data = json.loads(mapping_file.read_text())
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


def _supporting_hit_candidates(
    packet: ProteinPacket,
    result_final_call: str,
    *,
    max_hits: int,
) -> list[dict[str, str]]:
    candidates: list[dict[str, str]] = []
    for tool in ("blast", "foldseek", "protrek"):
        predictions = packet.tool_predictions.get(tool, []) or []
        sorted_predictions = sorted(
            predictions,
            key=lambda item: _prediction_rank(item),
            reverse=True,
        )
        for prediction in sorted_predictions:
            accession = _extract_accession(prediction)
            if not accession:
                continue
            if result_final_call and _looks_like_full_ec(result_final_call):
                ec_values = _as_list(prediction.get("EC_ID") or prediction.get("EC_numbers"))
                if ec_values and result_final_call not in {str(value) for value in ec_values}:
                    continue
            record = {
                "tool": tool,
                "accession": accession,
                "hit_title": str(prediction.get("hit_title") or prediction.get("theader") or ""),
                "alignment_bounds": _alignment_bounds(prediction, tool),
            }
            if record not in candidates:
                candidates.append(record)
            if len(candidates) >= max_hits:
                return candidates
    return candidates


def _extract_accession(prediction: Mapping[str, Any]) -> str:
    for key in ("uniprot_acc", "target_id", "hit_id", "sseqid", "target"):
        value = str(prediction.get(key) or "")
        accession = _accession_from_text(value)
        if accession:
            return accession
    return ""


def _accession_from_text(value: str) -> str:
    value = value.strip()
    if not value:
        return ""
    patterns = [
        r"\b([OPQ][0-9][A-Z0-9]{3}[0-9])\b",
        r"\b([A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9])\b",
        r"\b(A0A[A-Z0-9]{7})\b",
        r"\b([A-Z0-9]{6,10})\b",
    ]
    for pattern in patterns:
        match = re.search(pattern, value)
        if match:
            return match.group(1)
    return ""


def _fetch_uniprot_entry(accession: str) -> dict[str, Any]:
    cache_dir = config.CACHE_ROOT / "uniprot_features"
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_path = cache_dir / f"{accession}.json"
    if cache_path.exists():
        return json.loads(cache_path.read_text())

    request = urllib.request.Request(
        f"https://rest.uniprot.org/uniprotkb/{accession}.json",
        headers={"User-Agent": "synaps-web-verifier/active-site-check"},
    )
    try:
        with urllib.request.urlopen(request, timeout=12) as response:  # noqa: S310
            payload = json.loads(response.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        raise RuntimeError(f"UniProt HTTP {exc.code}") from exc
    cache_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2))
    return payload


def _active_site_features(entry: Mapping[str, Any]) -> list[dict[str, Any]]:
    features: list[dict[str, Any]] = []
    for feature in entry.get("features", []) or []:
        feature_type = str(feature.get("type") or "")
        if feature_type not in FEATURE_TYPES:
            continue
        start = feature.get("location", {}).get("start", {}).get("value")
        end = feature.get("location", {}).get("end", {}).get("value")
        if not isinstance(start, int):
            continue
        # V1 focuses on point residues. For short ranges, keep the boundary residues.
        positions = [start]
        if isinstance(end, int) and end != start and end - start <= 2:
            positions.append(end)
        for position in positions:
            ligand = feature.get("ligand") or {}
            features.append(
                {
                    "type": feature_type,
                    "position": int(position),
                    "description": str(feature.get("description") or ""),
                    "ligand": str(ligand.get("name") or ""),
                    "evidence": [
                        str(item.get("evidenceCode") or item.get("source") or "")
                        for item in feature.get("evidences", []) or []
                    ],
                }
            )
    return features[:20]


def _compare_features(
    *,
    query_sequence: str,
    hit_sequence: str,
    features: list[dict[str, Any]],
    alignment_bounds: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    hit_to_query = _alignment_map(hit_sequence, query_sequence)
    site_rows: list[dict[str, Any]] = []
    exact = conservative = mismatches = unmapped = outside_alignment = 0
    bounds = dict(alignment_bounds or {})
    hit_start = _int(bounds.get("hit_start"))
    hit_end = _int(bounds.get("hit_end"))
    query_start = _int(bounds.get("query_start"))
    query_end = _int(bounds.get("query_end"))
    for feature in features:
        hit_pos = int(feature["position"])
        hit_residue = hit_sequence[hit_pos - 1] if 1 <= hit_pos <= len(hit_sequence) else ""
        query_pos = hit_to_query.get(hit_pos)
        query_residue = query_sequence[query_pos - 1] if query_pos and 1 <= query_pos <= len(query_sequence) else ""
        status = "unmapped"
        if hit_start and hit_end and not _within_range(hit_pos, hit_start, hit_end):
            status = "outside_alignment"
            outside_alignment += 1
            query_pos = None
            query_residue = ""
        elif query_pos and query_start and query_end and not _within_range(query_pos, query_start, query_end):
            status = "outside_alignment"
            outside_alignment += 1
            query_pos = None
            query_residue = ""
        elif query_residue and hit_residue:
            if query_residue == hit_residue:
                status = "exact"
                exact += 1
            elif _is_conservative(query_residue, hit_residue):
                status = "conservative"
                conservative += 1
            else:
                status = "mismatch"
                mismatches += 1
        else:
            unmapped += 1
        site_rows.append(
            {
                **feature,
                "hit_residue": hit_residue,
                "query_position": query_pos,
                "query_residue": query_residue,
                "status": status,
            }
        )
    evaluated = exact + conservative + mismatches
    conservation_score = (exact + 0.5 * conservative) / evaluated if evaluated else 0.0
    return {
        "status": "evaluated",
        "evaluated_sites": evaluated,
        "exact_matches": exact,
        "conservative_matches": conservative,
        "mismatches": mismatches,
        "unmapped_sites": unmapped,
        "outside_alignment_sites": outside_alignment,
        "conservation_score": round(conservation_score, 3),
        "sites": site_rows,
    }


def _alignment_map(reference: str, query: str) -> dict[int, int]:
    ref_aln, query_aln = _needleman_wunsch(reference, query)
    ref_pos = query_pos = 0
    mapping: dict[int, int] = {}
    for ref_char, query_char in zip(ref_aln, query_aln):
        if ref_char != "-":
            ref_pos += 1
        if query_char != "-":
            query_pos += 1
        if ref_char != "-" and query_char != "-":
            mapping[ref_pos] = query_pos
    return mapping


def _needleman_wunsch(seq_a: str, seq_b: str) -> tuple[str, str]:
    match_score = 2
    mismatch_score = -1
    gap_score = -2
    n = len(seq_a)
    m = len(seq_b)
    scores = [[0] * (m + 1) for _ in range(n + 1)]
    trace = [[""] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        scores[i][0] = i * gap_score
        trace[i][0] = "up"
    for j in range(1, m + 1):
        scores[0][j] = j * gap_score
        trace[0][j] = "left"
    for i in range(1, n + 1):
        ai = seq_a[i - 1]
        for j in range(1, m + 1):
            bj = seq_b[j - 1]
            diag = scores[i - 1][j - 1] + (match_score if ai == bj else mismatch_score)
            up = scores[i - 1][j] + gap_score
            left = scores[i][j - 1] + gap_score
            best = max(diag, up, left)
            scores[i][j] = best
            trace[i][j] = "diag" if best == diag else ("up" if best == up else "left")
    aln_a: list[str] = []
    aln_b: list[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        move = trace[i][j]
        if move == "diag":
            aln_a.append(seq_a[i - 1])
            aln_b.append(seq_b[j - 1])
            i -= 1
            j -= 1
        elif move == "up":
            aln_a.append(seq_a[i - 1])
            aln_b.append("-")
            i -= 1
        else:
            aln_a.append("-")
            aln_b.append(seq_b[j - 1])
            j -= 1
    return "".join(reversed(aln_a)), "".join(reversed(aln_b))


def _active_site_prediction(best: Mapping[str, Any], final_call: str, evidence_added: bool) -> dict[str, Any]:
    site_hints = [
        f"{site.get('type')} {site.get('position')} {site.get('hit_residue')}->{site.get('query_residue')} ({site.get('status')})"
        for site in best.get("sites", [])[:8]
    ]
    summary = _comparison_summary(best)
    return {
        "tool": "active_site_check",
        "EC_ID": final_call if evidence_added and _looks_like_full_ec(final_call) else "",
        "followup_source": "uniprot_active_site_conservation",
        "active_site_motifs": site_hints,
        "catalytic_residue_hints": site_hints,
        "reaction_evidence": {
            "ec_id": final_call if _looks_like_full_ec(final_call) else "",
            "active_site_motifs": site_hints,
            "catalytic_residue_hints": site_hints,
            "support_types": ["active_site_or_motif"] if evidence_added else ["context_only"],
            "evidence_source": f"UniProt features for {best.get('accession')}",
            "evidence_summary": summary,
        },
        "domain_evidence": {
            "source": f"UniProt features for {best.get('accession')}",
            "domain_name": "active-site conservation",
            "evidence_type": "catalytic_residue",
            "active_site_motifs": site_hints,
            "catalytic_residue_hints": site_hints,
            "supports_final_call": "yes" if evidence_added else "no",
            "evidence_summary": summary,
        },
    }


def _comparison_summary(best: Mapping[str, Any]) -> str:
    score = best.get("conservation_score", 0)
    return (
        f"Active-site conservation against {best.get('accession')} ({best.get('tool')}): "
        f"{best.get('exact_matches', 0)} exact, {best.get('conservative_matches', 0)} conservative, "
        f"{best.get('mismatches', 0)} mismatched, {best.get('unmapped_sites', 0)} unmapped "
        f"{best.get('outside_alignment_sites', 0)} outside alignment "
        f"site(s); score={score}."
    )


def _alignment_bounds(prediction: Mapping[str, Any], tool: str) -> dict[str, int]:
    """Return query/hit alignment bounds when SYNAPS output has HSP coordinates."""
    if tool == "foldseek":
        hit_start = _int(prediction.get("tstart") or prediction.get("target_start"))
        hit_end = _int(prediction.get("tend") or prediction.get("target_end"))
    else:
        hit_start = _int(prediction.get("sstart") or prediction.get("tstart") or prediction.get("target_start"))
        hit_end = _int(prediction.get("send") or prediction.get("tend") or prediction.get("target_end"))
    query_start = _int(prediction.get("qstart") or prediction.get("query_start"))
    query_end = _int(prediction.get("qend") or prediction.get("query_end"))
    bounds = {
        "query_start": query_start,
        "query_end": query_end,
        "hit_start": hit_start,
        "hit_end": hit_end,
    }
    return {key: value for key, value in bounds.items() if value}


def _within_range(value: int, start: int, end: int) -> bool:
    lo, hi = sorted((start, end))
    return lo <= value <= hi


def _int(value: Any) -> int:
    try:
        return int(float(str(value)))
    except (TypeError, ValueError):
        return 0


def _prediction_rank(prediction: Mapping[str, Any]) -> float:
    values = [
        _float(prediction.get("bitscore")),
        _float(prediction.get("bits")),
        _float(prediction.get("probability")),
        _float(prediction.get("pident")),
        _float(prediction.get("qtmscore")) * 100,
    ]
    return max(values or [0.0])


def _protein_name(entry: Mapping[str, Any]) -> str:
    protein = entry.get("proteinDescription", {})
    recommended = protein.get("recommendedName", {})
    full = recommended.get("fullName", {})
    return str(full.get("value") or entry.get("uniProtkbId") or "")


def _is_conservative(query_residue: str, hit_residue: str) -> bool:
    if not query_residue or not hit_residue:
        return False
    for group in CONSERVATIVE_GROUPS:
        if query_residue in group and hit_residue in group:
            return True
    return False


def _as_list(value: Any) -> list[Any]:
    if value is None or value == "":
        return []
    if isinstance(value, list):
        return value
    return [value]


def _looks_like_full_ec(value: str) -> bool:
    parts = str(value or "").split(".")
    return len(parts) == 4 and all(part.isdigit() for part in parts)


def _float(value: Any) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def _normalized_id(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(value).lower())


def _write_metadata(
    path: Path,
    *,
    action: FollowUpAction,
    comparisons: list[dict[str, Any]] | None = None,
    best: Mapping[str, Any] | None = None,
) -> None:
    payload = {
        "action": action.model_dump(mode="json"),
        "comparisons": comparisons or [],
        "best": dict(best or {}),
    }
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False))
