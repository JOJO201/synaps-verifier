from __future__ import annotations

import json
import re
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any, Iterable

from . import config


UNIPROT_ENTRY_URL = "https://rest.uniprot.org/uniprotkb/{accession}.json"
USER_AGENT = "SYNAPS-Web-Verifier/1.0 (+https://github.com/HPower126/SYNAPS)"


def fetch_tr_embl_annotations(accessions: Iterable[str]) -> dict[str, dict[str, Any]]:
    """Return GO/EC/Rhea annotations for TrEMBL accessions, backed by a local JSON cache."""
    unique_accessions = _unique_accessions(accessions)
    if not unique_accessions or not config.ENABLE_TREMBL_API_MAPPING:
        return {}

    cache = _load_cache(config.TREMBL_API_CACHE_PATH)
    missing = [accession for accession in unique_accessions if accession not in cache]
    for accession in missing:
        cache[accession] = _fetch_one(accession)
    if missing:
        _write_cache(config.TREMBL_API_CACHE_PATH, cache)
    return {accession: cache.get(accession, _empty_annotation(accession)) for accession in unique_accessions}


def _fetch_one(accession: str) -> dict[str, Any]:
    url = UNIPROT_ENTRY_URL.format(accession=urllib.parse.quote(accession))
    request = urllib.request.Request(
        url,
        headers={"User-Agent": USER_AGENT, "Accept": "application/json"},
    )
    try:
        with urllib.request.urlopen(
            request, timeout=config.TREMBL_API_TIMEOUT_SECONDS
        ) as response:
            payload = json.loads(response.read().decode("utf-8"))
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError):
        return _empty_annotation(accession)
    return _parse_uniprot_entry(accession, payload)


def _parse_uniprot_entry(accession: str, payload: dict[str, Any]) -> dict[str, Any]:
    go_terms: list[str] = []
    ec_terms: list[str] = []
    rhea_ids: list[str] = []
    protein_name = _protein_name(payload.get("proteinDescription") or {})

    for ref in payload.get("uniProtKBCrossReferences") or []:
        database = str(ref.get("database") or "")
        ref_id = str(ref.get("id") or "").strip()
        if database == "GO" and ref_id:
            go_terms.append(ref_id)
        elif database == "Rhea" and ref_id:
            rhea_ids.append(_normalize_rhea_id(ref_id))

    _extract_ec_numbers(payload.get("proteinDescription") or {}, ec_terms)
    for comment in payload.get("comments") or []:
        if comment.get("commentType") == "CATALYTIC ACTIVITY":
            reaction = comment.get("reaction") or {}
            ec_number = reaction.get("ecNumber")
            if ec_number:
                ec_terms.append(str(ec_number))
            for xref in reaction.get("reactionCrossReferences") or []:
                if xref.get("database") == "Rhea" and xref.get("id"):
                    rhea_ids.append(_normalize_rhea_id(str(xref["id"])))

    return {
        "accession": accession,
        "reviewed": str(payload.get("entryType") or "").lower().startswith("reviewed"),
        "protein_name": protein_name,
        "go_terms": _unique(go_terms),
        "ec_terms": _unique(ec_terms),
        "rhea_ids": _unique(rhea_ids),
    }


def _extract_ec_numbers(node: Any, values: list[str]) -> None:
    if isinstance(node, dict):
        for key, value in node.items():
            if key == "ecNumbers" and isinstance(value, list):
                for item in value:
                    ec_value = item.get("value") if isinstance(item, dict) else item
                    if ec_value:
                        values.append(str(ec_value))
            else:
                _extract_ec_numbers(value, values)
    elif isinstance(node, list):
        for item in node:
            _extract_ec_numbers(item, values)


def _protein_name(description: dict[str, Any]) -> str:
    for key in ("recommendedName", "submissionNames"):
        value = description.get(key)
        if isinstance(value, list):
            value = value[0] if value else {}
        if not isinstance(value, dict):
            continue
        full_name = value.get("fullName")
        if isinstance(full_name, dict) and full_name.get("value"):
            return str(full_name["value"])
    return ""


def _normalize_rhea_id(value: str) -> str:
    match = re.search(r"RHEA:(\d+)|(\d+)", value)
    if not match:
        return value
    return match.group(1) or match.group(2) or value


def _unique_accessions(accessions: Iterable[str]) -> list[str]:
    values: list[str] = []
    seen: set[str] = set()
    for accession in accessions:
        clean = str(accession or "").strip()
        if not clean or clean in seen:
            continue
        seen.add(clean)
        values.append(clean)
    return values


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


def _empty_annotation(accession: str) -> dict[str, Any]:
    return {
        "accession": accession,
        "reviewed": False,
        "protein_name": "",
        "go_terms": [],
        "ec_terms": [],
        "rhea_ids": [],
    }


def _load_cache(path: Path) -> dict[str, dict[str, Any]]:
    if not path.exists():
        return {}
    try:
        payload = json.loads(path.read_text())
    except json.JSONDecodeError:
        return {}
    return payload if isinstance(payload, dict) else {}


def _write_cache(path: Path, cache: dict[str, dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(cache, indent=2, sort_keys=True))
