from __future__ import annotations

import json
import re
import shutil
import uuid
from pathlib import Path
from typing import Any, Dict, Optional

from fastapi import FastAPI, File, Form, HTTPException, Query, Request, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, RedirectResponse, Response
from fastapi.staticfiles import StaticFiles
from fastapi.templating import Jinja2Templates

from . import config
from .db import (
    create_job,
    get_job,
    get_protein_result,
    init_db,
    list_feedback,
    list_proteins,
    save_feedback,
    update_job,
)
from .example_data import get_example_manifest, load_demo_case_summaries
from .expert_reference import expert_summary, load_expert_reference
from .exporters import export_static_report
from .job_runner import run_job, start_job
from .local_tools import (
    check_blast_capability,
    check_diamond_capability,
    check_folddisco_capability,
    check_foldseek_capability,
    check_interproscan_capability,
    check_kofamscan_capability,
    check_pfam_capability,
    check_prosite_capability,
    check_trembl_capability,
    database_profile,
)
from .review_reasons import classify_review_reasons, display_review_reasons


app = FastAPI(title="SYNAPS Web Verifier")
templates = Jinja2Templates(directory=str(config.TEMPLATE_DIR))
app.mount("/static", StaticFiles(directory=str(config.STATIC_DIR)), name="static")
init_db()
config.JOBS_ROOT.mkdir(parents=True, exist_ok=True)


def _render_index(request: Request, error: str = "", defaults: Optional[dict] = None) -> HTMLResponse:
    return templates.TemplateResponse(
        request,
        "index.html",
        {
            "request": request,
            "error": error,
            "tools": config.TOOL_LABELS,
            "defaults": defaults or {},
            "example_manifest": {k: str(v) for k, v in get_example_manifest().items()},
            "demo_cases": load_demo_case_summaries(),
            "openai_key_present": bool(config.OPENAI_API_KEY),
            "local_rerun_status": _local_rerun_status(),
        },
    )


@app.get("/", response_class=HTMLResponse)
async def index(request: Request) -> HTMLResponse:
    return _render_index(request)


@app.get("/expert_reference_template.tsv")
async def expert_reference_template() -> Response:
    """Download a small TSV template Helen/curators can fill for benchmark comparison."""
    template = (
        "protein_id\texpected_call\texpected_decision\tnotes\n"
        "CDG20170.1\t3.1.21.10\tSEAL\tExample sealed full EC call.\n"
        "GAM14417.1\t6.3.-.-\tREVIEW\tExample partial/function-class candidate.\n"
        "SPC06240.1\t3.-.-.-\tREVIEW\tExample broad hydrolase-family candidate.\n"
    )
    return Response(
        content=template,
        media_type="text/tab-separated-values",
        headers={"Content-Disposition": 'attachment; filename="synaps_expert_reference_template.tsv"'},
    )


@app.post("/jobs")
async def create_job_route(
    request: Request,
    job_name: str = Form(""),
    species: str = Form("multispecies"),
    verifier_mode: str = Form("openai"),
    use_example: str = Form("0"),
    compiled_json_file: UploadFile | None = File(default=None),
    mapping_file: UploadFile | None = File(default=None),
    enzyme_ids_file: UploadFile | None = File(default=None),
    expert_reference_file: UploadFile | None = File(default=None),
    blast_file: UploadFile | None = File(default=None),
    foldseek_file: UploadFile | None = File(default=None),
    deepgose_file: UploadFile | None = File(default=None),
    proteinfer_file: UploadFile | None = File(default=None),
    protrek_file: UploadFile | None = File(default=None),
    clean_file: UploadFile | None = File(default=None),
    use_blast: Optional[str] = Form(None),
    use_foldseek: Optional[str] = Form(None),
    use_deepgose: Optional[str] = Form(None),
    use_proteinfer: Optional[str] = Form(None),
    use_protrek: Optional[str] = Form(None),
    use_clean: Optional[str] = Form(None),
    enable_local_reruns: Optional[str] = Form(None),
    force_llm_adjudication: Optional[str] = Form(None),
    enable_external_api_evidence: Optional[str] = Form(None),
    rerun_blast: Optional[str] = Form(None),
    rerun_trembl: Optional[str] = Form(None),
    rerun_diamond: Optional[str] = Form(None),
    rerun_kofamscan: Optional[str] = Form(None),
    rerun_foldseek: Optional[str] = Form(None),
    rerun_folddisco: Optional[str] = Form(None),
    max_followup_rounds: int = Form(3),
    enable_domain_scans: Optional[str] = Form(None),
    enable_active_site_checks: Optional[str] = Form(None),
    scan_interproscan: Optional[str] = Form(None),
    scan_pfam: Optional[str] = Form(None),
    scan_prosite: Optional[str] = Form(None),
):
    selected_tools = [
        tool
        for tool, checked in {
            "blast": use_blast,
            "foldseek": use_foldseek,
            "deepgose": use_deepgose,
            "proteinfer": use_proteinfer,
            "protrek": use_protrek,
            "clean": use_clean,
        }.items()
        if checked
    ]

    if verifier_mode == "openai" and not config.OPENAI_API_KEY:
        return _render_index(
            request,
            error="OPENAI_API_KEY is missing. Set it before creating an OpenAI-backed job.",
        )

    if not selected_tools:
        return _render_index(request, error="Select at least one tool.")

    local_reruns_enabled = bool(enable_local_reruns) or config.ENABLE_LOCAL_TOOL_RERUNS
    external_api_evidence_enabled = (
        bool(enable_external_api_evidence) or config.ENABLE_EXTERNAL_EVIDENCE_APIS
    )
    rerun_tools = [
        tool
        for tool, checked in {
            "blast": rerun_blast,
            "trembl": rerun_trembl,
            "diamond": rerun_diamond,
            "kofamscan": rerun_kofamscan,
            "foldseek": rerun_foldseek,
            "folddisco": rerun_folddisco,
        }.items()
        if checked
    ]
    if local_reruns_enabled and not rerun_tools:
        rerun_tools = ["blast", "trembl", "diamond", "kofamscan", "foldseek", "folddisco"]
    max_followup_rounds = min(3, max(2, int(max_followup_rounds or config.FOLLOWUP_MAX_ROUNDS)))
    domain_scans_enabled = bool(enable_domain_scans) or config.ENABLE_DOMAIN_SCANS
    active_site_checks_enabled = (
        bool(enable_active_site_checks) or config.ENABLE_ACTIVE_SITE_CHECKS
    )
    domain_scan_tools = [
        tool
        for tool, checked in {
            "interproscan": scan_interproscan,
            "pfam": scan_pfam,
            "prosite": scan_prosite,
        }.items()
        if checked
    ]
    if domain_scans_enabled and not domain_scan_tools:
        domain_scan_tools = ["interproscan", "pfam", "prosite"]

    job_id = uuid.uuid4().hex[:12]
    safe_name = job_name.strip() or f"synaps-job-{job_id}"
    job_dir = config.JOBS_ROOT / job_id
    input_dir = job_dir / "inputs"
    input_dir.mkdir(parents=True, exist_ok=True)

    manifest: Dict[str, object] = {
        "job_dir": str(job_dir),
        "job_name": safe_name,
        "species": species.strip() or "multispecies",
        "selected_tools": selected_tools,
        "enable_local_reruns": local_reruns_enabled,
        "force_llm_adjudication": bool(force_llm_adjudication),
        "enable_external_api_evidence": external_api_evidence_enabled,
        "rerun_tools": rerun_tools,
        "max_followup_rounds": max_followup_rounds,
        "enable_domain_scans": domain_scans_enabled,
        "enable_active_site_checks": active_site_checks_enabled,
        "domain_scan_tools": domain_scan_tools,
        "min_tool_results_per_protein": 1,
        "ref_dir": str(config.REFERENCE_DIR),
        "min_probabilities": {
            "clean": 0.5,
            "deepgose": 0.5,
            "proteinfer": 0.5,
            "protrek": 0.5,
        },
    }

    expert_reference_path = (
        await _save_upload(expert_reference_file, input_dir / expert_reference_file.filename)
        if expert_reference_file and expert_reference_file.filename
        else None
    )
    if expert_reference_path:
        manifest["expert_reference"] = str(expert_reference_path)

    if use_example == "1":
        manifest["input_mode"] = "example"
    elif compiled_json_file and compiled_json_file.filename:
        compiled_json_path = await _save_upload(compiled_json_file, input_dir / compiled_json_file.filename)
        mapping_path = (
            await _save_upload(mapping_file, input_dir / mapping_file.filename)
            if mapping_file and mapping_file.filename
            else None
        )
        enzyme_ids_path = (
            await _save_upload(enzyme_ids_file, input_dir / enzyme_ids_file.filename)
            if enzyme_ids_file and enzyme_ids_file.filename
            else None
        )
        manifest.update(
            {
                "input_mode": "compiled",
                "compiled_json": str(compiled_json_path),
                "mapping_file": str(mapping_path) if mapping_path else "",
                "enzyme_ids": str(enzyme_ids_path) if enzyme_ids_path else "",
            }
        )
    else:
        if not mapping_file or not mapping_file.filename:
            return _render_index(request, error="mapping_file is required for raw tool mode.")

        upload_map = {
            "blast": blast_file,
            "foldseek": foldseek_file,
            "deepgose": deepgose_file,
            "proteinfer": proteinfer_file,
            "protrek": protrek_file,
            "clean": clean_file,
        }
        tool_files: Dict[str, str] = {}
        for tool in selected_tools:
            upload = upload_map.get(tool)
            if not upload or not upload.filename:
                return _render_index(
                    request, error=f"Selected tool '{tool}' is missing its input file."
                )
            tool_files[tool] = str(await _save_upload(upload, input_dir / upload.filename))

        mapping_path = await _save_upload(mapping_file, input_dir / mapping_file.filename)
        enzyme_ids_path = (
            await _save_upload(enzyme_ids_file, input_dir / enzyme_ids_file.filename)
            if enzyme_ids_file and enzyme_ids_file.filename
            else None
        )
        manifest.update(
            {
                "input_mode": "raw",
                "mapping_file": str(mapping_path),
                "enzyme_ids": str(enzyme_ids_path) if enzyme_ids_path else "",
                "tool_files": tool_files,
            }
        )

    create_job(
        job_id=job_id,
        name=safe_name,
        species=species.strip() or "multispecies",
        verifier_mode=verifier_mode,
        selected_tools=selected_tools,
        input_manifest=manifest,
    )

    if config.SYNC_JOB_PROCESSING:
        run_job(job_id=job_id, manifest=manifest, verifier_mode=verifier_mode)
    else:
        start_job(job_id, manifest, verifier_mode)
    return RedirectResponse(url=f"/jobs/{job_id}", status_code=303)


@app.get("/jobs/{job_id}", response_class=HTMLResponse)
async def job_detail(request: Request, job_id: str) -> HTMLResponse:
    job = get_job(job_id)
    if not job:
        raise HTTPException(status_code=404, detail="Job not found")
    proteins = _load_live_proteins(job_id)
    job_metrics = _job_metrics(proteins, job)
    benchmark_metrics = _benchmark_metrics(proteins)
    expert_metrics = _expert_metrics(proteins, job)
    review_reason_counts = _review_reason_counts(proteins)
    return templates.TemplateResponse(
        request,
        "job.html",
        {
            "request": request,
            "job": job,
            "proteins": proteins,
            "job_metrics": job_metrics,
            "benchmark_metrics": benchmark_metrics,
            "expert_metrics": expert_metrics,
            "review_reason_counts": review_reason_counts,
        },
    )


@app.get("/jobs/{job_id}/live", response_class=HTMLResponse)
async def job_live_fragment(request: Request, job_id: str) -> HTMLResponse:
    job = get_job(job_id)
    if not job:
        raise HTTPException(status_code=404, detail="Job not found")
    proteins = _load_live_proteins(job_id)
    job_metrics = _job_metrics(proteins, job)
    benchmark_metrics = _benchmark_metrics(proteins)
    expert_metrics = _expert_metrics(proteins, job)
    review_reason_counts = _review_reason_counts(proteins)
    return templates.TemplateResponse(
        request,
        "job_live.html",
        {
            "request": request,
            "job": job,
            "proteins": proteins,
            "job_metrics": job_metrics,
            "benchmark_metrics": benchmark_metrics,
            "expert_metrics": expert_metrics,
            "review_reason_counts": review_reason_counts,
        },
    )


@app.get("/jobs/{job_id}/benchmark", response_class=HTMLResponse)
async def benchmark_summary(request: Request, job_id: str) -> HTMLResponse:
    job = get_job(job_id)
    if not job:
        raise HTTPException(status_code=404, detail="Job not found")
    proteins = _load_live_proteins(job_id)
    expert_metrics = _expert_metrics(proteins, job)
    review_reason_counts = _review_reason_counts(proteins)
    return templates.TemplateResponse(
        request,
        "benchmark.html",
        {
            "request": request,
            "job": job,
            "proteins": proteins,
            "benchmark_metrics": _benchmark_metrics(proteins),
            "job_metrics": _job_metrics(proteins, job),
            "expert_metrics": expert_metrics,
            "review_reason_counts": review_reason_counts,
            "representative_cases": _representative_cases(proteins),
        },
    )


@app.post("/jobs/{job_id}/cancel")
async def cancel_job(job_id: str) -> RedirectResponse:
    job = get_job(job_id)
    if not job:
        raise HTTPException(status_code=404, detail="Job not found")
    if job["status"] in {"queued", "running"}:
        update_job(
            job_id,
            status="cancel_requested",
            error_message="Stop requested. The current protein will finish, then the job will save partial results.",
        )
    return RedirectResponse(url=f"/jobs/{job_id}", status_code=303)


@app.get("/jobs/{job_id}/proteins/{protein_id}", response_class=HTMLResponse)
async def protein_detail(request: Request, job_id: str, protein_id: str) -> HTMLResponse:
    job = get_job(job_id)
    if not job:
        raise HTTPException(status_code=404, detail="Job not found")
    protein_record = get_protein_result(job_id, protein_id)
    if protein_record is None and job["status"] == "completed" and job.get("result_json_path"):
        results = json.loads(Path(job["result_json_path"]).read_text())
        protein_record = next((item for item in results if item["protein_id"] == protein_id), None)
    if not protein_record:
        raise HTTPException(status_code=404, detail="Protein result not available yet")
    _ensure_showcase_defaults(protein_record)
    return templates.TemplateResponse(
        request,
        "protein_detail.html",
        {
            "request": request,
            "job": job,
            "protein": protein_record,
            "is_partial_result": job["status"] in {"queued", "running"},
            "feedback_items": list_feedback(job_id, protein_id),
        },
    )


@app.post("/jobs/{job_id}/proteins/{protein_id}/feedback")
async def protein_feedback(
    job_id: str,
    protein_id: str,
    verdict: str = Form(...),
    reviewer: str = Form(""),
    requested_tool: str = Form(""),
    notes: str = Form(""),
) -> RedirectResponse:
    if not get_job(job_id):
        raise HTTPException(status_code=404, detail="Job not found")
    if verdict not in {"agree", "disagree", "needs_tool"}:
        raise HTTPException(status_code=400, detail="Unsupported feedback verdict")
    save_feedback(
        job_id=job_id,
        protein_id=protein_id,
        verdict=verdict,
        reviewer=reviewer.strip(),
        requested_tool=requested_tool.strip(),
        notes=notes.strip(),
    )
    return RedirectResponse(url=f"/jobs/{job_id}/proteins/{protein_id}", status_code=303)


@app.get("/jobs/{job_id}/export.tsv")
async def export_tsv(job_id: str, kind: str = Query("overview")) -> FileResponse:
    job = get_job(job_id)
    if not job:
        raise HTTPException(status_code=404, detail="TSV export not found")
    if kind == "literature":
        if not job.get("result_json_path"):
            raise HTTPException(status_code=404, detail="Literature TSV export not found")
        literature_tsv_path = Path(job["result_json_path"]).with_name("verification_literature.tsv")
        if not literature_tsv_path.exists():
            raise HTTPException(status_code=404, detail="Literature TSV export not found")
        return FileResponse(str(literature_tsv_path), media_type="text/tab-separated-values")
    if kind == "documents":
        if not job.get("result_json_path"):
            raise HTTPException(status_code=404, detail="Document TSV export not found")
        document_tsv_path = Path(job["result_json_path"]).with_name("verification_documents.tsv")
        if not document_tsv_path.exists():
            raise HTTPException(status_code=404, detail="Document TSV export not found")
        return FileResponse(str(document_tsv_path), media_type="text/tab-separated-values")
    if kind == "followup":
        if not job.get("result_json_path"):
            raise HTTPException(status_code=404, detail="Follow-up TSV export not found")
        followup_tsv_path = Path(job["result_json_path"]).with_name(
            "verification_followup_actions.tsv"
        )
        if not followup_tsv_path.exists():
            raise HTTPException(status_code=404, detail="Follow-up TSV export not found")
        return FileResponse(str(followup_tsv_path), media_type="text/tab-separated-values")
    if kind == "reaction":
        if not job.get("result_json_path"):
            raise HTTPException(status_code=404, detail="Reaction evidence TSV export not found")
        reaction_tsv_path = Path(job["result_json_path"]).with_name(
            "verification_reaction_evidence.tsv"
        )
        if not reaction_tsv_path.exists():
            raise HTTPException(status_code=404, detail="Reaction evidence TSV export not found")
        return FileResponse(str(reaction_tsv_path), media_type="text/tab-separated-values")
    if kind == "domain":
        if not job.get("result_json_path"):
            raise HTTPException(status_code=404, detail="Domain evidence TSV export not found")
        domain_tsv_path = Path(job["result_json_path"]).with_name(
            "verification_domain_evidence.tsv"
        )
        if not domain_tsv_path.exists():
            raise HTTPException(status_code=404, detail="Domain evidence TSV export not found")
        return FileResponse(str(domain_tsv_path), media_type="text/tab-separated-values")
    if kind == "benchmark":
        if not job.get("result_json_path"):
            raise HTTPException(status_code=404, detail="Benchmark TSV export not found")
        benchmark_tsv_path = Path(job["result_json_path"]).with_name(
            "verification_benchmark.tsv"
        )
        if not benchmark_tsv_path.exists():
            raise HTTPException(status_code=404, detail="Benchmark TSV export not found")
        return FileResponse(str(benchmark_tsv_path), media_type="text/tab-separated-values")
    if kind == "expert":
        if not job.get("result_json_path"):
            raise HTTPException(status_code=404, detail="Expert comparison TSV export not found")
        expert_tsv_path = Path(job["result_json_path"]).with_name(
            "verification_expert_comparison.tsv"
        )
        if not expert_tsv_path.exists():
            raise HTTPException(status_code=404, detail="Expert comparison TSV export not found")
        return FileResponse(str(expert_tsv_path), media_type="text/tab-separated-values")
    if kind == "gem":
        if not job.get("result_json_path"):
            raise HTTPException(status_code=404, detail="GEM TSV export not found")
        gem_tsv_path = Path(job["result_json_path"]).with_name(
            "verification_gem_reactions.tsv"
        )
        if not gem_tsv_path.exists():
            raise HTTPException(status_code=404, detail="GEM TSV export not found")
        return FileResponse(str(gem_tsv_path), media_type="text/tab-separated-values")
    if kind == "tool":
        if not job.get("result_json_path"):
            raise HTTPException(status_code=404, detail="Tool analysis TSV export not found")
        tool_tsv_path = Path(job["result_json_path"]).with_name("verification_tool_analysis.tsv")
        if not tool_tsv_path.exists():
            raise HTTPException(status_code=404, detail="Tool analysis TSV export not found")
        return FileResponse(str(tool_tsv_path), media_type="text/tab-separated-values")
    if not job.get("result_tsv_path"):
        raise HTTPException(status_code=404, detail="TSV export not found")
    return FileResponse(job["result_tsv_path"], media_type="text/tab-separated-values")


@app.get("/jobs/{job_id}/export.json")
async def export_json(job_id: str) -> FileResponse:
    job = get_job(job_id)
    if not job or not job.get("result_json_path"):
        raise HTTPException(status_code=404, detail="JSON export not found")
    return FileResponse(job["result_json_path"], media_type="application/json")


@app.get("/jobs/{job_id}/export.nextflow.json")
async def export_nextflow_json(job_id: str) -> FileResponse:
    job = get_job(job_id)
    if not job or not job.get("result_json_path"):
        raise HTTPException(status_code=404, detail="Nextflow JSON export not found")
    path = Path(job["result_json_path"]).with_name("verification_nextflow_manifest.json")
    if not path.exists():
        raise HTTPException(status_code=404, detail="Nextflow JSON export not found")
    return FileResponse(str(path), media_type="application/json")


@app.get("/jobs/{job_id}/export.html")
async def export_static_html(job_id: str) -> FileResponse:
    job = get_job(job_id)
    if not job:
        raise HTTPException(status_code=404, detail="Static HTML export not found")
    job_dir = _job_dir_for_export(job)
    results = _results_for_static_export(job)
    for result in results:
        _ensure_showcase_defaults(result)
    html_path = export_static_report(job_dir, job, results)
    return FileResponse(
        str(html_path),
        media_type="text/html",
        filename=f"{job_id}_verification_report.html",
    )


def _job_dir_for_export(job: dict) -> Path:
    if job.get("result_json_path"):
        return Path(job["result_json_path"]).parent
    manifest = job.get("input_manifest") or {}
    job_dir = manifest.get("job_dir")
    if job_dir:
        return Path(job_dir)
    return config.JOBS_ROOT / str(job["id"])


def _local_rerun_status() -> dict:
    blast_ready, blast_message = check_blast_capability()
    trembl_ready, trembl_message = check_trembl_capability()
    diamond_ready, diamond_message = check_diamond_capability()
    kofamscan_ready, kofamscan_message = check_kofamscan_capability()
    foldseek_ready, foldseek_message = check_foldseek_capability()
    folddisco_ready, folddisco_message = check_folddisco_capability()
    interproscan_ready, interproscan_message = check_interproscan_capability()
    pfam_ready, pfam_message = check_pfam_capability()
    prosite_ready, prosite_message = check_prosite_capability()
    profile = database_profile()
    return {
        "enabled_by_default": config.ENABLE_LOCAL_TOOL_RERUNS,
        "domain_scans_enabled_by_default": config.ENABLE_DOMAIN_SCANS,
        "ready": blast_ready and foldseek_ready,
        "blast_ready": blast_ready,
        "blast_message": blast_message,
        "blast_bin": str(config.BLASTP_BIN),
        "blast_db": str(config.BLAST_DB_PATH),
        "blast_db_label": profile["blast_label"],
        "blast_db_is_demo": profile["blast_is_demo"],
        "trembl_ready": trembl_ready,
        "trembl_message": trembl_message,
        "trembl_db": profile["trembl_path"],
        "trembl_ref_dir": profile["trembl_ref_dir"],
        "trembl_db_label": profile["trembl_label"],
        "trembl_is_configured": profile["trembl_is_configured"],
        "trembl_api_mapping": profile["trembl_api_mapping"],
        "trembl_api_cache": profile["trembl_api_cache"],
        "diamond_ready": diamond_ready,
        "diamond_message": diamond_message,
        "diamond_bin": str(config.DIAMOND_BIN),
        "diamond_db": profile["diamond_path"],
        "diamond_db_label": profile["diamond_label"],
        "kofamscan_ready": kofamscan_ready,
        "kofamscan_message": kofamscan_message,
        "kofamscan_bin": str(config.KOFAMSCAN_BIN),
        "kofam_profile_dir": profile["kofam_profile_dir"],
        "kofam_ko_list": profile["kofam_ko_list"],
        "foldseek_ready": foldseek_ready,
        "foldseek_message": foldseek_message,
        "foldseek_bin": str(config.FOLDSEEK_BIN),
        "foldseek_db": str(config.FOLDSEEK_DB_PATH),
        "foldseek_db_label": profile["foldseek_label"],
        "foldseek_db_is_demo": profile["foldseek_is_demo"],
        "folddisco_ready": folddisco_ready,
        "folddisco_message": folddisco_message,
        "folddisco_bin": str(config.FOLDDISCO_BIN),
        "folddisco_index": profile["folddisco_index"],
        "interproscan_ready": interproscan_ready,
        "interproscan_message": interproscan_message,
        "interproscan_bin": str(config.INTERPROSCAN_BIN),
        "pfam_ready": pfam_ready,
        "pfam_message": pfam_message,
        "pfam_hmm_path": str(config.PFAM_HMM_PATH),
        "prosite_ready": prosite_ready,
        "prosite_message": prosite_message,
        "prosite_patterns_path": str(config.PROSITE_PATTERNS_PATH),
    }


def _results_for_static_export(job: dict) -> list[dict]:
    if job.get("result_json_path"):
        result_json_path = Path(job["result_json_path"])
        if result_json_path.exists():
            return json.loads(result_json_path.read_text())
    return _load_live_proteins(str(job["id"]))


async def _save_upload(upload: UploadFile, destination: Path) -> Path:
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("wb") as handle:
        shutil.copyfileobj(upload.file, handle)
    return destination


def _load_live_proteins(job_id: str) -> list[dict]:
    rows = list_proteins(job_id, include_payload=True)
    proteins: list[dict] = []
    for row in rows:
        payload = row.get("result_payload") or {}
        if not payload:
            continue
        _ensure_showcase_defaults(payload)
        payload["support_pattern"] = _support_pattern(payload)
        payload["needs_review"] = _needs_review(payload)
        payload["literature_support_level"] = payload.get("literature_support_level", "none")
        payload["document_support_summary"] = payload.get(
            "document_support_summary", "No document-level conclusion evidence was retrieved."
        )
        payload["rerun_evidence_summary"] = _rerun_evidence_summary(payload)
        payload["updated_at"] = row.get("updated_at", "")
        proteins.append(payload)
    return sorted(proteins, key=lambda item: item["protein_id"])


def _job_metrics(proteins: list[dict], job: dict | None = None) -> dict:
    triggered = [protein for protein in proteins if protein.get("followup_triggered")]
    improved = [
        protein
        for protein in triggered
        if protein.get("initial_curation_decision") == "REVIEW"
        and protein.get("curation_decision") == "SEAL"
    ]
    blast_actions = _actions_by_type(proteins, "blast_rerun")
    trembl_actions = _actions_by_type(proteins, "trembl_blast_rerun")
    diamond_actions = _actions_by_type(proteins, "diamond_rerun")
    kofamscan_actions = _actions_by_type(proteins, "kofamscan_scan")
    foldseek_actions = _actions_by_type(proteins, "foldseek_rerun")
    folddisco_actions = _actions_by_type(proteins, "folddisco_rerun")
    rerun_actions = (
        blast_actions
        + trembl_actions
        + diamond_actions
        + kofamscan_actions
        + foldseek_actions
        + folddisco_actions
    )
    domain_scan_actions = [
        action
        for action_type in ("interproscan_scan", "pfam_hmm_scan", "prosite_motif_scan")
        for action in _actions_by_type(proteins, action_type)
    ]
    completed = len(proteins)
    total = int((job or {}).get("progress_total") or completed or 0)
    remaining = max(total - completed, 0)
    total_rerun_seconds = round(
        sum(float(action.get("runtime_seconds") or 0) for action in rerun_actions),
        3,
    )
    avg_completed_seconds = round(total_rerun_seconds / completed, 3) if completed else 0.0
    classes = _annotation_class_counts(proteins)
    cached_actions = [
        action
        for action in rerun_actions
        if "cached" in str(action.get("summary") or "").lower()
        or float(action.get("runtime_seconds") or 0) == 0.0
    ]
    return {
        "completed": completed,
        "total": total,
        "remaining": remaining,
        "followup_triggered": len(triggered),
        "review_to_seal": len(improved),
        "blast_reruns": len(blast_actions),
        "trembl_reruns": len(trembl_actions),
        "diamond_reruns": len(diamond_actions),
        "kofamscan_scans": len(kofamscan_actions),
        "foldseek_reruns": len(foldseek_actions),
        "folddisco_reruns": len(folddisco_actions),
        "domain_scans": len(domain_scan_actions),
        "avg_blast_seconds": _avg_runtime(blast_actions),
        "avg_trembl_seconds": _avg_runtime(trembl_actions),
        "avg_diamond_seconds": _avg_runtime(diamond_actions),
        "avg_kofamscan_seconds": _avg_runtime(kofamscan_actions),
        "avg_foldseek_seconds": _avg_runtime(foldseek_actions),
        "avg_folddisco_seconds": _avg_runtime(folddisco_actions),
        "avg_domain_scan_seconds": _avg_runtime(domain_scan_actions),
        "total_rerun_seconds": total_rerun_seconds,
        "avg_completed_rerun_seconds": avg_completed_seconds,
        "estimated_remaining_rerun_seconds": round(avg_completed_seconds * remaining, 3),
        "cache_hits": len(cached_actions),
        "sealed_ec": classes.get("sealed_ec", 0),
        "candidate_ec": classes.get("candidate_ec", 0),
        "family_level_function": classes.get("family_level_function", 0),
        "no_reliable_enzyme_call": classes.get("no_reliable_enzyme_call", 0),
        "rejected_candidate": classes.get("rejected_candidate", 0),
        "seal": sum(1 for protein in proteins if protein.get("curation_decision") == "SEAL"),
        "review": sum(1 for protein in proteins if protein.get("curation_decision") == "REVIEW"),
        "reject": sum(1 for protein in proteins if protein.get("curation_decision") == "REJECT"),
        "fast_gate_outputs": sum(
            1 for protein in proteins if str(protein.get("workflow_route") or "").startswith("fast_gate")
        ),
        "llm_adjudications": sum(1 for protein in proteins if protein.get("llm_adjudication_used")),
        "external_retrievals": sum(1 for protein in proteins if protein.get("external_retrieval_used")),
    }


def _benchmark_metrics(proteins: list[dict]) -> dict:
    raw_full = [protein for protein in proteins if _raw_has_full_ec(protein)]
    raw_partial_or_broad = [
        protein
        for protein in proteins
        if not _raw_has_full_ec(protein) and _raw_has_broad_enzyme_signal(protein)
    ]
    final_full = [
        protein
        for protein in proteins
        if (protein.get("display_final_call_type") or protein.get("final_call_type")) == "full_ec"
    ]
    sealed_full = [
        protein
        for protein in final_full
        if protein.get("curation_decision") == "SEAL"
        or protein.get("annotation_output_class") == "sealed_ec"
    ]
    candidate_full = [
        protein
        for protein in final_full
        if protein.get("curation_decision") == "REVIEW"
        or protein.get("annotation_output_class") == "candidate_ec"
    ]
    review_to_seal = [
        protein
        for protein in proteins
        if protein.get("initial_curation_decision") == "REVIEW"
        and protein.get("curation_decision") == "SEAL"
    ]
    raw_no_full_to_final_full = [
        protein for protein in final_full if not _raw_has_full_ec(protein)
    ]
    raw_full_still_review = [
        protein
        for protein in raw_full
        if protein.get("curation_decision") == "REVIEW"
    ]
    followup_new_evidence = [
        protein
        for protein in proteins
        if any(
            action.get("evidence_added")
            for action in protein.get("followup_actions", []) or []
        )
    ]
    total = len(proteins)
    return {
        "total": total,
        "raw_with_full_ec": len(raw_full),
        "raw_with_partial_or_broad": len(raw_partial_or_broad),
        "raw_no_enzyme_candidate": max(total - len(raw_full) - len(raw_partial_or_broad), 0),
        "verifier_full_ec": len(final_full),
        "sealed_full_ec": len(sealed_full),
        "candidate_full_ec": len(candidate_full),
        "review_count": sum(1 for protein in proteins if protein.get("curation_decision") == "REVIEW"),
        "seal_count": sum(1 for protein in proteins if protein.get("curation_decision") == "SEAL"),
        "reject_count": sum(1 for protein in proteins if protein.get("curation_decision") == "REJECT"),
        "review_to_seal": len(review_to_seal),
        "raw_no_full_to_final_full": len(raw_no_full_to_final_full),
        "raw_full_to_seal": len(
            [protein for protein in raw_full if protein.get("curation_decision") == "SEAL"]
        ),
        "raw_full_still_review": len(raw_full_still_review),
        "followup_triggered": len([protein for protein in proteins if protein.get("followup_triggered")]),
        "followup_with_new_evidence": len(followup_new_evidence),
        "sealed_rate": _pct(len(sealed_full), total),
        "full_ec_rate": _pct(len(final_full), total),
        "followup_lift_rate": _pct(len(review_to_seal), len([protein for protein in proteins if protein.get("followup_triggered")])),
    }


def _expert_metrics(proteins: list[dict], job: dict) -> dict:
    reference = load_expert_reference(_expert_reference_path(job))
    return expert_summary(proteins, reference)


def _expert_reference_path(job: dict) -> str:
    manifest = job.get("input_manifest") or {}
    if isinstance(manifest, str):
        try:
            manifest = json.loads(manifest)
        except json.JSONDecodeError:
            manifest = {}
    if isinstance(manifest, dict):
        return str(job.get("expert_reference") or manifest.get("expert_reference") or "")
    return str(job.get("expert_reference") or "")


def _review_reason_counts(proteins: list[dict]) -> list[dict[str, Any]]:
    counts: dict[str, int] = {}
    for protein in proteins:
        _ensure_showcase_defaults(protein)
        for label in protein.get("review_reason_labels") or display_review_reasons(protein):
            counts[str(label)] = counts.get(str(label), 0) + 1
    return [
        {"label": label, "count": count}
        for label, count in sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    ]


def _representative_cases(proteins: list[dict]) -> list[dict[str, str]]:
    values: list[dict[str, str]] = []

    def add(case_type: str, predicate, reason: str) -> None:
        if len(values) >= 5:
            return
        used = {item["protein_id"] for item in values}
        for protein in proteins:
            _ensure_showcase_defaults(protein)
            protein_id = str(protein.get("protein_id") or "")
            if protein_id in used:
                continue
            if predicate(protein):
                values.append(
                    {
                        "case_type": case_type,
                        "protein_id": protein_id,
                        "decision": str(protein.get("display_curation_decision") or protein.get("curation_decision") or ""),
                        "result": str(protein.get("display_final_call") or protein.get("final_call") or ""),
                        "reason": reason,
                    }
                )
                return

    add(
        "Sealed full EC",
        lambda protein: protein.get("curation_decision") == "SEAL"
        and (protein.get("display_final_call_type") or protein.get("final_call_type")) == "full_ec",
        "Strong enough evidence to treat as a sealed enzyme annotation.",
    )
    add(
        "Follow-up improved",
        lambda protein: protein.get("followup_decision_change")
        not in {None, "", "not_triggered", "no_change", "no_new_evidence"},
        "Shows measurable gain from the verification loop.",
    )
    add(
        "Candidate full EC",
        lambda protein: protein.get("curation_decision") == "REVIEW"
        and (protein.get("display_final_call_type") or protein.get("final_call_type")) == "full_ec",
        "Specific EC candidate exists, but biological gates are not strong enough to seal.",
    )
    add(
        "Family-level only",
        lambda protein: protein.get("annotation_output_class") == "family_level_function",
        "Function family is plausible, but the workflow avoids over-claiming a full EC.",
    )
    add(
        "Unresolved REVIEW",
        lambda protein: protein.get("curation_decision") == "REVIEW",
        "Useful for showing targeted missing-evidence categories and next actions.",
    )
    return values


def _raw_has_full_ec(protein: dict) -> bool:
    return any(_looks_like_full_ec(str(candidate)) for candidate in protein.get("candidate_calls", []) or [])


def _raw_has_broad_enzyme_signal(protein: dict) -> bool:
    for candidate in protein.get("candidate_calls", []) or []:
        text = str(candidate)
        if text == "enzyme_unspecified" or ("-" in text and text != "not_an_enzyme"):
            return True
    for verdict in protein.get("tool_verdicts", []) or []:
        top_call = str(verdict.get("tool_top_call") or "").lower()
        if "activity" in top_call or "enzyme" in top_call:
            return True
    return False


def _pct(numerator: int, denominator: int) -> float:
    if denominator <= 0:
        return 0.0
    return round((numerator / denominator) * 100, 1)


def _annotation_class_counts(proteins: list[dict]) -> dict[str, int]:
    counts = {
        "sealed_ec": 0,
        "candidate_ec": 0,
        "family_level_function": 0,
        "no_reliable_enzyme_call": 0,
        "rejected_candidate": 0,
    }
    for protein in proteins:
        output_class = protein.get("annotation_output_class") or _annotation_output_class(protein)
        counts[output_class] = counts.get(output_class, 0) + 1
    return counts


def _actions_by_type(proteins: list[dict], action_type: str) -> list[dict]:
    return [
        action
        for protein in proteins
        for action in protein.get("followup_actions", []) or []
        if action.get("action_type") == action_type and action.get("status") in {"succeeded", "skipped"}
    ]


def _avg_runtime(actions: list[dict]) -> float:
    if not actions:
        return 0.0
    return round(sum(float(action.get("runtime_seconds") or 0) for action in actions) / len(actions), 3)


def _support_pattern(result: dict) -> str:
    verdicts = {item.get("tool"): item.get("tool_verdict") for item in result.get("tool_verdicts", [])}
    if verdicts.get("blast") == "supportive" and verdicts.get("foldseek") == "supportive":
        return "blast+foldseek agree"
    if any(value == "conflicting" for value in verdicts.values()):
        return "model conflict"
    if any(value == "generic" for value in verdicts.values()) and not any(
        value == "supportive" for value in verdicts.values()
    ):
        return "broad-only support"
    if any(value == "supportive" for value in verdicts.values()):
        return "mixed support"
    return "limited evidence"


def _needs_review(result: dict) -> str:
    if result.get("curation_decision") == "REVIEW":
        return "yes"
    if result.get("curation_decision") == "REJECT":
        return "rejected"
    if result.get("status") == "uncertain":
        return "yes"
    if result.get("confidence") != "high":
        return "yes" if result.get("evidence_gaps") else "maybe"
    return "no"


def _annotation_output_class(result: dict) -> str:
    if result.get("curation_decision") == "REJECT":
        return "rejected_candidate"
    final_call_type = result.get("display_final_call_type") or result.get("final_call_type")
    if final_call_type in {"full_ec", "low_confidence_full_ec_candidate"}:
        if result.get("curation_decision") == "SEAL":
            return "sealed_ec"
        return "candidate_ec"
    if final_call_type in {"low_confidence_function_name", "partial_ec", "enzyme_unspecified"}:
        return "family_level_function"
    if result.get("final_call_type") == "not_an_enzyme":
        return "no_reliable_enzyme_call"
    return "no_reliable_enzyme_call"


def _annotation_output_label(output_class: str) -> str:
    return {
        "sealed_ec": "Sealed EC",
        "candidate_ec": "Candidate EC",
        "family_level_function": "Family-level function",
        "no_reliable_enzyme_call": "No reliable enzyme call",
        "rejected_candidate": "Rejected candidate",
    }.get(output_class, output_class.replace("_", " "))


def _ensure_followup_display_defaults(result: dict) -> None:
    result["initial_final_call"] = result.get("initial_final_call") or result.get("final_call", "")
    result["initial_curation_decision"] = (
        result.get("initial_curation_decision") or result.get("curation_decision", "REVIEW")
    )
    result["initial_confidence"] = result.get("initial_confidence") or result.get("confidence", "low")
    result["initial_evidence_tier"] = (
        result.get("initial_evidence_tier") or result.get("evidence_tier", "insufficient")
    )
    actions = result.get("followup_actions") or []
    evidence = result.get("followup_evidence") or []
    result["followup_action_count"] = len(actions)
    result["followup_evidence_count"] = len(
        [item for item in evidence if item.get("evidence_added")]
    )
    if not result.get("followup_summary"):
        if result.get("followup_triggered"):
            result["followup_summary"] = (
                "Follow-up was triggered, but no additional local evidence was recorded."
            )
        else:
            result["followup_summary"] = (
                "Follow-up was not triggered because the first-pass result did not require it."
            )
    if not result.get("followup_decision_change"):
        result["followup_decision_change"] = (
            "not_triggered" if not result.get("followup_triggered") else "no_change"
        )
    if not result.get("followup_round1_summary"):
        result["followup_round1_summary"] = (
            f"Round 1: {result.get('initial_curation_decision') or result.get('curation_decision', 'REVIEW')} / "
            f"{result.get('initial_final_call') or result.get('final_call', '')} "
            f"({result.get('initial_confidence') or result.get('confidence', 'low')})."
        )
    if not result.get("followup_round2_summary"):
        result["followup_round2_summary"] = (
            f"Round 2: {result.get('curation_decision', 'REVIEW')} / "
            f"{result.get('final_call', '')} ({result.get('confidence', 'low')})."
        )
    if not result.get("followup_round_summaries"):
        summaries = [result.get("followup_round1_summary")]
        if result.get("followup_triggered"):
            summaries.append(result.get("followup_round2_summary"))
        result["followup_round_summaries"] = [item for item in summaries if item]
    result["followup_completed_rounds"] = result.get("followup_completed_rounds") or max(
        1, len(result.get("followup_round_summaries") or [])
    )
    if not result.get("followup_added_evidence_summary"):
        result["followup_added_evidence_summary"] = [
            action.get("top_hit_summary") or action.get("summary")
            for action in actions
            if action.get("evidence_added") and (action.get("top_hit_summary") or action.get("summary"))
        ]
    if not result.get("followup_candidate_evidence_summary"):
        result["followup_candidate_evidence_summary"] = _followup_candidate_evidence_summary(result)
    if not result.get("followup_seal_grade_evidence_summary"):
        result["followup_seal_grade_evidence_summary"] = _followup_seal_grade_evidence_summary(result)
    if not result.get("followup_remaining_gates"):
        result["followup_remaining_gates"] = _followup_remaining_gates(result)
    if not result.get("followup_no_improvement_reasons"):
        result["followup_no_improvement_reasons"] = _followup_no_improvement_reasons(result)
    result["followup_runtime_seconds"] = round(
        sum(float(action.get("runtime_seconds") or 0) for action in actions),
        3,
    )
    result["followup_rerun_runtime_seconds"] = round(
        sum(
            float(action.get("runtime_seconds") or 0)
            for action in actions
            if action.get("action_type")
            in {
                "blast_rerun",
                "trembl_blast_rerun",
                "diamond_rerun",
                "kofamscan_scan",
                "foldseek_rerun",
                "folddisco_rerun",
            }
        ),
        3,
    )
    result["rerun_evidence_summary"] = _rerun_evidence_summary(result)


def _followup_candidate_evidence_summary(result: dict) -> list[str]:
    values: list[str] = []
    for action in result.get("followup_actions") or []:
        if action.get("evidence_added"):
            summary = action.get("top_hit_summary") or action.get("summary")
            if summary:
                values.append(f"{str(action.get('action_type') or '').replace('_', ' ')}: {summary}")
    for item in result.get("followup_evidence") or []:
        if item.get("evidence_added") and item.get("summary"):
            source = item.get("source") or "follow-up evidence"
            values.append(f"{source}: {item.get('summary')}")
    return list(dict.fromkeys(str(value) for value in values if value))[:8]


def _followup_seal_grade_evidence_summary(result: dict) -> list[str]:
    values: list[str] = []
    for item in result.get("followup_evidence") or []:
        if not item.get("evidence_added"):
            continue
        evidence_type = str(item.get("evidence_type") or "").lower()
        metrics = item.get("metrics") or {}
        if "homology" in evidence_type and _strong_sequence_metrics(metrics):
            values.append(f"Strong sequence evidence: {item.get('summary')}")
        elif "structure" in evidence_type and _strong_structure_metrics(metrics):
            values.append(f"Strong structure evidence: {item.get('summary')}")
        elif evidence_type in {"active_site_conservation", "active_site_motif"}:
            values.append(f"Active-site evidence: {item.get('summary')}")
    for action in result.get("followup_actions") or []:
        if (
            action.get("evidence_added")
            and action.get("action_type") == "active_site_conservation_check"
            and action.get("summary")
        ):
            values.append(f"Active-site evidence: {action.get('summary')}")
    return list(dict.fromkeys(str(value) for value in values if value))[:6]


def _followup_remaining_gates(result: dict) -> list[str]:
    gates: list[str] = []
    text = " ".join(
        str(item)
        for item in [
            result.get("reaction_check_reason"),
            *(result.get("evidence_gaps") or []),
            *(result.get("failed_checks") or []),
            *(result.get("not_evaluated_checks") or []),
            *(result.get("recommended_next_actions") or []),
        ]
        if item
    ).lower()
    if any(term in text for term in ("homology", "blast", "swiss-prot", "sequence")):
        gates.append("curated sequence-homology support")
    if any(term in text for term in ("structure", "foldseek", "pdb", "structural")):
        gates.append("structure similarity support")
    if any(term in text for term in ("reaction", "rhea", "substrate", "cofactor")):
        gates.append("reaction/substrate/cofactor support")
    if any(term in text for term in ("domain", "motif", "active-site", "active site", "catalytic residue")):
        gates.append("domain/motif/active-site support")
    for action in result.get("followup_actions") or []:
        if action.get("status") == "unavailable":
            next_tool = str(action.get("next_tool_if_unresolved") or "").lower()
            if any(term in next_tool for term in ("trembl", "uniparc", "mgnify")):
                gates.append("broader sequence database search")
            if any(term in next_tool for term in ("pfam", "interproscan", "prosite", "smart")):
                gates.append("domain/motif scan")
            if any(term in next_tool for term in ("active-site", "active site", "substrate")):
                gates.append("active-site/substrate validation")
    return list(dict.fromkeys(gates))[:6]


def _followup_no_improvement_reasons(result: dict) -> list[str]:
    if not result.get("followup_triggered"):
        return ["Follow-up was not triggered because the first-pass decision did not require it."]
    if result.get("followup_decision_change") not in {"", None, "no_change", "no_new_evidence"}:
        return []
    actions = result.get("followup_actions") or []
    evidence = result.get("followup_evidence") or []
    reasons: list[str] = []
    if not any(str(action.get("action_type") or "").endswith("_rerun") for action in actions):
        reasons.append("No executable local rerun was attempted; only existing outputs or local lookup tables were inspected.")
    unavailable = [
        str(action.get("action_type") or "").replace("_", " ")
        for action in actions
        if action.get("status") == "unavailable"
    ]
    if unavailable:
        reasons.append("Missing local capability: " + ", ".join(list(dict.fromkeys(unavailable))[:5]) + ".")
    no_hit_actions = [
        str(action.get("action_type") or "").replace("_", " ")
        for action in actions
        if action.get("status") == "skipped"
        and not action.get("evidence_added")
        and any(
            phrase in str(action.get("summary") or "").lower()
            for phrase in ("no hits", "no ec/go", "no relaxed", "no full ec", "no ec-bearing")
        )
    ]
    if no_hit_actions:
        reasons.append(
            "Follow-up found no usable EC/GO/Rhea-linked evidence from: "
            + ", ".join(list(dict.fromkeys(no_hit_actions))[:5])
            + "."
        )
    if evidence and not _followup_seal_grade_evidence_summary(result):
        reasons.append("New evidence was candidate-level only; it did not satisfy seal-grade homology/structure/active-site gates.")
    if result.get("curation_decision") == "REVIEW":
        gates = _followup_remaining_gates(result)
        if gates:
            reasons.append("Remaining gate(s): " + "; ".join(gates[:3]))
    if not reasons:
        reasons.append("Follow-up did not materially change the evidence tier or final curation decision.")
    return list(dict.fromkeys(reason for reason in reasons if reason))[:6]


def _rerun_evidence_summary(result: dict) -> str:
    tools: list[str] = []
    unavailable: list[str] = []
    rerun_action_types = {
        "blast_rerun",
        "trembl_blast_rerun",
        "diamond_rerun",
        "kofamscan_scan",
        "foldseek_rerun",
        "folddisco_rerun",
    }
    for action in result.get("followup_actions") or []:
        action_type = str(action.get("action_type") or "")
        if action_type not in rerun_action_types:
            if action_type in {"interproscan_scan", "pfam_hmm_scan", "prosite_motif_scan"} and action.get("evidence_added"):
                tools.append(action_type.replace("_scan", "").replace("_hmm", ""))
            continue
        tool = (
            action_type.replace("_rerun", "")
            .replace("_scan", "")
            .replace("trembl_blast", "trembl")
        )
        if action.get("evidence_added"):
            tools.append(tool)
        elif action.get("status") == "unavailable":
            unavailable.append(tool)
    if tools:
        return "+".join(dict.fromkeys(tools))
    if unavailable:
        return "unavailable: " + "+".join(dict.fromkeys(unavailable))
    return "none"


def _strong_sequence_metrics(metrics: dict) -> bool:
    evalue = _maybe_float(metrics.get("evalue"))
    bitscore = _maybe_float(metrics.get("bitscore"))
    return (
        _to_float(metrics.get("pident")) >= 60
        and _to_float(metrics.get("qcovs")) >= 80
        and ((evalue is not None and evalue <= 1e-5) or (bitscore is not None and bitscore >= 150))
    )


def _strong_structure_metrics(metrics: dict) -> bool:
    return (
        _to_float(metrics.get("bits")) >= 150
        and _to_float(metrics.get("qtmscore")) >= 0.8
        and _to_float(metrics.get("ttmscore")) >= 0.8
    )


def _to_float(value: object) -> float:
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return 0.0


def _maybe_float(value: object) -> float | None:
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def _ensure_showcase_defaults(result: dict) -> None:
    _ensure_feedback_loop_next_action(result)
    _ensure_biologist_display_defaults(result)
    _ensure_full_ec_display_defaults(result)
    _ensure_external_evidence_display_defaults(result)
    _ensure_provenance_display_defaults(result)
    _ensure_followup_display_defaults(result)
    result["annotation_output_class"] = _annotation_output_class(result)
    result["annotation_output_label"] = _annotation_output_label(result["annotation_output_class"])
    result["review_reason_categories"] = result.get("review_reason_categories") or classify_review_reasons(result)
    result["review_reason_labels"] = display_review_reasons(result)
    result["workflow_route"] = result.get("workflow_route") or "legacy_or_unrecorded_workflow"
    result["fast_gate_decision"] = result.get("fast_gate_decision") or "not_recorded"
    result["llm_adjudication_used"] = bool(result.get("llm_adjudication_used"))
    result["external_retrieval_used"] = bool(result.get("external_retrieval_used"))
    if result.get("decision_path") and any(
        "gate:" in str(item).lower() for item in result.get("decision_path", [])
    ):
        result["display_decision_path"] = _display_decision_path(result)
        return
    final_call = result.get("final_call", "unknown")
    decision = result.get("curation_decision", "REVIEW")
    route = result.get("curation_route", "weak_or_no_match")
    path = ["Input gate: normalize the selected SYNAPS tool outputs and build the candidate set before any curation decision."]
    if route == "exact_swissprot":
        path.append("Curated homology gate: Swiss-Prot exact match found for the selected call.")
    elif route == "swissprot_similarity":
        path.append("Curated homology gate: Swiss-Prot-like match supports the selected call.")
    else:
        path.append("Curated homology gate: no qualifying Swiss-Prot match supports the selected call; continue to secondary evidence.")
    if "foldseek" in " ".join(result.get("decisive_evidence", [])).lower():
        path.append("Structure gate: Foldseek supports the same selected function.")
    else:
        path.append("Structure gate: Foldseek evidence is unavailable or not decisive for this protein.")
    if any(
        item.get("tool_verdict") in {"supportive", "generic"}
        for item in result.get("tool_verdicts", [])
    ):
        path.append("Model evidence gate: selected tools provide supporting or broad enzyme evidence.")
    else:
        path.append("Model evidence gate: selected tools do not provide enough support to seal a function.")
    if result.get("literature_support_level") == "abstract-backed":
        path.append("External knowledge gate: abstract literature is available and included in verification.")
    else:
        path.append("External knowledge gate: no abstract-backed literature support was retrieved.")
    path.append(f"Evidence tier assigned: {result.get('evidence_tier', 'insufficient')}.")
    if result.get("evidence_tier") == "model_only":
        path.append("Model-only gate: specific full EC came from ML/PLM only, so it is treated as a candidate proposal.")
    if result.get("domain_evidence"):
        path.append("Domain/motif gate: Pfam/InterPro/PROSITE or motif evidence was captured and shown as provenance.")
        if any((item.get("active_site_motifs") or item.get("catalytic_residue_hints")) for item in result.get("domain_evidence", [])):
            path.append("Active-site gate: motif or catalytic-residue hints were captured in local evidence.")
        else:
            path.append("Active-site gate: no conserved active-site motif evidence was captured in this V1 run.")
    else:
        path.append("Domain/motif gate: no domain or active-site evidence was available in the selected outputs.")
    if result.get("document_evidence"):
        path.append("External document gate: public/curated document snippets were included as curation evidence.")
    else:
        path.append("External document gate: no usable document conclusion snippets were retrieved.")
    if result.get("final_call_type") in {"partial_ec", "enzyme_unspecified"}:
        path.append("Specificity gate: selected call is broad/partial, so it cannot be sealed as a full EC.")
    elif result.get("reaction_check_status") == "supported":
        path.append(f"Reaction-level gate: passed because {result.get('reaction_check_reason', '')}")
    else:
        path.append(f"Reaction-level gate: support missing because {result.get('reaction_check_reason', '')}")
    path.append(f"Route selected: {route}.")
    if result.get("biological_call_status") == "candidate_proposed":
        path.append("Therefore the candidate remains REVIEW rather than a sealed annotation.")
    path.append(f"Final curation decision: {decision} for {final_call}.")
    result["decision_path"] = path
    result["display_decision_path"] = _display_decision_path(result)


def _ensure_provenance_display_defaults(result: dict) -> None:
    provenance = list(result.get("evidence_provenance") or [])
    if not provenance:
        for verdict in result.get("tool_verdicts", []) or []:
            tool = verdict.get("tool")
            if verdict.get("tool_verdict") == "supportive":
                provenance.append(f"{tool} supports the displayed function")
            elif verdict.get("tool_verdict") == "generic":
                provenance.append(f"{tool} provides broad functional context")
        if result.get("reaction_evidence"):
            provenance.append("EC/Rhea reaction evidence")
        if result.get("domain_evidence"):
            provenance.append("Domain/motif evidence")
        if result.get("literature_support_level") == "abstract-backed":
            provenance.append("Abstract-backed literature evidence")
        if any(item.get("support_level") == "supports" for item in result.get("document_evidence", []) or []):
            provenance.append("Curated/document conclusion support")
    result["evidence_provenance"] = list(dict.fromkeys(str(item) for item in provenance if item))
    if not result.get("seal_reason_summary"):
        if result.get("curation_decision") == "SEAL":
            reason = "; ".join(result["evidence_provenance"][:5]) or "strong curated evidence"
            result["seal_reason_summary"] = f"Sealed because: {reason}."
        else:
            result["seal_reason_summary"] = "Not sealed: remaining curation gates require review or additional evidence."


def _ensure_full_ec_display_defaults(result: dict) -> None:
    final_call = str(result.get("final_call") or "")
    final_call_type = result.get("final_call_type")
    specific_candidates = _specific_ec_candidate_dicts(result)
    full_ec_candidates = list(
        dict.fromkeys(
            [
                str(candidate)
                for candidate in result.get("candidate_calls", []) or []
                if _looks_like_full_ec(str(candidate))
            ]
            + [candidate["ec_id"] for candidate in specific_candidates]
        )
    )
    if final_call_type == "full_ec" and _looks_like_full_ec(final_call):
        result["display_final_call"] = final_call
        result["display_final_call_type"] = "full_ec"
        result["display_curation_decision"] = result.get("curation_decision", "REVIEW")
        result["display_biological_call_status"] = result.get("biological_call_status", "candidate_proposed")
        result["display_decision_summary"] = result.get("final_decision_summary") or result.get("overall_rationale")
    else:
        if specific_candidates:
            top_candidate = specific_candidates[0]
            label = top_candidate["ec_id"]
            if top_candidate.get("name"):
                label = f"{label} ({top_candidate['name']})"
            result["display_final_call"] = label
            result["display_final_call_type"] = "low_confidence_full_ec_candidate"
            result["display_decision_summary"] = (
                f"Low-confidence specific EC candidate: {label} "
                f"(shortlist proposal; REVIEW, {result.get('confidence', 'low')} confidence)."
            )
        elif final_call_type == "not_an_enzyme":
            result["display_final_call"] = "No specific EC candidate resolved"
            result["display_final_call_type"] = "no_specific_ec_candidate"
            result["display_decision_summary"] = (
                f"No specific EC candidate resolved "
                f"(REVIEW, {result.get('confidence', 'low')} confidence)."
            )
        else:
            result["display_final_call"] = "No specific EC candidate resolved"
            result["display_final_call_type"] = "no_specific_ec_candidate"
            result["display_decision_summary"] = (
                f"No specific EC candidate resolved "
                f"(REVIEW, {result.get('confidence', 'low')} confidence)."
            )
        result["display_curation_decision"] = "REVIEW"
        result["display_biological_call_status"] = "candidate_proposed"
    result["full_ec_candidates"] = full_ec_candidates
    result["specific_ec_candidates"] = specific_candidates


def _specific_ec_candidate_dicts(result: dict) -> list[dict]:
    candidates: list[dict] = []
    seen: set[str] = set()

    def add(
        ec_id: str,
        *,
        name: str = "",
        confidence: str = "low",
        evidence_basis: list[str] | None = None,
        caveat: str = "",
    ) -> None:
        ec_id = str(ec_id).strip()
        if not _looks_like_full_ec(ec_id) or ec_id in seen:
            return
        seen.add(ec_id)
        candidates.append(
            {
                "ec_id": ec_id,
                "name": str(name or ""),
                "confidence": str(confidence or "low"),
                "evidence_basis": [str(item) for item in (evidence_basis or []) if str(item)],
                "caveat": str(caveat or "Tentative candidate for follow-up; not a sealed annotation."),
            }
        )

    for item in result.get("specific_ec_candidates", []) or []:
        if isinstance(item, dict):
            add(
                item.get("ec_id", ""),
                name=item.get("name", ""),
                confidence=item.get("confidence", "low"),
                evidence_basis=item.get("evidence_basis", []) or [],
                caveat=item.get("caveat", ""),
            )

    for candidate in result.get("candidate_calls", []) or []:
        add(
            str(candidate),
            confidence="medium" if str(candidate) == str(result.get("final_call") or "") else "low",
            evidence_basis=["Present in normalized SYNAPS candidate set."],
            caveat="Specific candidate from tool outputs; requires curation verification.",
        )

    for item in result.get("reaction_evidence", []) or []:
        add(
            str(item.get("ec_id") or ""),
            name=str(item.get("ec_name") or ""),
            confidence="medium",
            evidence_basis=["EC/Rhea reaction metadata was available."],
            caveat="Reaction metadata exists, but protein-specific evidence may still be missing.",
        )

    for item in result.get("followup_evidence", []) or []:
        evidence_basis = [str(item.get("summary") or "Follow-up evidence captured this candidate.")]
        add(
            str(item.get("candidate_call") or ""),
            confidence="low",
            evidence_basis=evidence_basis,
            caveat="Local follow-up candidate; requires biological verification.",
        )
        for ec_id in item.get("ec_terms", []) or []:
            add(
                str(ec_id),
                confidence="low",
                evidence_basis=evidence_basis,
                caveat="Local follow-up candidate; requires biological verification.",
            )

    if not candidates:
        for ec_id, name in _fallback_specific_ec_candidates(result):
            add(
                ec_id,
                name=name,
                confidence="low",
                evidence_basis=["Generated from broad EC class only because no specific EC was resolved."],
                caveat="Hypothesis-only class fallback for prioritizing follow-up; not an annotation.",
            )

    return candidates[:3]


def _fallback_specific_ec_candidates(result: dict) -> list[tuple[str, str]]:
    fallback = {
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
    for call in result.get("candidate_calls", []) or [result.get("final_call", "")]:
        parts = str(call).split(".")
        if len(parts) != 4 or not parts[0].isdigit() or "-" not in parts:
            continue
        class_candidates = fallback.get(parts[0], [])
        if parts[1].isdigit():
            prefix = f"{parts[0]}.{parts[1]}."
            narrowed = [item for item in class_candidates if item[0].startswith(prefix)]
            if narrowed:
                return narrowed[:3]
        return class_candidates[:3]
    return []


def _ensure_external_evidence_display_defaults(result: dict) -> None:
    literature_items = [
        _evidence_item_with_conclusion(
            item,
            result,
            text_keys=("abstract_text", "abstract_excerpt"),
            fallback="Abstract retrieved, but no function-specific conclusion was extracted.",
        )
        for item in result.get("literature_evidence", []) or []
    ]
    document_items = [
        _evidence_item_with_conclusion(
            item,
            result,
            text_keys=("function_claim", "conclusion_excerpt"),
            fallback="Document retrieved, but no function-specific conclusion was extracted.",
        )
        for item in result.get("document_evidence", []) or []
    ]
    selected_items = _select_top_external_evidence(literature_items, document_items, limit=4)
    result["display_literature_evidence"] = [
        item for item in selected_items if item.get("_display_source_group") == "literature"
    ]
    result["display_document_evidence"] = [
        item for item in selected_items if item.get("_display_source_group") == "document"
    ]


def _evidence_item_with_conclusion(
    item: dict,
    result: dict,
    *,
    text_keys: tuple[str, ...],
    fallback: str,
) -> dict:
    display_item = dict(item)
    conclusion = ""
    for key in text_keys:
        conclusion = _extract_relevant_conclusion(str(display_item.get(key) or ""), result)
        if conclusion:
            break
    display_item["display_conclusion"] = conclusion or fallback
    display_item["display_excerpt"] = _compact_text(
        " ".join(str(display_item.get(key) or "") for key in text_keys if display_item.get(key))
    )
    display_item["_display_relevance_score"] = _external_evidence_score(display_item, result)
    return display_item


def _select_top_external_evidence(
    literature_items: list[dict],
    document_items: list[dict],
    *,
    limit: int,
) -> list[dict]:
    for item in literature_items:
        item["_display_source_group"] = "literature"
    for item in document_items:
        item["_display_source_group"] = "document"
    ranked = sorted(
        literature_items + document_items,
        key=lambda item: (
            item.get("_display_relevance_score", 0),
            1 if item.get("_display_source_group") == "literature" else 0,
        ),
        reverse=True,
    )
    return ranked[:limit]


def _external_evidence_score(item: dict, result: dict) -> float:
    score = 0.0
    support_level = str(item.get("support_level") or "").lower()
    evidence_type = str(item.get("evidence_type") or "").lower()
    source = str(item.get("source") or "").lower()
    text = " ".join(
        str(value)
        for value in [
            item.get("title"),
            item.get("display_conclusion"),
            item.get("display_excerpt"),
            item.get("function_claim"),
            item.get("abstract_excerpt"),
        ]
        if value
    ).lower()
    if evidence_type == "abstract":
        score += 25
    if source in {"uniprot", "interpro", "pfam", "prosite"}:
        score += 22
    if support_level == "supports":
        score += 30
    elif support_level == "conflicts":
        score += 28
    elif support_level == "broad_context":
        score += 10
    elif support_level == "insufficient":
        score -= 8
    for term in _conclusion_terms(result):
        if term in text:
            score += 8
    if "no function-specific conclusion" in text:
        score -= 12
    return score


def _extract_relevant_conclusion(text: str, result: dict) -> str:
    compact = _compact_text(text, max_length=1200)
    if not compact:
        return ""
    terms = _conclusion_terms(result)
    sentences = _split_sentences(compact)
    for sentence in sentences:
        lower_sentence = sentence.lower()
        if any(term in lower_sentence for term in terms):
            return _compact_text(sentence, max_length=360)
    for sentence in sentences:
        lower_sentence = sentence.lower()
        if any(marker in lower_sentence for marker in _FUNCTION_LABEL_MARKERS):
            return _compact_text(sentence, max_length=360)
    return _compact_text(sentences[0] if sentences else compact, max_length=360)


def _conclusion_terms(result: dict) -> list[str]:
    source_text = " ".join(
        str(value)
        for value in [
            result.get("display_final_call"),
            result.get("final_decision_reason"),
            result.get("overall_rationale"),
            " ".join(result.get("decisive_evidence", []) or []),
        ]
        if value
    )
    terms: list[str] = []
    for label in _extract_function_labels(source_text):
        terms.extend(token for token in label.lower().split() if len(token) >= 5)
    final_call = str(result.get("display_final_call") or "")
    if final_call and not final_call.startswith("No "):
        terms.extend(token for token in final_call.lower().split() if len(token) >= 5)
    return sorted(set(terms))


def _split_sentences(text: str) -> list[str]:
    parts = re.split(r"(?<=[.!?])\s+", text)
    return [part.strip() for part in parts if part.strip()]


def _compact_text(text: str, max_length: int = 520) -> str:
    compact = " ".join(text.split())
    if len(compact) <= max_length:
        return compact
    truncated = compact[: max_length - 3].rsplit(" ", 1)[0].strip()
    return f"{truncated}..."


def _looks_like_full_ec(value: str) -> bool:
    parts = value.split(".")
    return len(parts) == 4 and all(part.isdigit() for part in parts)


_EC_CLASS_LABELS = {
    "1": "oxidoreductase activity",
    "2": "transferase activity",
    "3": "hydrolase activity",
    "4": "lyase activity",
    "5": "isomerase activity",
    "6": "ligase activity",
    "7": "translocase activity",
}


_FUNCTION_KEYWORDS = [
    "diphthine-ammonia ligase activity",
    "junction-resolving enzyme activity",
    "oxidoreductase activity",
    "dehydrogenase activity",
    "monooxygenase activity",
    "dioxygenase activity",
    "reductase activity",
    "hydrolase activity",
    "peptidase activity",
    "protease activity",
    "phosphatase activity",
    "nuclease activity",
    "endonuclease activity",
    "exonuclease activity",
    "transferase activity",
    "methyltransferase activity",
    "glycosyltransferase activity",
    "kinase activity",
    "ligase activity",
    "synthetase activity",
    "lyase activity",
    "decarboxylase activity",
    "isomerase activity",
    "transporter activity",
    "translocase activity",
    "ATPase activity",
    "resolvase",
    "structural molecule activity",
    "DNA binding",
    "RNA binding",
]


_GENERIC_FUNCTION_LABELS = {
    "catalytic activity",
    "binding",
    "protein binding",
    "molecular function",
    "metabolic process",
    "membrane",
    "cytoplasm",
    "cytosol",
    "host cell",
    "integral component of membrane",
    "plasma membrane",
    "protein-containing complex",
}


_FUNCTION_LABEL_MARKERS = (
    "activity",
    "enzyme",
    "oxidoreductase",
    "hydrolase",
    "transferase",
    "ligase",
    "lyase",
    "isomerase",
    "translocase",
    "nuclease",
    "peptidase",
    "protease",
    "kinase",
    "phosphatase",
    "reductase",
    "dehydrogenase",
    "synthetase",
    "synthase",
    "resolvase",
    "transporter",
    "binding",
    "structural molecule",
)


def _best_function_name_candidate(result: dict) -> str:
    scored: dict[str, float] = {}

    def add(label: str, score: float) -> None:
        clean_label = _clean_function_label(label)
        if not clean_label:
            return
        scored[clean_label] = max(scored.get(clean_label, 0), score + _label_quality_bonus(clean_label))

    final_call = str(result.get("final_call") or "")
    ec_label = _partial_ec_label(final_call)
    if ec_label:
        add(ec_label, 35)

    for candidate in result.get("candidate_calls", []) or []:
        ec_label = _partial_ec_label(str(candidate))
        if ec_label:
            add(ec_label, 25)

    for verdict in result.get("tool_verdicts", []) or []:
        base = {
            "supportive": 60,
            "generic": 38,
            "insufficient": 15,
            "conflicting": 5,
        }.get(verdict.get("tool_verdict"), 10)
        add(_partial_ec_label(str(verdict.get("tool_top_call") or "")), base)
        for field in (
            "tool_top_call",
            "tool_analysis_summary",
            "tool_rationale",
            "tool_reasoning",
        ):
            for label in _extract_function_labels(str(verdict.get(field) or "")):
                add(label, base)

    for field, base in (
        ("decisive_evidence", 55),
        ("final_decision_reason", 48),
        ("overall_rationale", 42),
        ("abstract_support_summary", 28),
        ("document_support_summary", 28),
        ("evidence_gaps", 12),
    ):
        value = result.get(field) or []
        values = value if isinstance(value, list) else [value]
        for item in values:
            for label in _extract_function_labels(str(item)):
                add(label, base)

    if not scored:
        return ""
    return max(scored.items(), key=lambda item: (item[1], len(item[0])))[0]


def _partial_ec_label(value: str) -> str:
    parts = value.strip().split(".")
    if len(parts) != 4 or not parts[0].isdigit() or "-" not in parts:
        return ""
    return _EC_CLASS_LABELS.get(parts[0], "")


def _extract_function_labels(text: str) -> list[str]:
    if not text:
        return []
    labels: list[str] = []
    labels.extend(re.findall(r"GO:\d+\s*\(([^)]+)\)", text))
    lower_text = text.lower()
    for keyword in _FUNCTION_KEYWORDS:
        if keyword.lower() in lower_text:
            labels.append(keyword)
    for enzyme_class, label in (
        ("oxidoreductase", "oxidoreductase activity"),
        ("hydrolase", "hydrolase activity"),
        ("transferase", "transferase activity"),
        ("ligase", "ligase activity"),
        ("lyase", "lyase activity"),
        ("isomerase", "isomerase activity"),
        ("translocase", "translocase activity"),
    ):
        if enzyme_class in lower_text:
            labels.append(label)
    return labels


def _clean_function_label(label: str) -> str:
    label = re.sub(r"\s+", " ", label.strip(" .;,:"))
    if not label:
        return ""
    lower_label = label.lower()
    if lower_label in _GENERIC_FUNCTION_LABELS:
        return ""
    if "obsolete" in lower_label:
        return ""
    if not any(marker in lower_label for marker in _FUNCTION_LABEL_MARKERS):
        return ""
    if re.fullmatch(r"\d+(?:\.[\d-]+){0,3}", label):
        return ""
    if lower_label.startswith("no "):
        return ""
    return lower_label


def _label_quality_bonus(label: str) -> float:
    bonus = 0.0
    if label.endswith("activity"):
        bonus += 12
    if any(term in label for term in ("oxidoreductase", "hydrolase", "transferase", "ligase", "lyase", "isomerase", "endonuclease")):
        bonus += 10
    if "binding" in label:
        bonus -= 12
    if "structural molecule" in label:
        bonus -= 8
    return bonus


def _display_decision_path(result: dict) -> list[str]:
    final_call = str(result.get("final_call") or "")
    display_call = str(result.get("display_final_call") or final_call)
    original_decision = str(result.get("curation_decision") or "")
    display_decision = str(result.get("display_curation_decision") or original_decision)
    displayed = []
    for item in result.get("decision_path") or []:
        text = str(item)
        if final_call and final_call != display_call:
            text = text.replace(final_call, display_call)
        if original_decision and display_decision and original_decision != display_decision:
            text = re.sub(
                r"Final curation decision:\s*[A-Z]+",
                f"Final curation decision: {display_decision}",
                text,
            )
            text = text.replace(
                f"curation decision is {original_decision}",
                f"curation decision is {display_decision}",
            )
        displayed.append(text)
    return displayed


def _ensure_biologist_display_defaults(result: dict) -> None:
    decision = result.get("curation_decision", "REVIEW")
    final_call = result.get("final_call", "")
    final_call_type = result.get("final_call_type", "")
    tool_verdicts = result.get("tool_verdicts", []) or []
    has_blast_support = any(
        item.get("tool") == "blast" and item.get("tool_verdict") == "supportive"
        for item in tool_verdicts
    )
    has_trembl_support = any(
        item.get("tool") == "trembl_blast" and item.get("tool_verdict") == "supportive"
        for item in tool_verdicts
    )
    has_foldseek_support = any(
        item.get("tool") == "foldseek" and item.get("tool_verdict") == "supportive"
        for item in tool_verdicts
    )
    has_model_specific_support = any(
        item.get("tool") in {"clean", "deepgose", "proteinfer", "protrek"}
        and item.get("tool_verdict") == "supportive"
        and item.get("tool_top_call") == final_call
        for item in tool_verdicts
    )

    if not result.get("evidence_tier"):
        if decision == "SEAL" and (has_blast_support or has_trembl_support) and has_foldseek_support:
            result["evidence_tier"] = "homology_structure"
        elif final_call_type == "full_ec" and has_model_specific_support and not (
            has_blast_support or has_trembl_support or has_foldseek_support
        ):
            result["evidence_tier"] = "model_only"
        elif final_call_type == "full_ec" and has_trembl_support:
            result["evidence_tier"] = "broad_signal"
        elif final_call_type in {"partial_ec", "enzyme_unspecified"}:
            result["evidence_tier"] = "broad_signal"
        else:
            result["evidence_tier"] = "insufficient"

    if not result.get("biological_call_status"):
        if decision == "SEAL":
            result["biological_call_status"] = "sealed"
        elif decision == "REJECT":
            result["biological_call_status"] = "rejected"
        elif final_call == "not_an_enzyme":
            result["biological_call_status"] = "no_call"
        else:
            result["biological_call_status"] = "candidate_proposed"

    if final_call_type == "full_ec" and not result.get("reaction_check_status"):
        if decision == "SEAL" and (has_blast_support or has_trembl_support) and has_foldseek_support:
            result["reaction_check_status"] = "supported"
            result["reaction_check_reason"] = (
                "sequence homology and Foldseek structural evidence agree on the same specific EC."
            )
        else:
            result["reaction_check_status"] = "not_evaluated"
            result["reaction_check_reason"] = (
                "Full EC requires reaction-level confirmation: substrate/cofactor/domain/active-site evidence is missing."
            )
    elif not result.get("reaction_check_status"):
        result["reaction_check_status"] = "not_evaluated"
        result["reaction_check_reason"] = "Reaction-level check applies only to specific full EC calls."


def _ensure_feedback_loop_next_action(result: dict) -> None:
    decision = result.get("curation_decision", "REVIEW")
    if decision not in {"REVIEW", "REJECT"}:
        return
    action = (
        "Feedback loop: use these evidence gaps/conflicts to choose targeted tools or expanded searches to re-run, then verify the updated SYNAPS outputs again."
    )
    actions = list(result.get("recommended_next_actions") or [])
    if not any("feedback" in item.lower() or "re-run" in item.lower() for item in actions):
        actions.insert(0, action)
    result["recommended_next_actions"] = actions
