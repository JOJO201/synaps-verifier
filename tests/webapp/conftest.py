from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from webapp import config
from webapp.db import get_connection, init_db


@pytest.fixture(autouse=True)
def isolated_storage(tmp_path, monkeypatch):
    storage_root = tmp_path / "storage"
    jobs_root = storage_root / "jobs"
    db_path = storage_root / "webapp.sqlite3"
    monkeypatch.setattr(config, "STORAGE_ROOT", storage_root)
    monkeypatch.setattr(config, "JOBS_ROOT", jobs_root)
    monkeypatch.setattr(config, "DB_PATH", db_path)
    monkeypatch.setattr(config, "SYNC_JOB_PROCESSING", True)
    monkeypatch.setattr(config, "OPENAI_API_KEY", "")
    monkeypatch.setattr(config, "USE_MOCK_VERIFIER", True)
    jobs_root.mkdir(parents=True, exist_ok=True)
    init_db()
    yield
    shutil.rmtree(storage_root, ignore_errors=True)


@pytest.fixture
def example_paths():
    return {
        "mapping_file": config.EXAMPLE_ROOT
        / "processed_input"
        / "20_unknown_function_bacteria_protein_ID_map.json",
        "enzyme_ids": config.EXAMPLE_ROOT / "20_unknown_function_bacteria_enzymes_proteinIDs.txt",
        "compiled_json": config.EXAMPLE_ROOT
        / "tool_predictions"
        / "20_unknown_function_bacteria_ALL_ANNOTATIONS.json",
        "blast": config.EXAMPLE_ROOT / "tool_predictions" / "blast_hits_filtered.tsv",
        "foldseek": config.EXAMPLE_ROOT / "tool_predictions" / "foldseek_hits_filtered.tsv",
        "deepgose": config.EXAMPLE_ROOT / "tool_predictions" / "deepgose_predictions.tsv",
        "proteinfer": config.EXAMPLE_ROOT / "tool_predictions" / "proteinfer_predictions.tsv",
        "protrek": config.EXAMPLE_ROOT / "tool_predictions" / "protrek_output_annotated.tsv",
        "clean": config.EXAMPLE_ROOT / "tool_predictions" / "clean_predictions.csv",
    }


@pytest.fixture
def fresh_legacy_db(monkeypatch):
    with get_connection() as conn:
        conn.executescript(
            """
            DROP TABLE IF EXISTS proteins;
            DROP TABLE IF EXISTS jobs;
            CREATE TABLE jobs (
                id TEXT PRIMARY KEY,
                name TEXT NOT NULL,
                species TEXT NOT NULL,
                status TEXT NOT NULL,
                verifier_mode TEXT NOT NULL,
                selected_tools TEXT NOT NULL,
                input_manifest TEXT NOT NULL,
                result_json_path TEXT,
                result_tsv_path TEXT,
                error_message TEXT,
                progress_current INTEGER DEFAULT 0,
                progress_total INTEGER DEFAULT 0,
                created_at TEXT DEFAULT CURRENT_TIMESTAMP,
                updated_at TEXT DEFAULT CURRENT_TIMESTAMP
            );
            CREATE TABLE proteins (
                job_id TEXT NOT NULL,
                protein_id TEXT NOT NULL,
                final_call TEXT NOT NULL,
                final_call_type TEXT NOT NULL,
                status TEXT NOT NULL,
                confidence TEXT NOT NULL,
                PRIMARY KEY (job_id, protein_id)
            );
            """
        )
    init_db()
    yield
