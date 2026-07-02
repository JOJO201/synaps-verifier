from __future__ import annotations

import json
import sqlite3
from typing import Any, Dict, Iterable, List, Optional

from . import config
from .schemas import VerificationResult


def get_connection() -> sqlite3.Connection:
    config.STORAGE_ROOT.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(config.DB_PATH)
    conn.row_factory = sqlite3.Row
    return conn


def init_db() -> None:
    with get_connection() as conn:
        conn.executescript(
            """
            CREATE TABLE IF NOT EXISTS jobs (
                id TEXT PRIMARY KEY,
                name TEXT NOT NULL,
                species TEXT NOT NULL,
                status TEXT NOT NULL,
                verifier_mode TEXT NOT NULL,
                selected_tools TEXT NOT NULL,
                input_manifest TEXT NOT NULL,
                result_json_path TEXT,
                result_tsv_path TEXT,
                current_protein_id TEXT,
                error_message TEXT,
                progress_current INTEGER DEFAULT 0,
                progress_total INTEGER DEFAULT 0,
                created_at TEXT DEFAULT CURRENT_TIMESTAMP,
                updated_at TEXT DEFAULT CURRENT_TIMESTAMP
            );

            CREATE TABLE IF NOT EXISTS proteins (
                job_id TEXT NOT NULL,
                protein_id TEXT NOT NULL,
                final_call TEXT NOT NULL,
                final_call_type TEXT NOT NULL,
                status TEXT NOT NULL,
                confidence TEXT NOT NULL,
                final_decision_summary TEXT DEFAULT '',
                literature_support_level TEXT DEFAULT 'none',
                result_payload TEXT DEFAULT '',
                updated_at TEXT DEFAULT CURRENT_TIMESTAMP,
                PRIMARY KEY (job_id, protein_id),
                FOREIGN KEY (job_id) REFERENCES jobs(id)
            );

            CREATE TABLE IF NOT EXISTS feedback (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                job_id TEXT NOT NULL,
                protein_id TEXT NOT NULL,
                reviewer TEXT DEFAULT '',
                verdict TEXT NOT NULL,
                requested_tool TEXT DEFAULT '',
                notes TEXT DEFAULT '',
                created_at TEXT DEFAULT CURRENT_TIMESTAMP,
                FOREIGN KEY (job_id) REFERENCES jobs(id)
            );
            """
        )
        _ensure_column(conn, "jobs", "current_protein_id", "TEXT")
        _ensure_column(conn, "proteins", "final_decision_summary", "TEXT DEFAULT ''")
        _ensure_column(
            conn, "proteins", "literature_support_level", "TEXT DEFAULT 'none'"
        )
        _ensure_column(conn, "proteins", "result_payload", "TEXT DEFAULT ''")
        _ensure_column(
            conn,
            "proteins",
            "updated_at",
            "TEXT DEFAULT ''",
        )


def create_job(
    *,
    job_id: str,
    name: str,
    species: str,
    verifier_mode: str,
    selected_tools: List[str],
    input_manifest: Dict[str, Any],
) -> None:
    with get_connection() as conn:
        conn.execute(
            """
            INSERT INTO jobs (id, name, species, status, verifier_mode, selected_tools, input_manifest)
            VALUES (?, ?, ?, 'queued', ?, ?, ?)
            """,
            (
                job_id,
                name,
                species,
                verifier_mode,
                json.dumps(selected_tools),
                json.dumps(input_manifest),
            ),
        )


def get_job(job_id: str) -> Optional[Dict[str, Any]]:
    with get_connection() as conn:
        row = conn.execute("SELECT * FROM jobs WHERE id = ?", (job_id,)).fetchone()
        if row is None:
            return None
        record = dict(row)
        record["selected_tools"] = json.loads(record["selected_tools"])
        record["input_manifest"] = json.loads(record["input_manifest"])
        return record


def update_job(
    job_id: str,
    *,
    status: Optional[str] = None,
    error_message: Optional[str] = None,
    progress_current: Optional[int] = None,
    progress_total: Optional[int] = None,
    result_json_path: Optional[str] = None,
    result_tsv_path: Optional[str] = None,
    current_protein_id: Optional[str] = None,
) -> None:
    updates: List[str] = []
    values: List[Any] = []
    for field, value in {
        "status": status,
        "error_message": error_message,
        "progress_current": progress_current,
        "progress_total": progress_total,
        "result_json_path": result_json_path,
        "result_tsv_path": result_tsv_path,
        "current_protein_id": current_protein_id,
    }.items():
        if value is not None:
            updates.append(f"{field} = ?")
            values.append(value)
    updates.append("updated_at = CURRENT_TIMESTAMP")
    values.append(job_id)
    with get_connection() as conn:
        conn.execute(f"UPDATE jobs SET {', '.join(updates)} WHERE id = ?", values)


def save_results(job_id: str, results: Iterable[VerificationResult]) -> None:
    with get_connection() as conn:
        conn.execute("DELETE FROM proteins WHERE job_id = ?", (job_id,))
        for result in results:
            _upsert_result_with_connection(conn, job_id, result)


def upsert_result(job_id: str, result: VerificationResult) -> None:
    with get_connection() as conn:
        _upsert_result_with_connection(conn, job_id, result)


def get_protein_result(job_id: str, protein_id: str) -> Optional[Dict[str, Any]]:
    with get_connection() as conn:
        row = conn.execute(
            """
            SELECT protein_id, result_payload
            FROM proteins
            WHERE job_id = ? AND protein_id = ?
            """,
            (job_id, protein_id),
        ).fetchone()
    if row is None:
        return None
    payload = row["result_payload"]
    if not payload:
        return None
    return json.loads(payload)


def list_proteins(job_id: str, include_payload: bool = False) -> List[Dict[str, Any]]:
    fields = [
        "protein_id",
        "final_call",
        "final_call_type",
        "status",
        "confidence",
        "final_decision_summary",
        "literature_support_level",
        "updated_at",
    ]
    if include_payload:
        fields.append("result_payload")
    with get_connection() as conn:
        rows = conn.execute(
            """
            SELECT {fields}
            FROM proteins WHERE job_id = ? ORDER BY protein_id
            """.format(fields=", ".join(fields)),
            (job_id,),
        ).fetchall()
    records = [dict(row) for row in rows]
    if include_payload:
        for record in records:
            payload = record.get("result_payload")
            record["result_payload"] = json.loads(payload) if payload else None
    return records


def save_feedback(
    *,
    job_id: str,
    protein_id: str,
    verdict: str,
    reviewer: str = "",
    requested_tool: str = "",
    notes: str = "",
) -> None:
    with get_connection() as conn:
        conn.execute(
            """
            INSERT INTO feedback (job_id, protein_id, reviewer, verdict, requested_tool, notes)
            VALUES (?, ?, ?, ?, ?, ?)
            """,
            (job_id, protein_id, reviewer, verdict, requested_tool, notes),
        )


def list_feedback(job_id: str, protein_id: str | None = None) -> List[Dict[str, Any]]:
    query = "SELECT * FROM feedback WHERE job_id = ?"
    values: List[Any] = [job_id]
    if protein_id is not None:
        query += " AND protein_id = ?"
        values.append(protein_id)
    query += " ORDER BY created_at DESC, id DESC"
    with get_connection() as conn:
        rows = conn.execute(query, values).fetchall()
    return [dict(row) for row in rows]


def _upsert_result_with_connection(
    conn: sqlite3.Connection, job_id: str, result: VerificationResult
) -> None:
    conn.execute(
        """
        INSERT INTO proteins (
            job_id,
            protein_id,
            final_call,
            final_call_type,
            status,
            confidence,
            final_decision_summary,
            literature_support_level,
            result_payload,
            updated_at
        )
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, CURRENT_TIMESTAMP)
        ON CONFLICT(job_id, protein_id) DO UPDATE SET
            final_call = excluded.final_call,
            final_call_type = excluded.final_call_type,
            status = excluded.status,
            confidence = excluded.confidence,
            final_decision_summary = excluded.final_decision_summary,
            literature_support_level = excluded.literature_support_level,
            result_payload = excluded.result_payload,
            updated_at = CURRENT_TIMESTAMP
        """,
        (
            job_id,
            result.protein_id,
            result.final_call,
            result.final_call_type,
            result.status,
            result.confidence,
            result.final_decision_summary,
            result.literature_support_level,
            json.dumps(result.model_dump(exclude_none=True), ensure_ascii=False),
        ),
    )


def _ensure_column(
    conn: sqlite3.Connection, table_name: str, column_name: str, column_definition: str
) -> None:
    rows = conn.execute(f"PRAGMA table_info({table_name})").fetchall()
    if any(row["name"] == column_name for row in rows):
        return
    conn.execute(f"ALTER TABLE {table_name} ADD COLUMN {column_name} {column_definition}")
