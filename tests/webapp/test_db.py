from __future__ import annotations

from webapp.db import get_connection


def test_init_db_migrates_legacy_schema(fresh_legacy_db):
    with get_connection() as conn:
        job_columns = {
            row["name"] for row in conn.execute("PRAGMA table_info(jobs)").fetchall()
        }
        protein_columns = {
            row["name"] for row in conn.execute("PRAGMA table_info(proteins)").fetchall()
        }

    assert "current_protein_id" in job_columns
    assert "result_payload" in protein_columns
    assert "literature_support_level" in protein_columns
    assert "final_decision_summary" in protein_columns
